import os, sys, re, subprocess, argparse

import pysam
import pyBigWig
import types
import pandas as pd
import logging
import json
import typing
import io
import numpy as np
import scipy.stats
import scipy.optimize
import scipy.io
import scipy.sparse
sys.path.append(os.path.expanduser('~/share/tkscripts'))

import tkutil
import genometrack


def load_cache(args, **kwargs)->types.SimpleNamespace:
    """
    Load cache data from the output directory.

    Args:
        args: Command line arguments object. Expected to have 'outdir', 'force',
              and 'input' attributes.
        **kwargs: Additional keyword arguments.

    Returns:
        types.SimpleNamespace: A namespace object containing:
            - cached (bool): Indicates if the cache was successfully loaded.
            - info (dict, optional): The loaded run information (if cached=True).
            - cleavages (dict, optional): The loaded cleavage data (if cached=True).
              Structure: {chrom: {pos: [count, ...]}}
    """    
    outdir = args.outdir
    logger = kwargs.get('logger') or logging.getLogger()
    if args.force is False:
        return types.SimpleNamespace(cached=False)

    # protocol = kwargs.get('protocol', 'circleseq')
    # filename_input = kwargs.get('input', None)

    fn_info = os.path.join(outdir, 'run.info')
    if os.path.exists(fn_info) is False:
        return types.SimpleNamespace(cached=False)
    logger.info(f'loading cached results from {fn_info}')
    with open(fn_info) as fi:
        info = json.load(fi)
    if info['input'] != args.input:
        return types.SimpleNamespace(cached=False)

    looger.info(f'loading cached cleavages from TSV {info["files"]["cleavage"]}')
    cleavages:dict[str, dict[int, list[int]]] = {}
    with open(info['files']['cleavage']) as fi:
        for line in fi:
            items = line.split('\t')
            chrom = items[0]
            pos = int(items[1])
            if chrom not in cleavages:
                cleavages[chrom] = {}
            cleavages[chrom][pos] = [int(x) for x in items[2:]]
    
    looger.info(f'loading cached cleavage stats from TSV file {info["files"]["stats"]}')
    cleavage_stats:pd.DataFrame = pd.read_csv(info['files']['stats'], sep='\t', index_col=False)

    looger.info(f'loading cached fitting parameters from JSON file {info["files"]["fittting"]}')
    parameters = {}    
    with open(info['files']['fitting']) as fi:
        parameters = json.load(fi)

    return types.SimpleNamespace(cached=True, info=info, cleavages=cleavages, 
        stats=cleavage_stats, fitting_parameters=parameters)    


# -------------------------
# パラメータ推定
# -------------------------
def fit_powerlaw(vals, method="loglog", Lmax=None, is_individual=True)->types.SimpleNamespace:
    """
    A function that estimates the parameters (alpha, beta) of a power-law distribution.
    :param vals: Array of data
    :param method: "loglog" (log-log regression)  or "ks" (KS examination)
    :param Lmax: Maximum value of L
    :return: Estimated alpha and beta
    """
    if not is_individual: # frequency distribution is given
        counts = np.array(vals)
        if Lmax is not None:
            counts = counts[:min(Lmax, len(counts))]
    else:
        vals = np.array(vals, dtype=np.int64)
        vals = vals[vals > 0]
        if Lmax is not None:
            vals = vals[vals <= Lmax]
        # データの度数を計算
        counts = np.bincount(vals)
    xs = np.arange(len(counts))
    ys = counts

    if method == "loglog":
        mask = (xs > 0) & (ys > 0)
        if not np.any(mask):
            raise ValueError("No data points for log-log regression.")
        slope, intercept, _, _, _ = scipy.stats.linregress(np.log(xs[mask]), np.log(ys[mask]))
        beta = -slope
        alpha = np.exp(intercept)
    elif method == "ks":
        betas = np.linspace(1.1, 3.5, 50)
        ks_stats = []
        for b in betas:
            cdf_emp = np.cumsum(ys) / np.sum(ys)
            pmf = xs[1:] ** (-b)
            pmf = pmf / np.sum(pmf)
            cdf_model = np.cumsum(pmf)
            ks_stat, _ = scipy.stats.ks_2samp(cdf_emp[1:], cdf_model)
            ks_stats.append(ks_stat)
        beta = betas[np.argmin(ks_stats)]
        alpha = 1.0 / np.sum(xs[1:] ** (-beta))
    else:
        raise ValueError("Unknown method: choose 'loglog' or 'ks'")
    return types.SimpleNamespace(alpha=alpha, beta=beta)

def fit_geometric_function_parameters(X_data, Y_data=None, **kwargs)->types.SimpleNamespace:
    if Y_data is None:
        Y_data = X_data
        X_data = np.arange(len(X_data))
    def _exponential_model(x,alpha,p):
        return alpha * np.power(p, x)

    initial_guess = [max(X_data), 0.3] 
    try:
        popt, _ = scipy.optimize.curve_fit(
            f=_exponential_model, 
            xdata=X_data, 
            ydata=Y_data, 
            p0=initial_guess  # 初期値
        )
    except:
        print(len(X_data), len(Y_data))
        raise
    alpha_est = popt[0]
    p_est = popt[1]
    return types.SimpleNamespace(alpha=alpha_est, beta=p_est)

def _chrom2code(chrom:str)->str:
    if chrom.startswith('chr'):
        chrom = chrom[3:]
    if chrom.isdigit():
        code = int(chrom)
    elif chrom.startswith('X'):
        code = 100
    elif chrom.startswith('Y'):
        code = 101
    elif chrom.startswith('M'):
        code = 500
    else:
        code = 9999
    return '{:04d}:{}'.format(code, chrom)

def accumulate_circleseq_reads(bamfile:str, blacklist:str, window_size:int=2,**kwargs)->types.SimpleNamespace:# logger:logging.Logger=None)->types.SimpleNamespace:
    prev = None
    reads = []

    n_lines = n_reads = n_pairs = n_lowqual = n_mt = n_nuclear = 0
    n_mapped = n_unmapped = n_nomates = n_unpair = n_viable = 0
    n_fragments = 0
    logger = kwargs.get('logger', logging.getLogger())
    limit = kwargs.get('limit', 0)
    verbose = logger.level <= 10
    filename_sam = kwargs.get('samfile', None)
    with_mt = kwargs.get('with_mt', False)
    # limit = args.limit or 0
    # fn_bam = args.i

    proc = subprocess.Popen(['samtools', 'view', '-h', bamfile], stdout=subprocess.PIPE)
    n_lines = 0
    # cleavages = {}
    pileup = {}

    if filename_sam:
        fo_sam = open(filename_sam, 'w')
        # filename_bw = os.path.join(outdir, 'reads_filtered.bw')
    else:
        fo_sam = None


    with io.TextIOWrapper(proc.stdout, encoding='ascii') as fi:
        # header
        for line in fi:
            if line.startswith('@'):
                if fo_sam:
                    fo_sam.write(line)
                continue
            n_lines += 1
            # print(n_lines, line[0:30])
            if verbose and n_lines % 10000 == 0:
                sys.stderr.write(f'\033[K{n_lines=}\t{n_pairs=}\t{n_unpair=}\r'.format(n_lines // 1000, n_reads, n_pairs))
                pass
            if limit > 0 and n_reads >= limit:
                proc.terminate()
                break
            items = line.split('\t')
            if len(items) <= 9: continue
            sid = items[0]
            flag = int(items[1])

            # filter map QC
            if flag & 0xf00 or items[2] == '*' or items[6] != '=':
                if flag & 0xf00:
                    n_lowqual += 1
                elif items[2] == '*':
                    n_unmapped += 1
                elif items[6] == '=':
                    n_nomates += 1
                continue
            n_mapped += 1
            cigar = items[5]
            chrom = items[2]
            if not with_mt and re.match('chr[\\dXY]+$', chrom) is None:#chrom in ('chrM', 'chrMT'): # skip mitochondria
                n_mt += 1
                continue
            n_nuclear += 1
            read_position = int(items[3])
            mate_position = int(items[7])
            insert_size = int(items[8])
            seq = items[9]
            if prev is not None and prev != sid:
                n_reads += 1
                n_fragments += 1

                objs = _process_circleseq_reads(reads, window_size=window_size, verbose=verbose)
                if objs:
                    n_pairs += 1
                    for obj in objs:
                        dist = obj[2] - obj[1] - 1
                        chrom = obj[0]
                        pos = obj[1]
                        flags = obj[3]
                        index_1 = obj[4]
                        index_2 = obj[5]
                        # print(obj)
                        # print(index_1)
                        # print(index_2)
                        # print(len(reads))
                        if -window_size <= dist <= window_size:
                            slot = dist + window_size
                            if chrom not in pileup:
                                pileup[chrom] = {}
                            if pos not in pileup[chrom]:
                                pileup[chrom][pos] = [0] * (2 * window_size + 1)
                            pileup[chrom][pos][slot] += 1
                            n_viable += 1
                            if fo_sam:
                                fo_sam.write('\t'.join(reads[index_1][-1]))
                                fo_sam.write('\t'.join(reads[index_2][-1]))
                                pass
                            break
                else:
                    n_unpair += 1
                prev = sid
                reads = []
            reads.append([sid, flag, chrom, read_position, cigar, mate_position, insert_size, seq, items])
            prev = sid
            pass
        pass
    sys.stderr.write('\033[K\r')

    table = []
    columns = []
    print(len(pileup))
    for i in range(-window_size, window_size + 1):
        columns.append(f'{i}bp')
    for chrom in sorted(pileup.keys()):
        if re.match('(chr)?M', chrom):
            n_mt += sum([sum(pileup[chrom][p]) for p in pileup[chrom].keys()])
        elif re.match('(chr)?\\d+', chrom):
            n_nuclear += sum([sum(pileup[chrom][p]) for p in pileup[chrom].keys()])
        for pos in sorted(pileup[chrom].keys()):
            table.append([chrom, pos] + pileup[chrom][pos])
    df = pd.DataFrame(table, columns=['chromosome', 'position'] + columns)

    results = {'pileup':df,
        'stats':dict[str,int](lines=n_lines, reads=n_reads, pairs=n_pairs,
        lowQC=n_lowqual, mitochondria=n_mt, nuclear=n_nuclear, n_viable=n_viable,
        mapped=n_mapped, unmapped=n_unmapped, fragments=n_fragments)}
    # if filename_bw:
    #     results['bw'] = filename_bw
    if filename_sam:
        results['sam'] = filename_sam
    return types.SimpleNamespace(**results)#results#cleavages


def estimate_dsODN(filename:str, **kwargs)->types.SimpleNamespace:
    test_size = kwargs.get('limit', 100000)
    span = kwargs.get('maxlength', 50)
    counts = np.zeros((4, span), dtype=np.int32)
    logger = kwargs.get('logger') or logging.getLogger()
    
    probe_size = kwargs.get('probe_size', 8)
    proc = subprocess.Popen(
        ['samtools', 'view', filename], stdout=subprocess.PIPE)
    n_lines = 0
    probes = {}

    b2n = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
    logger.info(f'loading {filename} to probe dsODN pattern')
    probe_test_size = 10000
    for line in io.TextIOWrapper(proc.stdout, encoding='ascii'):
        items = line.split('\t')
        seq = items[9]
        if len(seq) < probe_size:
                continue
        probe = seq[0:probe_size]
        probes[probe] = probes.get(probe, 0) + 1
        n_lines += 1
        if n_lines > probe_test_size:
            proc.terminate()
            break
        pass
    estimated_probe = list(sorted(probes.keys(), key=lambda n:probes[n], reverse=True))[0]
    logger.info(f'{estimated_probe=}')    # print(estimated_probe)
    proc.wait()
        
    proc = subprocess.Popen(
        ['samtools', 'view', filename], stdout=subprocess.PIPE)
    n_lines = 0
    b2n = {'A':0, 'C':1, 'G':2, 'T':3}
    logger.info(f'loading {filename} to estimate dsODN pattern')
    for line in io.TextIOWrapper(proc.stdout, encoding='ascii'):
        items = line.split('\t')
        seq = items[9]
        if seq.startswith(estimated_probe) is False:
            continue
        # sys.stderr.write('\033[K{}\t{}\r'.format(n_lines, seq[0:10]))
        for i in range(probe_size, min(len(seq), span)):
            j = b2n.get(seq[i], -1)
            if j >= 0:
                counts[j, i] += 1
                pass
            pass
        n_lines += 1
        if n_lines > test_size:
            proc.terminate()
            break
        pass
    proc.wait()
    n_nucs = np.sum(counts, axis=0)
    n_nucs[n_nucs==0] = 1
    ratio = counts / n_nucs
    entropy = np.zeros(span)

    for i in range(probe_size, span - 1):
        if min(counts[:,i]) == 0:
            H = 0.0
        else:
            p = ratio[:,i]
            H = np.sum(-p * np.log2(p))
        entropy[i] = H
        pass
    diff = entropy[1:span] - entropy[:span-1]
    estimated_length = np.argmax(diff) + 1
    dmax = 0
    dmax_idx = -1
    for i in range(probe_size, span-1):
        if entropy[i+1] > 0.75 and diff[i] > dmax:#entropy[i] > 1.0:
                dmax = diff[i]
                dmax_idx = i + 1
    logger.info(f'{probe} // {dmax_idx=} bp')
    sequence = estimated_probe
    for i in range(len(sequence), estimated_length):
        sequence += 'ACGT'[np.argmax(counts[:,i])]
    res = {
        'length':int(estimated_length),
        'entropy':entropy.astype(float).tolist(), 
        'sequence':sequence}
    logger.info(json.dumps(res))
    return types.SimpleNamespace(res)


def accumulate_guideseq_reads(bamfile:str, oligo:str, oligo_r:str=None, window_size:int=2, limit:int=0, logger:logging.Logger=None, **kwargs)->types.SimpleNamespace:

    if oligo_r is None:
        oligo_r = oligo[::-1].translate(str.maketrans('ATCG', 'TAGC'))

    proc = subprocess.Popen(['samtools', 'view', '-h', bamfile], stdout=subprocess.PIPE)

    filename_sam = kwargs.get('samfile', None)
    if filename_sam is not None:
        fo_sam = open(filename_sam, 'w')
    else:
        fo_sam = None

    prev = None
    reads = []
    # cleavages = {}
    pileup = {}
    n_slots = window_size * 2 + 1

    n_lines = n_reads = n_pairs = n_lowqual = 0
    n_mapped = n_unmapped = n_unmapped = n_nomates = n_unpair = 0
    n_fragments = n_mt = n_nuclear = n_viable = 0
    n_sam = 0

    verbose = logger.level >= 10

    with io.TextIOWrapper(proc.stdout, encoding='ascii') as fi:
        for line in fi:
            if line.startswith('@'):
                if fo_sam is not None:
                    fo_sam.write(line)
                continue
            n_lines += 1
            if verbose and n_lines % 10000 == 0:
                sys.stderr.write('\033[K{}\tn_reads={}\tn_pairs={}\r'.format(n_lines // 1000, n_reads, n_pairs))
                pass
            if limit > 0 and n_reads >= limit:
                proc.terminate()
                break
            items = line.split('\t')
            if len(items) <= 9: continue
            sid = items[0]
            flag = int(items[1])
            if flag & 0xf00 or items[2] == '*' or items[6] != '=':
                if flag & 0xf00:
                    n_lowqual += 1
                elif items[2] == '*':
                    n_unmapped += 1
                elif items[6] == '=':
                    n_nomates += 1
                continue
            n_mapped += 1

            cigar = items[5]
            chrom = items[2]
            read_position = int(items[3])
            mate_position = int(items[7])
            insert_size = int(items[8])
            seq = items[9]
            if prev is not None and prev != sid:
                # print(reads)
                n_reads += 1
                n_fragments += 1
                obj = _process_guideseq_reads(reads, oligo, oligo_r)
                if obj:
                # if obj := _process_guideseq_reads(reads, oligo, oligo_r):
                    n_pairs += 1
                    if obj:
        # List[Any] or None: If successful, returns a list containing:
            # - chromosome: The chromosome where the cleavage site was detected
            # - cleavage_site: The genomic position of the predicted cleavage site
            # - orientation: The orientation of the integration (0 or 1)
            # - pos_1: Position of the first read
            # - pos_2: Position of the second read
            # - insert_size_1: Insert size of the first read
            # - insert_size_2: Insert size of the second read
            # - oligo_state: A binary flag indicating which read contains the oligo
            # - match_span: The span of the match between the oligo and the read
            # - index_1: Index of the first read
            # - index_2: Index of the second read
        # Returns None if no valid cleavage site is detected.
                        chrom = obj[0]
                        cleavage_site = obj[1]
                        orientation = obj[2]
                        pos_1 = obj[3]
                        pos_2 = obj[4]
                        insert_size_1 = obj[5]
                        insert_size_2 = obj[6]
                        oligo_state = obj[7]
                        index_1 = obj[9]
                        index_2 = obj[10]
                        # print(len(obj), obj)

                        if chrom not in pileup:
                            pileup[chrom] = {}
                        # if orientation not in pileup[chrom][cleavage_site]:
                            # pileup[chrom][cleavage_site][orientation] = []
                        # insert flag&16 == 1 => -insert_size == match span => 0

                        slot = pos_2 - (pos_1 + insert_size_1) + window_size
                        if 0 <= slot < n_slots:

                            # chr1:62,594,363-62,601,558
                            if chrom == 'chr1' and 62594363 <= cleavage_site <= 62601558:
                                sys.stderr.write(f'\033[Kaccepted\t{slot}\n')#chrom, cleavage_site, pos_1, pos_2, insert_size_1, insert_size_2, oligo_state, slot)
                                print(chrom, cleavage_site, pos_1, pos_2, insert_size_1, insert_size_2, oligo_state)
                                # print(r1[0], r2[0], slot)
                            # else:
                                # sys.stderr.write(f'\033[Krejected\t{slot}\r')#', slot)
                            r1 = reads[index_1][-1]
                            r2 = reads[index_2][-1]

                            #print('accepted', chrom, cleavage_site, pos_1, pos_2, insert_size_1, insert_size_2, oligo_state)
                            if cleavage_site not in pileup[chrom]:
                                pileup[chrom][cleavage_site] = np.zeros(n_slots, dtype=np.int16)
                            pileup[chrom][cleavage_site][slot] += 1
                            n_viable += 1
                            if fo_sam:
                                # print('SAM!!!')
                                n_sam += 1
                                # print(len(reads), index_1, index_2)
                                r1 = reads[index_1][-1]
                                r2 = reads[index_2][-1]
                                # for _ in r1:
                                #     print(_, _.__class__)
                                # print(r1)
                                # print(r1.__class__)
                                # print(r1[0])
                                # print(r1[0].__class__)
                                # print('\t'.join(r2))
                                fo_sam.write('\t'.join(r1))
                                fo_sam.write('\t'.join(r2))
                        else:
                            #print('rejected', chrom, cleavage_site, pos_1, pos_2, insert_size_1, insert_size_2, oligo_state, slot)
                            pass
                        # pileup[chrom][cleavage_site][orientation].append([pos_1, pos_2, insert_size_1, insert_size_2, oligo_state])
                        # cleavages = pile_fragments(cleavages, obj)
                else:
                    n_unpair += 1
                prev = sid
                reads = []
            reads.append([sid, flag, chrom, read_position, cigar, mate_position, insert_size, seq, items])
            # else:
            #     reads.append(items)
            prev = sid
            pass
        pass
    if fo_sam:
        # print(n_sam)
        fo_sam.close()    
    if verbose:
        sys.stderr.write('\033[R\r')
    proc.stdout.close()
    proc.wait()
    if len(reads) > 0:
        n_reads += 1
        if obj := _process_guideseq_reads(reads, oligo, oligo_r):
            chrom = obj[0]
            cleavage_site = obj[1]
            orientation = obj[2]
            pos_1 = obj[3]
            pos_2 = obj[4]
            insert_size_1 = obj[5]
            insert_size_2 = obj[6]
            oligo_state = obj[7]
            index_1 = obj[8]
            index_2 = obj[9]
            if chrom not in pileup:
                pileup[chrom] = {}
            if cleavage_site not in pileup[chrom]:
                pileup[chrom][cleavage_site] = np.zeros(n_slots, dtype=np.int16)
            # if orientation not in pileup[chrom][cleavage_site]:
                # pileup[chrom][cleavage_site][orientation] = []
            slot = pos_2 - (pos_1 + insert_size) + window_size
            if 0 <= slot < n_slots:
                pileup[chrom][cleavage_site][orientation][slot] += 1
                if fo_sam:
                    r1 = reads[index_1]
                    r2 = reads[index_2]
                    fo_sam.write('\t'.join(r1[9:]))
                    fo_sam.write('\t'.join(r2[9:]))
            # n_fragments += 1
            # n_pairs += 1
            # cleavages = pile_fragments(cleavages, obj)
        else:
            n_unpair += 1
    # Mask blacklist
    data = []

    for chrom in sorted(pileup.keys()):
        for pos in sorted(pileup[chrom].keys()):
            data.append([chrom, pos] + list(pileup[chrom][pos]))
        if re.match('(chr)?M', chrom):
            n_mt += sum(pileup[chrom].values())
        elif re.match('(chr)?\\d+', chrom):
            n_nuclear += sum(pileup[chrom].values())

    # convert dictionary into dataframe

    column_names = [f'{i-window_size}' for i in range(n_slots)]
    pileup_df = pd.DataFrame(data, columns=['chromosome', 'position'] + column_names)

    results = {'pileup':pileup_df,
        'stats':dict[str,int](lines=n_lines, reads=n_reads, pairs=n_pairs,
        lowQC=n_lowqual, mitochondria=n_mt, nuclear=n_nuclear, 
        mapped=n_mapped, unmapped=n_unmapped, fragments=n_fragments)}
    if filename_sam:
        results['sam'] = filename_sam
    return types.SimpleNamespace(results)

def _process_guideseq_reads(reads:list, oligo:str, oligo_r:str=None, **kwargs)->typing.List[typing.Any]:
    """Process paired-end reads to identify potential cleavage sites in GUIDE-seq data.

    This function analyzes paired-end sequencing reads to detect integration sites of 
    double-stranded oligodeoxynucleotides (dsODNs) which indicate CRISPR-induced 
    double-strand breaks.

    Args:
        reads (list): A list of read alignments, where each read is represented as 
            a tuple containing (read_id, flag, chromosome, position, cigar_string, 
            mate_position, insert_size, sequence).
        oligo (str): The sequence of the dsODN (double-stranded oligodeoxynucleotide) 
            used in the GUIDE-seq experiment. This sequence is used to identify reads 
            containing the integrated oligo.
        oligo_r (str, optional): The reverse complement sequence of the dsODN. If not 
            provided, it will use the same sequence as oligo.
        **kwargs: Additional keyword arguments:
            - tolerance (int): Mismatch tolerance for oligo detection (default: 0)

    Returns:
        List[Any] or None: If successful, returns a list containing:
            - chromosome: The chromosome where the cleavage site was detected
            - cleavage_site: The genomic position of the predicted cleavage site
            - orientation: The orientation of the integration (0 or 1)
            - pos_1: Position of the first read
            - pos_2: Position of the second read
            - insert_size_1: Insert size of the first read
            - insert_size_2: Insert size of the second read
            - oligo_state: A binary flag indicating which read contains the oligo
            - match span
            - index_1: Index of the first read
            - index_2: Index of the second read
        Returns None if no valid cleavage site is detected.

    Note:
        The function processes paired-end reads to identify potential CRISPR cut sites
        by looking for reads where one mate contains the dsODN sequence and the other
        mate maps to the genomic location. The relative orientation and position of 
        these reads are used to determine the precise cleavage site.
    """
    if oligo_r is None:
        oligo_r = oligo
    if len(reads) < 2:
        return None
    n = len(reads)

    oligo_marks = mark_oligo_states(reads, oligo, oligo_r)
    if sum(oligo_marks) == 0:
        return None
    # if oligo_marks[0] > 0:
        # import time
        # print(oligo_marks)
        # time.sleep(2)
        

    # detected = None
    tolerance:int = kwargs.get('tolerance', 0)
    candidates = []
    # print(reads[0])
    # print(len(reads[0]))
    for i in range(n):
        _, flag, chrom_i, pos_i, cigar_i, mate_i, insert_i, seq_i, _ = reads[i]
        # sid, flag, chrom_i, pos_i, cigar_i, mate_i, insert_size, seq_i = reads[i]
        oligo_i = oligo_marks[i]
        reverse_i = (flag & 0x10) != 0

        for j in range(i + 1, n):
            _, flag_j, chrom_j, pos_j, cigar_j, mate_j, insert_j, seq_j, _ = reads[j]
            oligo_j = oligo_marks[j]
            if ((oligo_i !=0) == (oligo_j !=0)) or chrom_j != chrom_i:#!= 0) == (oligo_j != 0):
                # print('eithor R1 or R2 should have dsODNs')
                continue
            # if oligo_i > 0:print(i, oligo_i, j, oligo_j)

            reverse_j = (flag_j & 0x10) != 0
            if reverse_i == reverse_j: # skip pairs of same orientation
                continue

            orientation = None
            match_span = 0
            # print(oligo_i, oligo_j)

            if oligo_i: # R1 has oligo R1-ODN / R2
                # if (reverse_i and (oligo_i & 5) != 0) or (not reverse_i and (oligo_i & 6) != 0): 
                    # ODN-R1
                if (oligo_i & 5 != 0) == reverse_i: # ODN-R1
                    # if reverse_i: 
                    cleavage_site = pos_i + _get_match_length(cigar_i) + 1
                    opposite = pos_j
                    # print('>1 ', cleavage_site, opposite)
                    if cleavage_site < opposite: continue
                else: 
                    cleavage_site = pos_i
                    opposite = pos_j + _get_match_length(cigar_j) + 1
                    # print('>2 ', cleavage_site, opposite)
                    if cleavage_site > opposite: continue
            elif oligo_j:
                if (oligo_j & 5 != 0) == reverse_j:
                    cleavage_site = pos_j
                    opposite = (pos_i + _get_match_length(cigar_i) + 1) if not reverse_j else pos_i
                    # print('>3 ', cleavage_site, opposite, pos_j, _get_match_length(cigar_i), _get_match_length(cigar_j), oligo_j)
                    if cleavage_site < opposite: continue
                else:
                    cleavage_site = pos_j + _get_match_length(cigar_j) + 1
                    opposite = pos_i if not reverse_j else pos_i + _get_match_length(cigar_i) + 1
                    # print('>4 ', cleavage_site, opposite, pos_j, _get_match_length(cigar_i), _get_match_length(cigar_j), oligo_j)
                    if cleavage_site > opposite: continue
            if chrom_i == "chr1" and cleavage_site > 62595520 and cleavage_site < 6260831:
                print('{}:{:9d}-{:9d}\t{:x}:{}\t{:x}:{}'.format(chrom_i, cleavage_site, opposite, oligo_i, 'FR'[int(reverse_i)], oligo_j, 'FR'[int(reverse_j)]))
                # else: # R1-ODN
                #     if reverse_i:
                #         cleavage_site = pos_i
                #         opposite = pos_i + _get_match_length(cigar_i) + 1
                #     else:
                #         cleavage_site = pos_i + _get_match_length(cigar_i) + 1
                #         opposite = pos_j
                #     if not reverse_i: # <-R2, (ODN-R1)->
                #         cleavage_site = pos_i
                #         opposite = pos_j + _get_match_length(cigar_j) 
                #         if cleavage_site > opposite: continue
                #     else: # <-(R1-ODN), R2->
                #         cleavage_site = pos_i + _get_match_length(cigar_i) 
                #         opposite = pos_j
                #         if cleavage_site < opposite: continue
                # else: # r(R1), postfix or R1, prefix
                #     if not reverse_i:
                #         cleavage_site = pos_i + _get_match_length(cigar_i) + 1
                #         opposite = pos_j
                #     else:
                #         cleavage_site = pos_i
                #         opposite = pos_j + _get_match_length(cigar_j) + 1
                #     print(oligo_i, oligo_j, reverse_i, reverse_j)
                #     exit()
            # elif oligo_j:
            #     if (reverse_j and (oligo_j & 5) != 0) or (not reverse_j and (oligo_j & 6) != 0):
            #         # ODN-R2
            #         if reverse_j: # r(ODN-R2)
            #             cleavage_site = pos_j + _get_match_length(cigar_j) + 1
            #             opposite = pos_i
            #         else: # <-R1 / ODN-R2->
            #             cleavage_site = pos_j
            #             opposite = pos_i + _get_match_length(cigar_i) + 1
            #     else:
            #         print(oligo_i, oligo_j, reverse_i, reverse_j)
            #         exit()
            # else:
            #     continue
            # if cleavage_site < opposite: continue
                # elif (oligo_i & 6) != 0:# R1-ODN
                #     cleavage_site = pos_i + _get_match_length(cigar_i) + 1
                #     opposite = pos_j
                # if reverse_i: # r(R1)..ODN <-> R2
                #     cleavage_site = pos_i + _get_match_length(cigar_i) + 1
                #     # cleavage_site = pos_i + _get_match_length(cigar_i) + 1
                #     opposite = pos_j 
                #     if cleavage_site > pos_j:
                #         continue
                #     print('\t'.join(reads[i][-1]).strip())
                #     print('\t'.join(reads[j][-1]).strip())
                #     print(cleavage_site, oligo_i)
                # else: # R2 .. ODN-R1
                #     cleavage_site = pos_i 
                #     opposite = pos_j + _get_match_length(cigar_j) + 1
                #     if cleavage_site > pos_j:
                #         continue
            # else:
            #     if oligo_j & 1: # R1 .. ODN-R2
            #         cleavage_site = pos_j #+ _get_match_length(cigar_j) + 1
            #         opposite = pos_i
            #         if cleavage_site < pos_i:
            #             continue
            #     else: # R2-ODN .. R1
            #         cleavage_site = pos_j + _get_match_length(cigar_j) + 1
            #         opposite = pos_i #+ _get_match_length(cigar_j) + 1
            #         if pos_i < cleavage_site:
            #             continue
            # if 0:
            #     if oligo_i: # R1 has oligo
            #         if not reverse_i: # ODN-R1...R2  =>
            #             print('#1')
            #             # match_span = _get_match_length(cigar_i)
            #             cleavage_site = pos_i 
            #             # cleavage_site = pos_j                    
            #             orientation = 0
            #             if pos_j > cleavage_site:
            #                 # print('<=R2 ODN-R1=>')
            #                 continue
            #             print('\t'.join(reads[i][-1]).strip())
            #             print('\t'.join(reads[j][-1]).strip())
            #             print(cleavage_site, oligo_i)

            #         else: # R2...R1-ODN
            #             # print('#2')
            #             orientation = 1
            #             match_span = _get_match_length(cigar_i)
            #             cleavage_site = pos_i + match_span + 1
            #             if pos_j < cleavage_site:
            #                 # print('<=R1-ODN R2=>')
            #                 continue
            #     elif oligo_j:
            #         if not reverse_j: # R1...R2-ODN
            #             # print('#3')
            #             orientation = 1
            #             cleavage_site = pos_j
            #             # match_span = _get_match_length(cigar_j)
            #             # cleavage_site = pos_j #+ match_span + 1
            #             if pos_i > cleavage_site:
            #                 # print('<=R1 ODN-R2=>')
            #                 continue
            #         else: # ODN-R2...R1
            #             # print('#4')
            #             orientation = 0
            #             match_span = _get_match_length(cigar_j)
            #             cleavage_site = pos_j + match_span + 1
            #             if pos_i < cleavage_site:
            #                 # print('<=R2-ODN R1=>')
            #                 continue
            # print(oligo_i, oligo_j, reverse_i, reverse_j)
            # print(cleavage_site)
            # if cleavage_site == 129528697:
            #     print(orientation, 'R1:{}:{}\t{}\tins={}\t{}\tR2:{}:{}\t{}\tins={}\t{}'.format('+-'[int(reverse_i)], oligo_i, pos_i, insert_i, cigar_i,'+-'[int(reverse_j)], oligo_j, pos_j, insert_j, cigar_j))
            # print(f'{chrom_i}\t{cleavage_site}\t{cleavage_site-pos_i}\t{cleavage_site-pos_j}\t{match_span}\t{reverse_i | reverse_j << 1 | oligo_i << 2 | oligo_j << 4:2x}')
            detected_ = [chrom_i, cleavage_site, orientation, pos_i, pos_j, insert_i, insert_j, oligo_i | (oligo_j << 4), match_span, i, j]
            # if chrom_i == 'chr3' and cleavage_site == 129528760:
            #     print(reads[0][0])
            # print('accepted', detected_)
            candidates.append(detected_)

    if len(candidates) == 0:
        return None
    #elif len(candidates) == 1:
        # detected = candidates[0]
    detected = list(sorted(candidates, key=lambda x_:abs(x_[4]) - abs(x_[5])))[0]
    # print(detected)
    return detected

def check_oligo(seq:str, oligo:str)->int:
    # if seq.find(oligo) >= 0:
    #     print(seq, oligo)
    if seq.find(oligo) >= 0:
        return 1
    return 0


def mark_oligo_states(reads:list, oligo:str, oligo_r:str=None)->list[int]:
    flags = []
    for r in reads:
        seq = r[7]
        p1 = seq.find(oligo)
        flag = 0
        if p1 >= 0:
            flag = 1 | (int(p1 == 0) << 1)#(p1 > 0 &&)) int(seq.find(oligo) >= 0)
        if oligo_r is not None:
            p2 = seq.find(oligo_r)
            if p2 >= 0:
                flag |= 4 | int(p2 == 0) << 3
            # flag |= (int(p2 >= 0) << 2) | (int(p2 == 0) << 3)
            # flag |= int(seq.find(oligo_r) >= 0) << 1
        # print(seq)
        # print(flag)
        flags.append(flag)
    return flags

def _get_match_length(cigar)->int:
    length = 0
    while m:=re.match('(\\d+)([A-Z])', cigar):
        op = m.group(2)
        span = int(m.group(1))
        if op == 'M':
            length += span
        elif op == 'D':
            length -= span
        elif op == 'I':
            length += span
        cigar = cigar[m.end():]
    return length


def _process_circleseq_reads(reads:list, **kwargs)->typing.List[typing.Any]:
    """Process paired-end reads to identify potential cleavage sites in CIRCLE-seq data.

    This function analyzes paired-end sequencing reads to detect integration sites of 
    double-stranded oligodeoxynucleotides (dsODNs) which indicate CRISPR-induced 
    double-strand breaks.

    Args:
        reads (list): A list of read alignments, where each read is represented as 
            a tuple containing (read_id, flag, chromosome, position, cigar_string, 
            mate_position, insert_size, sequence).
        **kwargs: Additional keyword arguments:
            - tolerance (int): Distance allowed (default: 0)
            - verbose (bool) : Verbosity

    Returns:
        List[Any] or None: If successful, returns a list containing:
            - chromosome: The chromosome where the cleavage site was detected
            - cleavage_site: The genomic position of the predicted cleavage site
            - pos_1: Position of the first read
            - pos_2: Position of the second read
            - flag : forward or reverse in 2-bit flag
            - index_1: Index of the first read
            - index_2: Index of the second read
        Returns None if no valid cleavage site is detected.

    Note:
        The function processes paired-end reads to identify potential CRISPR cut sites
        by looking for reads where one mate contains the dsODN sequence and the other
        mate maps to the genomic location. The relative orientation and position of 
        these reads are used to determine the precise cleavage site.
    """
    candidates = []
    window_size = kwargs.get('window_size', 1)
    # tolerance = kwargs.get('tolerance', 1)
    data = {}
    seq2chrom = {}
    logger = kwargs.get('logger') or logging.getLogger()
    for i in range(len(reads)):
        seqid, flag, chrom_i, pos_i, cigar_i, mate_i, insert_i, seq_i, _ = reads[i]
        if seqid not in data:
            data[seqid] = [[], []]
            seq2chrom[seqid] = chrom_i
            pass
        pos = pos_i
        while m := re.search('(\\d+)([A-Z])', cigar_i):
            mode = m.group(2)
            span = int(m.group(1))
            if mode == 'M':
                pos += span
            cigar_i = cigar_i[m.end():]
        start, end = pos_i, pos
        if flag & 0x10 == 0: # forward
            slot = 0
        else:
            slot = 1
        # print(slot, start, end, flag)
        data[seqid][slot].append((start, end, flag, i))
        pass
    # tolerance = 1
    # n_accepted = 0
    for seqid in data.keys():
        forward, reverse = data[seqid]
        if len(forward) == 0 or len(reverse) == 0:
            continue
        # print(forward, reverse)
        detected = None
        for sf, ef, ff, indf in forward:
            for sr, er, fr, indr in reverse:
                if ((ff | fr) & 0xC0) == 0xc0 and abs(er - sf) <= window_size:
                    detected = seq2chrom[seqid], er - 1, sf, int((ff & 0x80) == 0) | ((int((fr & 0x80) == 0)) << 1), indf, indr
                    break
                pass
            if detected: break
        if detected is not None:
            #n_accepted += 1
            #if n_accepted % 1000 == 0:
            # print(detected)
            # sys.stderr.write(f'\033[K{detected[0]}\t{detected[1]}\t{detected[2]}\t{detected[3]}\t{detected[4]:x}\n')
                # sys.stderr.flush()
            # print(n_accepted, detected)
            candidates.append(detected)
            pass
        pass
    return candidates

def mask_blacklist(pileup:pd.DataFrame, blacklist:str=None, with_mt:bool=False, **kwargs)->pd.DataFrame:
    logger = kwargs.get('logger', None) or logging.getLogger()
    if blacklist is None or not os.path.exists(blacklist):
        logger.warning(f'blacklist file {blacklist} does not exist, skipping blacklist processing')
        return pileup
    logger.info(f'loading blacklist from {blacklist}')
    bldata = genometrack.GenomeFile(blacklist)
    def _find_range(positions, start, end):
        left = 0
        right = len(positions)
        idx = -1
        while left < right:
            center = (left + right) // 2
            p = positions[center]
            if p < start:
                left = center + 1
            elif p > end:
                right = center
            else:
                idx = center
                break
        if idx >= 0:
            i = idx - 1
            idx_start = 0
            while i >= 0:
                if positions[i] < start:
                    idx_start = i + 1
                    break
                i -= 1
            i = idx
            idx_end = len(positions)
            while i < len(positions):
                if positions[i] > end:
                    idx_end = i
                    break
                i += 1
            return [idx_start, idx_end]
        return None
    n_reads_removed = 0
    n_sites_removed = 0    

    masked = np.array([False] * len(pileup), dtype=bool)

    for chrom in bldata.chromosomes:
        if not with_mt and re.match('(chr)?M', chrom):
            masked_index = pileup[pileup['chromosome'] == chrom].index
            masked[masked_index] = True
            continue
        sites = pileup[pileup['chromosome'] == chrom]
        positions = sites['position'].values
        for r in bldata[chrom]:
            start = r[0]
            end = r[1]
            br = _find_range(positions, start, end)
            if br is not None:
                # for i in range(br[0], br[1]):
                    #masked[i] = True
                masked_index = sites.iloc[br[0]:br[1]].index
                masked[masked_index] = True

    pileup['masked'] = masked
    return pileup[pileup['masked'] == False]

def fit_circleseq_accumulation(pileup:pd.DataFrame, method:str='loglog', **kwargs)->types.SimpleNamespace:
    model = kwargs.get('model', 'exponential')
    column = kwargs.get('column', -1)
    if column < 0:
        values = pileup.iloc[:,2:].sum(axis=1).values.flatten()
    else:
        values = pileup.iloc[:,column].values.flatten()
    if model == 'exponential' or model == 'geometric':
        params = fit_geometric_function_parameters(values)
    elif model == 'powerlaw':
        params = fit_powerlaw(values)
    alpha = params.alpha#['alpha']
    beta = params.beta#['beta']
    return types.SimpleNamespace(model=model, alpha=alpha, beta=beta)

def fit_guideseq_accumulation(pileup:pd.DataFrame, method:str='loglog', **kwargs)->types.SimpleNamespace:
    model = kwargs.get('model', 'powerlaw')
    return fit_circleseq_accumulation(pileup, model=model, **kwargs)

def detect_circleseq_cleavages(pileup:pd.DataFrame, parameters:types.SimpleNamespace, logger:logging.Logger=None)->pd.DataFrame:

    df = pd.DataFrame(columns=['chromosome', 'position', 'value', 'pval', 'qval'])
    return df

def detect_guideseq_cleavages(pileup:pd.DataFrame, parameters:types.SimpleNamespace, logger:logging.Logger=None)->pd.DataFrame:
    df = pd.DataFrame(columns=['chromosome', 'position', 'value', 'pval', 'qval'])
    return df


def save_info(info:dict, outdir:str, **kwargs)->str:
    logger = kwargs.get('logger', None) or loggin.getLogger()
    filename = os.path.join(outdir, 'info.json')
    with open(filename, 'w') as fo:
        try:
            json.dump(info, fo, indent=4)
        except Exception as e:
            logger.error(f'Failed to save info: {e}')
            for key, val in info.items():
                try:
                    json.dumps(val, indent=4)
                except:
                    sys.stderr.write(f'Failed to save property: {key} = {val}, {type(val)}')
                    # info[key] = str(val)
            raise
            # json.dump(info, fo)
    return filename

def save_accumulation(pileup:pd.DataFrame, outdir:str, **kwargs)->str:
    logger = kwargs.get('logger', None) or loggin.getLogger()
    is_sparse = kwargs.get('sparse', False)
    filename = os.path.join(outdir, 'reads.tsv')
    pileup.sort_values(by=['chromosome', 'position'], inplace=True)
    if is_sparse:
        chrom2num = {}
        n_cols = pileup.shape[1] - 2
        chroms = pileup['chromosome'].unique()
        # print(chroms)
        for i, c in enumerate(chroms):
            chrom2num[c] = i
        # pileup['chromosome'] = pileup['chromosome'].map(chrom2num)
        fn_sparse = os.path.join(outdir, 'reads_sparse.mtx')
        fn_chroms = os.path.join(outdir, 'reads_location.tsv')
        pileup[['chromosome', 'position']].to_csv(fn_chroms, sep='\t', index=False)

        sdf = pileup.iloc[:, 2:].astype(pd.SparseDtype("int", fill_value=0))
        scipy.io.mmwrite(fn_sparse, sdf.sparse.to_coo())#.to_numpy())

        diststat = pileup.iloc[:, 2:].sum(axis=0).values.flatten()
        dist_max = len(diststat) // 2
        distances = np.arange(-dist_max, len(diststat) - dist_max)
        df_dist = pd.DataFrame([distances, diststat], index=['distance', 'count']).T
        df_dist.to_csv(os.path.join(outdir, 'distance_distribution.tsv'), sep='\t', index=False)

        return fn_sparse
    else:
        pileup.to_csv(filename, sep='\t', index=False)  
        return filename

def save_significant_cleavages(cleavages:pd.DataFrame, outdir:str, **kwargs)->str:
    logger = kwargs.get('logger', None) or loggin.getLogger()
    qvalue_threshold = kwargs.get('qvalue_threshold', None)
    pvalue_threshold = kwargs.get('pvalue_threshold', None)
    if qvalue_threshold is None and pvalue_threshold is not None:
        cleavages = cleavages[cleavages['pvalue'] < pvalue_threshold]
    else:
        if qvalue_threshold is None:
                qvalue_threshold = 0.05
        cleavages = cleavages[cleavages['qvalue'] < qvalue_threshold]
    filename = os.path.join(outdir, 'cleavages.tsv')
    cleavages.sort_values(by=['chrom', 'position'], inplace=True)
    cleavages.to_csv(filename, sep='\t', index=False)  
    return filename

def save_cleavages(cleavages:dict[str, dict[int, list[int]]], outdir:str, **kwargs)->str:
    logger = kwargs.get('logger', None) or loggin.getLogger()
    filename = os.path.join(outdir, 'cleavages.tsv')
    # cleavages.to_csv(filename, sep='\t', index=False)  
    return filename

def save_fitting_parameters(parameters:types.SimpleNamespace, outdir:str, **kwargs)->str:
    params = vars(parameters)
    filename_params = os.path.join(outdir, 'fitting.json')
    with open(filename_params, 'w') as fo:
        json.dump(params, fo)
    return filename_params

def main():
    # l0, r0, l1, r1 = 100, 10, 20, 100
    # pval = run_parallel_mcmc(l0, r0, l1, r1, int(1e8))
    # print(pval)
    # exit()

    logger =tkutil.get_logger(os.path.basename(__file__))
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', default='bwa_pe/S1_PE.nsorted.bam')
    parser.add_argument('-o', '--outdir', default='output')
    parser.add_argument('--verbose', action='store_true')
    parser.add_argument('-w', type=int, default=-1, help='indicator scanning distance')
    parser.add_argument('-x', '--limit', type=int, default=0)
    parser.add_argument('--force', action='store_true', help='force reanalysis')
    parser.add_argument('--protocol', default='circleseq', choices=['circleseq', 'guideseq'])
    # parser.add_argument('--odn', default='auto')#default='TTAATTGAGTTGTCATATGTTAATAACGGT')
    # parser.add_argument('--odn-length', default=-1)#26)
    parser.add_argument('--blacklist', help='Blacklist file in BED format')
    parser.add_argument('--open', action='store_true', help='whether to open the output directory')
    parser.add_argument('--fitting-method', default='loglog', choices=['loglog', 'ks'], help='fitting method')
    parser.add_argument('--test', help='test mode')
    parser.add_argument('--with-mt', action='store_true', help='whether to include mitochondrial DNA')
    parser.add_argument('--with-bam', action='store_true', help='whether to include BAM file')

    args = parser.parse_args()
    auto_open = args.open
    outdir = args.outdir
    fn_bl = args.blacklist
    test_mode = args.test
    with_bam = args.with_bam

    fitting_method = args.fitting_method or 'loglog' # 'ks' or 'loglog'
    os.makedirs(outdir, exist_ok=1)
    logger = tkutil.instanciate_standard_logger(os.path.join(__file__))
    if args.verbose:
        logger.setLevel(10)
    if args.test:
        print('test')
        stats = fit_and_evaluate_circleseq_statistics(None, outdir=args.test, logger=logger, auto_open=auto_open)
#        cleavages = None
#        draw_circleseq_charts(cleavages, outdir=outdir, logger=logger)
        exit()

    protocol = args.protocol
    fn_input = args.i
    fn_blacklist = args.blacklist
    outdir = args.outdir
    forced = args.force
    n_limit = args.limit
    window_size = args.w
    with_mt = args.with_mt
    if window_size < 0:
        window_size = 1 if protocol == 'circleseq' else 5

    info = {
        'condition':{'blacklist':fn_blacklist, 'window.size':window_size, 'limit':n_limit, 
        'fitting.method':fitting_method, 'command':' '.join(sys.argv)},
        'protocol':protocol,
        'input':fn_input,
        'output':outdir,
        'analysis':{},
        'files':{
            'cleavage':os.path.join(outdir, 'cleavage.tsv'), # significant cleavages
            'reads':os.path.join(outdir, 'reads.tsv'),       # accumulated reads
            'fitting':os.path.join(outdir, 'fitting.json'),  # fitting parameters
        }
    }
    logger.info(json.dumps(info, indent=2))

    cleavages = accumulated_reads = pileup = stats = fitting_parameters = None
    if with_bam:
        fn_sam_paired = os.path.join(outdir, 'reads_selected.sam')
    else:
        fn_sam_paired = None

    baminfo = {'filename':fn_input, 'chromosome':{}}
    with pysam.Samfile(fn_input) as samfile:
        for chrom in samfile.references:
            baminfo['chromosome'][chrom] = int(samfile.lengths[samfile.references.index(chrom)])
    #print(json.dumps(baminfo, indent=2))
    info['input'] = baminfo
    # print(baminfo)
    if not forced:
        cached = load_cache(args, logger=logger)
        if cached.cached:
            stats = cached.stats
            pileup = cached.pileup
            accumulated_reads = dict(pileup=pileup, stats=stats)
            cleavages = cached.cleavages
            fitting_parameters = cached.fitting_parameters
            logger.info('using cached results')
            for key, val in cached.info.items():
                logger.info(f'{key}: {val}')
                info[key] = val
    if protocol == 'circleseq':
        if accumulated_reads is None:
            accumulated_reads = accumulate_circleseq_reads(fn_input, blacklist=fn_blacklist,window_size=window_size, limit=n_limit, logger=logger, samfile=fn_sam_paired)
            pileup = mask_blacklist(accumulated_reads.pileup, blacklist=fn_blacklist, with_mt=with_mt, logger=logger)            
            info['files']['reads'] = save_accumulation(pileup, outdir=outdir, logger=logger, sparse=True)
            info['stats'] = accumulated_reads.stats
            save_info(info, outdir=outdir, logger=logger)
            # save_accumulation(accumulated_reads, outdir=outdir, logger=logger)
        pileup = accumulated_reads.pileup
        stats = accumulated_reads.stats
        if fitting_parameters is None or test_mode:
            fitting_parameters = fit_circleseq_accumulation(pileup, method=fitting_method, logger=logger)
            info['files']['fitting'] = save_fitting_parameters(fitting_parameters, outdir=outdir, logger=logger)
        if cleavages is None or test_mode:
            cleavages = detect_circleseq_cleavages(pileup, fitting_parameters,logger=logger)
            info['files']['cleavage'] = save_cleavages(cleavages, outdir=outdir, logger=logger)
    elif protocol == 'guideseq':
        if accumulated_reads is None:
            dsODN = estimate_dsODN(fn_input, logger=logger)
            info['dsODN'] = vars(dsODN)
            accumulated_reads = accumulate_guideseq_reads(fn_input, oligo=dsODN.sequence, window_size=window_size, limit=n_limit, logger=logger, samfile=fn_sam_paired)
            #, blacklist=fn_blacklist, window_size=window_size, limit=n_limit, logger=logger)
            pileup = mask_blacklist(accumulated_reads.pileup, blacklist=fn_blacklist, with_mt=with_mt, logger=logger)
            info['files']['reads'] = save_accumulation(pileup, outdir=outdir, logger=logger, sparse=True)
            # save_accumulation(pileup, outdir=outdir, logger=logger)
        pileup = accumulated_reads.pileup
        stats = accumulated_reads.stats
        if fitting_parameters is None or test_mode:
            fitting_parameters = fit_guideseq_accumulation(pileup, method=fitting_method, logger=logger)
            info['files']['fitting'] = save_fitting_parameters(fitting_parameters, outdir=outdir, logger=logger)
        if cleavages is None or test_mode:
            cleavages = detect_guideseq_cleavages(pileup, fitting_parameters,logger=logger)
            info['files']['cleavage'] = save_cleavages(cleavages, outdir=outdir, logger=logger)
    else:
        raise ValueError(f'Unknown protocol: {protocol}')

    fn_info = os.path.join(outdir, 'run.info')
    logger.info('dumping')

    if with_bam:
        logger.info('convert SAM file into sorted BAM')
        fn_bam_paired = os.path.join(outdir, 'reads_filtered.bam')
        if os.path.exists(fn_sam_paired):
            cmd = ['samtools', 'sort', '-o', fn_bam_paired, fn_sam_paired]
            subprocess.check_call(cmd)
            cmd = ['samtools', 'index', fn_bam_paired]
            subprocess.check_call(cmd)
            # print(fn_sam_paired, fn_bam_paired)
            # exit()
            os.remove(fn_sam_paired)
        fn_bw = os.path.join(outdir, 'reads_filtered.bw')
        with pyBigWig.open(fn_bw, 'w') as bw:
            df_pu = pileup.sort_values(['chromosome', 'position'])
            aggr = df_pu.iloc[:,2:].sum(axis=1)
            df_aggr = pd.DataFrame({'chromosome': df_pu['chromosome'], 'position': df_pu['position'], 'value': aggr})
            df_aggr = df_aggr[df_aggr['value']>0]

            chromosomes = []
            touched_chroms = set()
            for chrom in df_aggr['chromosome'].values:
                if chrom not in touched_chroms:
                    chromosomes.append((chrom, baminfo['chromosome'][chrom]))
                    touched_chroms.add(chrom)
            # for chrom in baminfo['chromosome'].keys():
            #     if not with_mt and not re.match('chr\\d+$', chrom):
            #         continue
            #     chromosomes.append((chrom, baminfo['chromosome'][chrom]))
            bw.addHeader(chromosomes)


            # print(df_aggr)
            starts = df_aggr['position'].values
            ends = starts + 1
            
            bw.addEntries(df_aggr['chromosome'].astype(str).tolist(), starts.astype(int).tolist(), ends=ends.astype(int).tolist(), values=df_aggr['value'].values.astype(float).tolist())

            bw.close()
        subprocess.check_call(cmd)

        info['files']['bam'] = fn_bam_paired
        info['files']['bw'] = fn_bw
        # fn_sam_paired = os.path.join(outdir, 'reads_selected.sam')

    # results = process_circleseq_cleavages(cleavages, outdir=outdir, logger=logger)
    # print(results)
    # print(results.keys())

    # info["condition"]["command"] = ' '.join(sys.argv)
    # info["condition"]["fitting_method"] = fitting_method
    # info["condition"]["l_max"] = Lmax
    # info["condition"]["max_val"] = max_val
    # info["condition"]["using_frequency_data"] = using_frequency_data
    # info["condition"]["n_steps"] = n_steps_per_chain
    # info["condition"]["burnin"] = burnin
    # info["condition"]["thin"] = thin
    # info["condition"]["local_jump"] = local_jump
    # info["condition"]["local_prob"] = local_prob
    # info["condition"]["n_chains"] = n_chains
    # info["condition"]["n_threads"] = n_threads


    if args.blacklist:
        info['blacklist'] = fn_bl

#    if not os.path.exists(os.path.join(outdir, 'bincount.tsv')):

    if 0:
        stats = fit_and_evaluate_circleseq_statistics(results, outdir=outdir, logger=logger, auto_open=auto_open)
        detected_cleavages = evaluate_circleseq_accumulation(args)
        cleavages = detected_cleavages.cleavage #evaluate_circleseq_accumulation(args)
        filestats = detected_cleavages.stats
        if fn_bl:
            logger.info(f'mask using blacklist loaded from {fn_bl}\n')
            blacklist = genometrack.load_blacklist(fn_bl)
            cleavages = mask_blacklist(cleavages, blacklist, logger=logger)
        fn_info = os.path.join(outdir, 'run.info')
        logger.info('dumping')
        results = process_circleseq_cleavages(cleavages, outdir=outdir, logger=logger)
        # print(results)
        # print(results.keys())
        exit()
        stats = fit_and_evaluate_circleseq_statistics(results, outdir=outdir, logger=logger, auto_open=auto_open)
        #print(stats)
            # 'output': {'data':fn_dump, 'bedgraph':fn_bed, 'bincount':fn_freq},

        info['analysis']['bincount'] = results.bincount.tolist()
        #info['analysis']['filestats'] = filestats

        info['files'] = results.output.copy()
        # results = {'table':table, 'threshold':significance_occurrence, 'files':{'chat':fn_chart, 'stat':fn_stat, 'map':fn_map}}
#        'files':types.SimpleNamespace(fitting=fn_chart, stats=fn_stat, map=fn_map)}#':{'chat':fn_chart, 'stat':fn_stat, 'map':fn_map}}
    # print(stats)
        info['files'].update(stats=stats.files.stat, map=stats.files.map, fitting=stats.files.fitting, site=stats.files.site)
        info['analysis']['table'] = stats.table

    for key in info.keys():
        print(key)
        print(info[key])
        if isinstance(info[key], dict):
            print('#DICT')
            print(key, key.__class__)
            json.dumps(key)
            for elem, val in info[key].items():
                print(elem, val)
                json.dumps(val)
        else:
            json.dumps(info[key])

    with open(fn_info, 'w') as fo:
        json.dump(info, fo, indent=2)
        pass

if __name__ == '__main__':
    main()