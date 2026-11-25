import betageometric
import os, sys, re
import subprocess, io, argparse, logging, typing, json

sys.path.append(os.path.expanduser('~/share/tkscripts'))

import tkutil
import genometrack
import pysam

import numpy as np
import typing

import pandas as pd
import plotly.graph_objs as go
import plotly

import mcmc_numba
import statsmodels.stats.multitest

import types, typing
import scipy.optimize

# local package
import betageometric

def estimate_oligo_length(filename, **kwargs)->types.SimpleNamespace:
    """GUIDE-seq estimation of the length of dsODN, inserted oligomer.
    """
    test_size = kwargs.get('limit', 10000)
    span = kwargs.get('maxlength', 50)
    counts = np.zeros((4, span), dtype=np.int32)
    
    probe_size = 8
    proc = subprocess.Popen(
        ['samtools', 'view', filename], stdout=subprocess.PIPE)
    n_lines = 0
    probes = {}

    b2n = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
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
    # print(estimated_probe)
    proc.wait()
        
    proc = subprocess.Popen(
        ['samtools', 'view', filename], stdout=subprocess.PIPE)
    n_lines = 0
    b2n = {'A':0, 'C':1, 'G':2, 'T':3}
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
    # print(n_nucs)
#    ninfo = []
#    diffs = np.zeros(span)
    entropy = np.zeros(span)

    for i in range(probe_size, span - 1):
        if min(counts[:,i]) == 0:
            H = 0.0
        else:
            p = ratio[:,i]
            H = np.sum(-p * np.log2(p))
#        print(f'{i}\t{H:.4f}')
        entropy[i] = H
        pass
    diff = entropy[1:span] - entropy[:span-1]
    estimated_length = np.argmax(diff) + 1
    dmax = 0
    dmax_idx = -1
    for i in range(probe_size, span-1):
#        d = diff[i] - diff[i-1]
        if entropy[i+1] > 0.75 and diff[i] > dmax:#entropy[i] > 1.0:
            #print(i, entropy[i-1], entropy[i], diff[i-1], diff[i])
            #if diff[i] > dmax:
                dmax = diff[i]
                dmax_idx = i + 1
    # print(dmax_idx, dmax)
    # print(diff)
    # print(entropy)
    # print(estimated_length, dmax_idx)
    # #print(diff[estimated_length-1])
    # #print(entropy[estimated_length-1])
    # exit()
    res = {'length':int(estimated_length), 'entropy':entropy.astype(float).tolist(), 'probe':probe}
    # print(json.dumps(res, indent=1))
    return types.SimpleNamespace(res)

    
def estimate_oligo(filename, **kwargs)->list:
    
    verbose = kwargs.get('verbose', False)
    probe_estimation = estimate_oligo_length(filename, verbose=verbose)
    estimated_length = int(kwargs.get('size', -1))
    if estimated_length < 0:
        estimated_length = probe_estimation['length']
        if verbose:
            sys.stderr.write(f'{estimated_length=}\n')
    else:
        if verbose:
            sys.stderr.write(f'given_length={estimated_length}, estimated={probe_estimation['length']}\n')
    # if estimated_length <= 0:
    #     estimated_length = estimate_oligo_length(filename, verbose=verbose)
    #     print(estimated_length, ' is assumed')
    # else:
    #     print(estimated_length, ' is set')

    proc = subprocess.Popen(['samtools', 'view', filename], stdout=subprocess.PIPE)
    # print(kwargs)
    #estimated_length = int(kwargs.get('size', 30))
    buffer_size = int(kwargs.get('buffersize', 20))
    cache = {}
    steps = 10000
    num = 0
    for line in io.TextIOWrapper(proc.stdout, encoding='ascii'):
        items = line.split('\t')
        seq = items[9]
        # print(seq)
        # print(estimated_length)
        frag = seq[0:estimated_length]
        # print(frag, estimated_length, len(frag))
        cache[frag] = cache.get(frag, 0) + 1
        num += 1
        if num > steps:
            rev = {}
            for key in sorted(cache.keys(), key=lambda k:cache[k], reverse=True):
                rev[key] = cache[key]
                if len(rev) >= buffer_size:
                    break
            cache = rev
            # print(list(sorted(cache.keys(), key=lambda x:cache[x], reverse=True))[0:4])
            steps += 10000
        pass
    proc.stdout.close()
    proc.wait()
    #print(cache)
    # for key in sorted(cache.keys(), key=lambda x:cache[x], reverse=True):
    #     if cache[key] > 10:
    #         print(key, cache[key])
    key = list(sorted(cache.keys(), key=lambda x:cache[x], reverse=True))[0]
    probe_estimation['sequence'] = key
    return probe_estimation

#    proc = subprocess.Popen(['samtools', 'view'])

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

def output_cleavage_sites(cleavages:typing.Dict[str,typing.List[typing.Any]], filename:str, **kwargs)->str:
    with open(filename, 'w') as fo:
        for chrom in sorted(cleavages.keys(), key=lambda x_:_chrom2code(x_)):
            for pos in sorted(cleavages[chrom].keys()):
                toleft, toright = cleavages[chrom][pos]
                fo.write('{}\t{}\t{}\t{}\tleft={},right={}\n'.format(chrom, pos, pos + 1, toleft - toright, toleft, toright))#cleavages[chrom][pos]))
    return filename

def dump_cleavage_sites(cleavages:typing.Dict[str,typing.List[typing.Any]], filename:str, **kwargs)->str:
    sort_order = kwargs.get('sortby', 'position')
    with open(filename, 'w') as fo:
        for chrom in sorted(cleavages.keys(), key=lambda x_:_chrom2code(x_)):
            if sort_order == 'count':
                positions = sorted(cleavages[chrom].keys(), key=lambda p: sum(cleavages[chrom][p]), reverse=True)
            else:
                positions = sorted(cleavages[chrom])
            for pos in positions:#sorted(cleavages[chrom].keys(), key=lambda p: sum(cleavages[chrom][p]), reverse=True):
            # for pos, num in sorted(cleavages[chrom].items(), key=lambda x_:x_[1], reverse=True):
                # if num > 4:
                toleft, toright = cleavages[chrom][pos]
                fo.write('{}\t{}\t{}\t{}\n'.format(chrom, pos, toleft, toright))#cleavages[chrom][pos]))
                # pass
            pass
        pass
    return filename

#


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
        flag = int(seq.find(oligo) >= 0)
        if oligo_r is not None:
            flag |= int(seq.find(oligo_r) >= 0)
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

def process_reads(reads:list, oligo:str, oligo_r:str=None, **kwargs)->typing.List[typing.Any]:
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
    # print(oligo_marks)

    # detected = None
    tolerance:int = kwargs.get('tolerance', 0)
    candidates = []
    # print(reads[0])
    # print(len(reads[0]))
    for i in range(n):
        _, flag, chrom_i, pos_i, cigar_i, mate_i, insert_i, seq_i = reads[i]
        # sid, flag, chrom_i, pos_i, cigar_i, mate_i, insert_size, seq_i = reads[i]
        oligo_i = oligo_marks[i]
        reverse_i = (flag & 0x10) != 0

        for j in range(i + 1, n):
            _, flag_j, _, pos_j, cigar_j, mate_j, insert_j, seq_j = reads[j]
            oligo_j = oligo_marks[j]
            if (oligo_i == oligo_j):#!= 0) == (oligo_j != 0):
                # print('eithor R1 or R2 should have dsODNs')
                continue

            reverse_j = (flag_j & 0x10) != 0
            if reverse_i == reverse_j:
                # print(i, j, n, 'opposite')
                continue
            orientation = None
            if oligo_i: # R1 has oligo
                if not reverse_i: # ODN-R1...R2  =>
                    # print('#1')
                    cleavage_site = pos_i
                    orientation = 0
                    if pos_j < cleavage_site:
                        # print('<=R2 ODN-R1=>')
                        continue
                else: # R2...R1-ODN
                    # print('#2')
                    orientation = 1
                    cleavage_site = pos_i + _get_match_length(cigar_i) + 1
                    if pos_j > cleavage_site:
                        # print('<=R1-ODN R2=>')
                        continue
            elif oligo_j:
                if not reverse_j: # R1...R2-ODN
                    # print('#3')
                    orientation = 1
                    cleavage_site = pos_j + _get_match_length(cigar_j) + 1
                    if pos_i < cleavage_site:
                        # print('<=R1 ODN-R2=>')
                        continue
                else: # ODN-R2...R1
                    # print('#4')
                    orientation = 0
                    cleavage_site = pos_j
                    if pos_i > cleavage_site:
                        # print('<=R2-ODN R1=>')
                        continue
            # print(oligo_i, oligo_j, reverse_i, reverse_j)
            # print(cleavage_site)
            # if cleavage_site == 129528697:
            #     print(orientation, 'R1:{}:{}\t{}\tins={}\t{}\tR2:{}:{}\t{}\tins={}\t{}'.format('+-'[int(reverse_i)], oligo_i, pos_i, insert_i, cigar_i,'+-'[int(reverse_j)], oligo_j, pos_j, insert_j, cigar_j))
            detected_ = [chrom_i, cleavage_site, orientation, pos_i, pos_j, insert_i, insert_j, oligo_i | (oligo_j << 2)]
            # if chrom_i == 'chr3' and cleavage_site == 129528760:
            #     print(reads[0][0])
            # print('accepted', detected_)
            candidates.append(detected_)

    if len(candidates) == 0:
        return None
    #elif len(candidates) == 1:
        # detected = candidates[0]
    detected = list(sorted(candidates, key=lambda x_:abs(x_[4]) + abs(x_[5])))[0]
    # print(detected)
    return detected

def pile_fragments(cleavages, pair_info, **kwargs)->typing.Dict[str,typing.Dict[int,int]]:
    items = pair_info
    chrom = items[0]
    cleavage_site = items[1]
    orientation = items[2]
    # chrom, cleavage_site, orientation, pos1, pos2, insert_i, insert_j, oligo_flags = pair_info
    #     print('piling', pair_info)
    if chrom not in cleavages:
        cleavages[chrom] = {}
    # if cleavage_site == 129528760:
    #     print(cleavages[chrom].get(cleavage_site, -1))
    if cleavage_site not in cleavages[chrom]:
        cleavages[chrom][cleavage_site] = [0,0]
    cleavages[chrom][cleavage_site][orientation] += 1#= cleavages[chrom].get(cleavage_site, 0) + 1
    return cleavages

def pile_circleseq_fragments(cleavages, pair_info, **kwargs)->typing.Dict[str,typing.Dict[int,int]]:
    items = pair_info
    chrom = items[0]
    lpos = items[1]
    rpos = items[2]
    if chrom not in cleavages:
        cleavages[chrom] = {}

    for pos in lpos, rpos:
        if pos not in cleavages[chrom]:
            cleavages[chrom][pos] = [0, 0]
    cleavages[chrom][lpos][0] += 1
    cleavages[chrom][rpos][1] += 1
    return cleavages

def output_guideseq_indicator(cleavages, filename, **kwargs)->str:
    """
    cleavages : dict(str, dict(int, list[int]))

    """
    width = kwargs.get('width', 10)
    threshold = kwargs.get('threshold', 100)
    filename_histogram = kwargs.get('histogram', None)
    histogram_bin = kwargs.get('binsize', 1)
    if filename_histogram is not None:
        histogram = {}
    else:
        histogram = None
    # print(cleavages)
    # print(cleavages.keys())
    span = width // 2

    with open(filename, 'w') as fo:
        for chrom in sorted(cleavages.keys(), key=lambda x:_chrom2code(x)):      
            positions = list(sorted(cleavages[chrom].keys()))
            for i in range(len(positions)):
                p = positions[i]
                l0, r0 = cleavages[chrom][p]
                l0 = float(l0)
                r0 = float(r0)
                LR_max = None
                max_value = 0.
                pos = p
                for j in range(max(0, i - span), min(len(positions), i + span + 1)):
                    # for j in range(i + 1, len(positions)):
                    q = positions[j]
                    if abs(p - q) > width: continue
                    # if q - p > width: break
                    l1, r1 = cleavages[chrom][q]
                    value = l0 * r1 - r0 * l1
                    if abs(value) > abs(max_value):
                        max_value = value
                        LR_max = [l1, r1]
                        pos = (p + q) // 2
                if histogram is not None:
                    bin = int(np.floor(max_value / histogram_bin))
                    if bin not in histogram: histogram[bin] = 0
                    histogram[bin] += 1
                if abs(max_value) > threshold:
                    fo.write('{}\t{}\t{}\t{:.1f}\tL0={},R0={},L1={},R2={}\n'.format(chrom, p, pos + 1, max_value, l0, r0, LR_max[0], LR_max[1]))
    if histogram:
        with open(filename_histogram, 'w') as fo:
            fo.write('bin\tvalue\tcount\n')
            for val in sorted(histogram.keys()):
                fo.write('{}\t{}\t{}\n'.format(val, val * histogram_bin, histogram[val]))
    return filename                          


import numpy as np                             
def mask_blacklist(cleavages:typing.Dict[str,typing.Dict[int, typing.List]], blacklist:genometrack.GenomeFile, **kwargs)->typing.Dict[str,typing.Dict[str,typing.Dict[int,typing.List]]]:
    logger = kwargs.get('logger', None) or logging.getLogger()
    logger.info('blacklist')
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
    masked = {}
    for chrom in blacklist.chromosomes:
        if chrom not in cleavages:
            continue
        if chrom not in blacklist:
            continue
        positions = sorted(cleavages[chrom].keys())
        # print(blacklist[chrom])
        accepted = [True] * len(positions)
        for r in blacklist[chrom]:
            start = r[0]
            end = r[1]
            # print(r)
            br = _find_range(positions, start, end)
            changed = False
            if br is not None:
                # print(br)
                for i in range(br[0], br[1]):
                    accepted[i] = False
                    # n_reads_removed += sum(cleavages[chrom].pop(positions[i]))
                    n_sites_removed += 1
                    changed = True
            if changed:
                positions = sorted([positions[i] for i in range(len(positions)) if accepted[i]])
                data = {}
                for i in range(len(positions)):
                    if accepted[i]:
                        data[positions[i]] = cleavages[chrom][positions[i]]
            else:
                data = cleavages[chrom]
            cleavages[chrom] = data
    logger.info('{} reads on {} sites were removed by blacklist processing'.format(n_reads_removed, n_sites_removed))
    return cleavages


def process_circleseq_reads(reads:list, **kwargs)->typing.List[typing.Any]:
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
            - orientation: The orientation of the integration (0 or 1)
            - pos_1: Position of the first read
            - pos_2: Position of the second read
            - insert_size_1: Insert size of the first read
            - insert_size_2: Insert size of the second read
            - pair_state: 
        Returns None if no valid cleavage site is detected.

    Note:
        The function processes paired-end reads to identify potential CRISPR cut sites
        by looking for reads where one mate contains the dsODN sequence and the other
        mate maps to the genomic location. The relative orientation and position of 
        these reads are used to determine the precise cleavage site.
    """
    candidates = []
    tolerance = kwargs.get('tolerance', 1)
    data = {}
    seq2chrom = {}
    logger = kwargs.get('logger') or logging.getLogger()
    for i in range(len(reads)):
        seqid, flag, chrom_i, pos_i, cigar_i, mate_i, insert_i, seq_i = reads[i]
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
        data[seqid][slot].append((start, end, flag))
        pass
    tolerance = 1
    for seqid in data.keys():
        forward, reverse = data[seqid]
        # print(f'{forward[0]=}-{forward[1]=} <-> {reverse[0]}-{reverse[1]}, ?:{forward[1]<reverse[0]}')
        if len(forward) == 0 or len(reverse) == 0:
            continue
        detected = None
        for sf, ef, ff in forward:
            for sr, er, fr in reverse:
                if ((ff | fr) & 0xC0) == 0xc0 and abs(er - sf) <= tolerance:
                    # print(forward[0], '-', forward[1], reverse)
                    detected = seq2chrom[seqid], er - 1, sf #(sf + er) // 2, int((ff & 0x80) == 0) 
                    # detected = seq2chrom[seqid], (sf + er) // 2, int((ff & 0x80) == 0) 
                    # detected = seq2chrom[seqid], (sf + er) // 2, int((ff & 0x80) == 0) 
                    logger.info(f'{seq2chrom[seqid]}\t{sf}-{ef}\t{sr}-{er}\t{er-sf}\t{ff&0xc0:x}\t{fr&0xc0:x}')#, ff, fr, (ff & 0xC0) >> 6, (fr & 0xC0) >> 6)
        # print(seqid[-12:], forward, reverse)

                    break
                pass
            if detected: break
        if detected:
            candidates.append(detected)
            pass
        pass
    return candidates

def evaluate_circleseq_accumulation(args)->types.SimpleNamespace:#dict[str, typing.Any]:
    prev = None
    reads = []

    n_lines = n_reads = n_pairs = n_lowqual = n_mt = n_nuclear = 0
    n_mapped = n_unmapped = n_nomates = n_unpair = 0
    n_fragments = 0
    limit = args.limit or 0
    fn_bam = args.i

    proc = subprocess.Popen(['samtools', 'view', fn_bam], stdout=subprocess.PIPE)
    n_lines = 0
    verbose = args.verbose
    cleavages = {}

    with io.TextIOWrapper(proc.stdout, encoding='ascii') as fi:
        for line in fi:
            n_lines += 1
            # print(n_lines, line[0:30])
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
            if chrom in ('chrM', 'chrMT'): # skip mitochondria
                n_mt += 1
                continue
            n_nuclear += 1
            read_position = int(items[3])
            mate_position = int(items[7])
            insert_size = int(items[8])
            seq = items[9]
            if prev is not None and prev != sid:
                # print(reads)
                n_reads += 1
                n_fragments += 1
                if objs := process_circleseq_reads(reads, verbose=verbose):
                    n_pairs += 1
                    for obj in objs:
                        # print(obj)
                        cleavages = pile_circleseq_fragments(cleavages, obj)
                else:
                    n_unpair += 1
                prev = sid
                reads = []
            reads.append([sid, flag, chrom, read_position, cigar, mate_position, insert_size, seq])
            prev = sid
            pass
        pass

    results = {'cleavage':cleavages, 
        'stats':dict[str,int](lines=n_lines, reads=n_reads, pairs=n_pairs,
        lowQC=n_lowqual, mitochondria=n_mt, nuclear=n_nuclear,
        mapped=n_mapped, unmapped=n_unmapped, fragments=n_fragments)}
    return types.SimpleNamespace(results)#results#cleavages

# def  mask_by_blacklist(piled_fragments:dict, blacklist_filename:str, **kwargs):
#     verbose = kwargs.get('verbose', False)
    
#     blacklist = genometrack.load_blacklist(blacklist_filename)

#     masked = {}
#     for chrom in blacklist.chromosomes:
#         if chrom not in 
# #            pos = blacklist[chrom]
#         accepted = []
#         for pos in 
#         for r in blacklist[chrom]:
#             for i in range()

#def dump_circleseq_results(results:dict, **kwargs):

import scipy.stats
import numpy as np
import random

import numpy as np
from numba import jit, prange
import random
import numpy as np
from numba import jit, prange
import random

# 1. 計算ロジック（MCMCのコア部分）を独立した関数にする
# これは並列化せず（parallel=False）、単一スレッドでの高速化に徹する
@jit(nopython=True, fastmath=True)
def _run_single_chain(Li, Ri, Lj, Rj, iters, obs_diff):
    local_count = 0
    
    curr_n11 = Li
    curr_n12 = Ri
    curr_n21 = Lj
    curr_n22 = Rj
    
    for _ in range(iters):
        # --- 提案と採択 ---
        if random.random() < 0.5:
            move = 1
            # ratio計算のインライン化（関数呼び出しオーバーヘッド削減）
            if curr_n12 <= 0 or curr_n21 <= 0:
                ratio = 0.0
            else:
                ratio = (curr_n12 * curr_n21) / ((curr_n11 + 1) * (curr_n22 + 1))
        else:
            move = -1
            if curr_n11 <= 0 or curr_n22 <= 0:
                ratio = 0.0
            else:
                ratio = (curr_n11 * curr_n22) / ((curr_n12 + 1) * (curr_n21 + 1))
        
        accepted = False
        if ratio > 0:
            if ratio >= 1.0:
                accepted = True
            else:
                if random.random() < ratio:
                    accepted = True
        
        if accepted:
            curr_n11 += move
            curr_n12 -= move
            curr_n21 -= move
            curr_n22 += move
            
        # --- 統計量チェック ---
        curr_diff = abs(curr_n11 * curr_n22 - curr_n21 * curr_n12)
        if curr_diff >= obs_diff:
            local_count += 1
            
    return local_count

# 2. 並列化を担当する外側の関数
# 内側の複雑さを隠蔽したため、Numbaは単純なリダクションとして処理できる
@jit(nopython=True, parallel=True, nogil=True)
def run_parallel_mcmc(Li, Ri, Lj, Rj, total_iter, num_threads=8):
    # float等の入力対策
    Li, Ri, Lj, Rj = int(Li), int(Ri), int(Lj), int(Rj)
    total_iter = int(total_iter)
    num_threads = int(num_threads)
    
    iters_per_thread = total_iter // num_threads
    obs_diff = abs(Li * Rj - Lj * Ri)
    
    total_extreme_count = 0
    
    # prangeによる並列実行
    for i in prange(num_threads):
        # ここで関数を呼ぶだけにするのがコツ
        count = _run_single_chain(Li, Ri, Lj, Rj, iters_per_thread, obs_diff)
        
        # Numbaは「関数戻り値の単純な加算」であればリダクションを正しく認識する
        total_extreme_count += count
        
    return total_extreme_count / total_iter

# -------------------------------------------------------
# 直接サンプリング版（推奨）も同様に構造化する場合
# -------------------------------------------------------
@jit(nopython=True, fastmath=True)
def _run_single_batch_direct(Li, Ri, Lj, Rj, iters, obs_deviation, expected_Li, M, n, N):
    local_count = 0
    for _ in range(iters):
        sim_Li = np.random.hypergeometric(N, M - N, n)
        if abs(sim_Li - expected_Li) >= obs_deviation:
            local_count += 1
    return local_count

@jit(nopython=True, parallel=True, nogil=True)
def fisher_direct_sampling_numba(Li, Ri, Lj, Rj, total_iter):
    Li, Ri, Lj, Rj = int(Li), int(Ri), int(Lj), int(Rj)
    
    # CPUコア数に合わせてチャンク分割（自動設定）
    # 手動設定したい場合は引数で渡す
    num_chunks = 16 
    iters_per_chunk = int(total_iter // num_chunks)
    
    M = Li + Ri + Lj + Rj
    n = Li + Ri
    N = Li + Lj
    expected_Li = n * N / M
    obs_deviation = abs(Li - expected_Li)
    
    total_count = 0
    
    for i in prange(num_chunks):
        c = _run_single_batch_direct(Li, Ri, Lj, Rj, iters_per_chunk, obs_deviation, expected_Li, M, n, N)
        total_count += c
        
    return total_count / total_iter

def process_circleseq_cleavages(cleavages:dict, **kwargs)->types.SimpleNamespace:
    outdir = kwargs.get('outdir', 'outs')
    # verbose = kwargs.get('verbose', False)
    os.makedirs(outdir, exist_ok=1)
    fn_dump = os.path.join(outdir, 'dump.tsv')
    fn_bed = os.path.join(outdir, 'pileup.bedGraph')
    logger = kwargs.get('logger', logging.getLogger())
    fn_freq = os.path.join(outdir, 'bincount.tsv')
    fn_ind = os.path.join(outdir, 'indicator.tsv')
    width = kwargs.get('width', 1)


    # dump all
    # bincounts = np.zeros((1, 2), dtype=np.int32)
    logger.info('processing bed graph')
    oc = []

    chromosomes = sorted(cleavages.keys(), key=_chrom2code)
    lval = []
    rval = []
    positions = []
    chroms = []
    for cn in chromosomes:
        positions += list(sorted(cleavages[cn]))
        chroms += [cn] * len(cleavages[cn])
        values = [cleavages[cn][pos] for pos in sorted(cleavages[cn].keys())]
        lval += [x[0] for x in values]
        rval += [x[1] for x in values]
    Lfreq = np.array(lval, dtype=np.int32)
    Rfreq = np.array(rval, dtype=np.int32)
    Lfreq = Lfreq[Lfreq>0]
    Rfreq = Rfreq[Rfreq>0]
    n_loci = len(positions)
    logger.info('precalculate p-values')
    pvalue_calculator = betageometric.BetaGeometricPValueCalculator(Lfreq, Rfreq)
    print(dir(pvalue_calculator))
    logger.info('parameters={}'.format(str(pvalue_calculator.parameters)))

    pvalues = []
    dists = []
    with open(fn_dump, 'w') as fo, open(fn_bed, 'w') as fo_bed:
        index = 0
        while index < n_loci:
            head = max(index-width, 0)
            tail = min(index+width, n_loci)
            c0 = chroms[index]
            pos = positions[index]
            l0 = lval[index]
            r0 = rval[index]
            pval_min = 1.0
            dist = -1
            for i in range(head, tail):
                if i == index:
                    continue
                if chroms[i] == c0 or abs(positions[i] - pos) <= width:
                    q = positions[i]
                    l1 = lval[i]
                    r1 = rval[i]
                    pval = pvalue_calculator.query(l0, r0, l1, r1)
                    if pval < pval_min:
                        pval_min = pval
                        dist = q - pos
                        pass
                    pass
                pass
            if pval_min < 0.05:
                print(f'{c0}\t{pos}\t{l0}\t{r0}\t{pval_min:.3e}')
            pvalues.append(pval_min)
            dists.append(dist)
            index += 1
            pass
        pass
    df = pd.DataFrame({'chromosome':chroms, 'position':positions, 'L':lval, 'R':rval, 
    'pval':pvalues, 'distance':dists})
    print(df)
    exit()
    return df







        #     index += 1

        # for chrom in chromosomes:
        #     data = cleavages[chrom]
        #     positions = list(sorted(data.keys()))
        #     for i, pos in enumerate(positions):
        #         l0 = lval[index]
        #         r0 = rval[index]

        #         l0, r0 = data[pos][0:2]
        #         j = max(-i, -width)
        #         tail = min(width, len(positions)-i-1)
        #         pair_pos = -1
        #         max_ind = 0
        #         max_logp = 1
        #         if l0 + r0 < 10:
        #             max_ind = 0
        #             max_logp = 0.0
        #         else:
        #             while j <= tail:
        #                 # if j != 0:
        #                 q = positions[i+j]
        #                 if i != j and abs(pos - q) <= width:
        #                     l1, r1 = data[q][0:2]
        #                     pval = pvalue_calculator.query(l0, r0, l1, r1)
        #                     # pval = run_parallel_mcmc(l0, r0, l1, r1, int(1e8))
        #                     print(f'{chrom}\t{pos}\t{l0}\t{r0}\t{l1}\t{r1}\t{pval:.3e}')
        #                     # pval = run_parallel_mcmc(l0, r0, l1, r1, 1e8)
        #                     indicator = l0 * r1 - l1 * r0
        #                     logp = -np.log10(max(pval, 1e-20))
        #                     #indicator = l0 * r1 - l1 * r0
        #                     if max_logp < logp:#max_ind < indicator:
        #                         max_ind = indicator
        #                         max_logp = logp
        #                         pair_pos = q
        #                         pass
        #                     pass
        #                 j += 1
        #                 pass
        #         fo.write(f'{chrom}\t{pos}\t{l0}\t{r0}\t{pair_pos}\t{max_ind}\t{max_logp:.3f}\n')
        #         fo_bed.write('{}\t{}\t{}\t{}\n'.format(chrom, pos, pos + 1, max_ind))
        #         oc.append([chrom, pos, l0, r0, abs(max_ind)])
        #         index += 1
        #         pass
        #     pass
        # pass

            # data = sorted(cleavages[chrom][pos]
            # for pos, cnt in cleavages[chrom].items():


            # for pos, cnt in cleavages[chrom].items():
            #     # print(chrom, pos, cnt, cnt[0] + cnt[1])
            #     oc.append(cnt[0] + cnt[1])
            #     # bed.append([chrom, pos, cnt[0] + cnt[1]])
            #     fo.write('{}\t{}\t{}\t{}\n'.format(chrom, pos, cnt[0], cnt[1]))
            #     fo_bed.write('{}\t{}\t{}\t{}\n'.format(chrom, pos, pos + 1, cnt[0] + cnt[1]))
            #     pass
            # pass
    # print(oc)
    logger.info('bincount evaluation')
    df_oc = pd.DataFrame(oc, columns=['chromosome', 'position', 'L', 'R', 'indicator', '-Log10(pval)'], dtype=np.int32)
    # print(df_oc)
    Lfreq = np.bincount(df_oc['L'].values.flatten())
    Rfreq = np.bincount(df_oc['R'].values.flatten())
    if Lfreq.size < Rfreq.size:
        Lfreq = np.concat(Lfreq, [0] * (Rfreq.size - Lfreq.size))
    elif Lfreq.size > Rfreq.size:
        Rfreq = np.concat(Rfreq, [0] * (Lfreq.size - Rfreq.size))

    #bincounts = np.bincount(df_oc.iloc[:,0:2], axis=0)
    #print(bincounts)
#    print(pd.DataFrame({'occurrence':bincounts}))
    with open(fn_freq, 'w') as fo:
        fo.write('occurrence\tL\tR\n')
        for i in range(1, Lfreq.size):#, Rfreq.size))
        # for i in range(1, bincounts.shape[0]):#len(bincounts)):
            fo.write(f'{i}\t{Lfreq[i]}\t{Rfreq[i]}\t\n')
            pass
        pass
    with open(fn_ind, 'w') as fo:
        for i, n in enumerate(np.bincounts(df_oc.iloc[:,2])):
            if i > 0 and n > 0:
                fo.write(f'{i}\t{n}\n')
    results = {
        'output': {'data':fn_dump, 'bedgraph':fn_bed, 'bincount':fn_freq, 'indicator':fn_ind},
        'bincount':[Lfreq, Rfreq],
        'result':df_oc, 
        'cleavage':cleavages,
        'fitting':pvalue_calculator.parameters
    }
    return types.SimpleNamespace(results)

    
import numpy as np
from numba import njit

@njit(cache=True)
def _powerlaw_sum(beta, start, end):
    s = 0.0
    for n in range(start, end + 1):
        s += n ** beta
    return s

import numpy as np
from numba import njit
import mpmath as mp

# --------------------------------------------
# mpmath版 (高精度)
# --------------------------------------------
def p_value_powerlaw_discrete_mpmath(n_obs, beta, n_min=1, n_max=None):
    """
    高精度版: Hurwitz ζ関数または有限上限和でp値を計算
    """
    # β > -1 なら有限上限で正規化
    if beta >= -1:
        if n_max is None:
            raise ValueError("beta >= -1 の場合、有限上限 n_max が必要です。")
        total = sum([n**beta for n in range(n_min, n_max + 1)])
        tail = sum([n**beta for n in range(n_obs, n_max + 1)])
        p = tail / total
    else:
        num = mp.zeta(-beta, n_obs)
        den = mp.zeta(-beta, n_min)
        p = num / den
    return float(min(max(p, 0.0), 1.0))


# --------------------------------------------
# 高速版 (Numba)
# --------------------------------------------
@njit(cache=True)
def _partial_sum(beta, start, end):
    s = 0.0
    for n in range(start, end + 1):
        s += n ** beta
    return s

def p_value_powerlaw_discrete_fast(n_obs, beta, n_min=1, n_max=10**6):
    """
    高速近似版: 有限上限正規化対応
    """
    total = _partial_sum(beta, n_min, n_max)
    tail = _partial_sum(beta, n_obs, n_max)
    p = tail / total
    return float(min(max(p, 0.0), 1.0))


# --------------------------------------------
# ゲートウェイ関数
# --------------------------------------------
def p_value_powerlaw_discrete(n_obs, beta, n_min=1, n_max=10**6, precision_threshold=1e-6):
    """
    β < -1 の場合は厳密に ζ関数で、
    β >= -1 の場合は有限上限で正規化して近似。
    """
    if beta < -1:
        return p_value_powerlaw_discrete_mpmath(n_obs, beta, n_min)
    else:
        # β >= -1 は有限上限必須
        return p_value_powerlaw_discrete_fast(n_obs, beta, n_min, n_max)

def p_value_powerlaw_finite(n_obs, beta, n_min=1, n_max=10**6):
    """
    冪乗分布 P(n) ∝ n^β, -1 < β < 0 の有限上限付きモデルに対する片側P値
    
    Parameters
    ----------
    n_obs : int
        観測値
    beta : float
        指数（-1 < β < 0）
    n_min : int, optional
        最小値（デフォルト1）
    n_max : int, optional
        上限値（有限である必要あり）
    
    Returns
    -------
    float
        P(X >= n_obs)
    """
    if not (-1 < beta < 0):
        raise ValueError("この関数は -1 < β < 0 の場合のみ有効です。")

    if n_obs > n_max:
        return 0.0
    if n_obs < n_min:
        n_obs = n_min

    total = _powerlaw_sum(beta, n_min, n_max)
    tail = _powerlaw_sum(beta, n_obs, n_max)
    p = tail / total

    # 数値誤差防止
    return float(min(max(p, 0.0), 1.0))

def storey_q_value(p_values, lambda_vals=np.arange(0.05, 0.96, 0.05)):
    """
    StoreyのQ値（q-value）を計算し、真の帰無仮説の割合（pi_0）を推定します。
    
    Q値は、帰無仮説が真であると誤って棄却される割合（FDR）の最小値です。
    pi_0の推定には、Storeyが提案した保守的な最小値推定法を使用します。

    Args:
        p_values (np.ndarray): 元のP値の配列。
        lambda_vals (np.ndarray): pi_0を推定するためのlambda（ラムダ）の閾値の配列。

    Returns:
        tuple: (Q値の配列, 推定されたpi_0)
    """
    m = len(p_values)
    
    # 1. pi_0 の推定
    pi0_estimates = []
    for l in lambda_vals:
        # P_i > lambda の個数（帰無仮説とみなされる P値）を数える
        num_accepted = np.sum(p_values >= l)
        
        # pi_0(lambda) = (#P_i > lambda) / (m * (1-lambda))
        pi0_hat = num_accepted / (m * (1 - l))
        pi0_estimates.append(min(pi0_hat, 1.0)) # pi_0 は 1.0 を超えない
    
    # 最も保守的な推定値として最小の pi_0 を採用
    pi0_storey = np.min(pi0_estimates)

    # 2. P値を昇順にソートし、元のインデックスを保持
    sorted_p_indices = np.argsort(p_values)
    sorted_p = p_values[sorted_p_indices]
    
    # 3. Q値の計算（BH法の手順に pi_0 を乗じる）
    q_values = np.zeros(m)
    
    # ソートされたP値に対して、BH法の手順を逆順に実行
    for i in range(m - 1, -1, -1):
        # 順位（1から m）
        rank = i + 1
        
        # Storey Q値 = P_i * m * pi_0 / rank
        q_value_bh_scaled = sorted_p[i] * m * pi0_storey / rank
        
        # FDR制御のための累積最小値の適用 (Q_i = min(Q_i, Q_{i+1}))
        if i == m - 1:
            q_values[i] = q_value_bh_scaled
        else:
            q_values[i] = min(q_value_bh_scaled, q_values[i+1])

    # Q値も 1.0 を超えないようにする
    q_values = np.minimum(q_values, 1.0)
    
    # 4. Q値を元のP値の順序に戻す
    original_order_q_values = np.zeros(m)
    original_order_q_values[sorted_p_indices] = q_values
    
    return original_order_q_values, pi0_storey

def fit_geometric_function_parameters(X_data, Y_data, **kwargs)->types.SimpleNamespace:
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
    return types.SimpleNamespace(alpha=alpha_est, p=p_est)

def fit_and_evaluate_circleseq_statistics(data:dict, outdir='outs', **kwargs):
    bincounts = None
    fn_bc = os.path.join(outdir, 'bincount.tsv')
    fn_dumped = os.path.join(outdir, 'dump.tsv')
    cleavage_map = None
    qthr = kwargs.get('qvalue_threshold', 0.05)
    def _load_dump(fn):
        with open(fn, 'r') as f:
            for line in f:
                chrom, pos, cnt0, cnt1 = line.strip().split('\t')
                yield chrom, int(pos), int(cnt0), int(cnt1) 
                pass
            pass
        pass
    if data is not None:#bincounts is None:
        if hasattr(data, 'bincount'):#'bincount' in data:
            bincounts = data.bincount#['bincount']
        elif hasattr(data, 'files') and hasattr(data.files, 'bincount'):# 'files' in data or 'bincount' in data['files']:
            bincounts = pd.read_csv(data.files.bincount, sep='\t', index_col=0, header=False)['occurrence'].values.flatten()
            pass
        pass
    if bincounts is None:
        #fn_bc = os.path.join(outdir, 'bincount.tsv')
        # print(fn_bc)
        if os.path.exists(fn_bc):
            df = pd.read_csv(fn_bc, sep='\t', index_col=0)
            bincounts = np.concat([[0], df['occurrence'].values.flatten()])
            pass
        else:
            bincounts = []
            for r in _load_dump(fn_dumped):
                chrom, pos, cnt0, cnt1 = r
                if chrom == 'chrM':
                    continue
                n = cnt0 + cnt1
                if n > 0:
                    if n >= len(bincounts):
                        bincounts.extend([0] * (n - len(bincounts)))
                        pass
                    bincounts[n] += 1
                    pass
                pass
            pass
        pass

    os.makedirs(outdir, exist_ok=1)
    auto_open = kwargs.get('auto_open', False)
    fn_chart = os.path.join(outdir, 'fitted.html')
    fn_stat = os.path.join(outdir, 'stats.tsv')

    pthr = kwargs.get('pvalue_threshold', 0.05)
    logger = kwargs.get('logger', logging.getLogger())
    Lmax = min(len(bincounts) - 1, kwargs.get('Lmax', 10))

    geo_params =fit_geometric_function_parameters(np.arange(1, Lmax+1), bincounts[1:Lmax+1])
    # print(geo_params)
    alpha_est = geo_params.alpha
    p_est = geo_params.p
    logger.info(f'exponential function fitting (y = a p^x): alpha={alpha_est:.3f}, p={p_est:.3f}, Lmax={Lmax}')

    pvalues = [1.0, ]
    i = 1
    while i < bincounts.size:
        if bincounts[i] <= 0:
            p = 1.0
        else:
            p = np.power(p_est, i)#p_value_powerlaw_discrete(i, beta)
        if bincounts[i] > 0:
            print(i, bincounts[i], p)
        pvalues.append(p)
        i += 1
        pass

    pvalues_expand = np.repeat(pvalues, bincounts)
    #qvalues_expand, pi0 = storey_q_value(pvalues_expand)
    qvalues_expand = statsmodels.stats.multitest.multipletests(pvalues_expand)[1]

    i = 1
    ptr = 0
    qvalues = [1.0,]
    X, Y = [], []
    while i < bincounts.size:
        if bincounts[i] > 0:
            qvals = qvalues_expand[ptr:ptr+bincounts[i]]
            q = np.mean(qvals)
            print('{}\t{}\t{}\t{:.3e}\t{:.3e}\t{:.3e}'.format(i, bincounts[i], ptr, pvalues_expand[ptr], qvals[0], qvals[-1]))
            ptr += bincounts[i]
        else:# bincounts[i] <= 0:
            q = 1.0
        qvalues.append(q)
        y = alpha_est * np.power(p_est, i)
        if y >= 1:
            X.append(i)
            Y.append(y)
        i += 1
        pass
    table = []
    i = 1
    while i < len(bincounts):
        if bincounts[i] > 0:
            table.append([i, int(bincounts[i]), float(pvalues[i]), float(qvalues[i])])
        i += 1
    print('size of data', sum(bincounts), len(pvalues), len(qvalues))
    bc_df = pd.DataFrame({'sites':bincounts, 'pvalue':pvalues, 'qvalue':qvalues})
    bc_df.to_csv(fn_stat, sep='\t')
    # print(pvalues)
    # print(qvalues)


    # save cleavage map
    fn_map = os.path.join(outdir, 'cleavage_map.bedGraph')
    fn_sites = os.path.join(outdir, 'cleavage_sites.tsv')
    with open(fn_map, 'w') as fo, open(fn_sites, 'w') as fo_sites:
        fo.write('track type="bedGraph" title="CIRCLE-seq cleavage sites"\n')
        fo_sites.write('chromosome\tposition\tscore\tpvalue\tqvalue\n')
        for r in _load_dump(fn_dumped):
            chrom, pos, cnt0, cnt1 = r
            n = cnt0 + cnt1
            if n > 0:
                p = pvalues[n]
                q = qvalues[n]
                fo_sites.write(f'{chrom}\t{pos}\t{n}\t{p:.3e}\t{q:.3e}\n')
                if q < qthr:
                    fo.write('{}\t{}\t{}\t{}\t{:.3e}\t{:.3e}\n'.format(chrom, pos, pos + 1, n, p, q))
                    logger.info('{}\t{}\t{}\t{}\t{:.3e}\t{:.3e}'.format(chrom, pos, pos + 1, n, p, q))
                    pass
                pass

    traces = []
    xpoints = np.arange(len(bincounts))
    traces.append(go.Scatter(x=xpoints, y=bincounts, mode='markers', name='Total'))
    traces.append(go.Scatter(x=X, y=Y, mode='lines', line=dict(color='crimson', width=2), name=f'Fitted y=Cp^x, C={alpha_est:.3f}, p={p_est:.3f}'))
    fig = go.Figure(traces)
    fig.update_yaxes(type='log', title='Num sites', linewidth=1, linecolor='black', mirror='ticks')
    fig.update_xaxes(linecolor='black', linewidth=1, title='Count', mirror='ticks')
    plotly.offline.plot(fig, filename=fn_chart, auto_open=auto_open)
    #results = {'table':table, 'threshold':significance_occurrence, 'files':{'chat':fn_chart, 'stat':fn_stat, 'map':fn_map}}

    if geo_params:
        return types.SimpleNamespace(
            params=geo_params, 
            table=table, 
            files=types.SimpleNamespace(map=fn_map, stat=fn_stat, fitting=fn_chart, site=fn_sites))


    method = kwargs.get('fit_method', 'loglog')
    # params = fit
    fit_params = mcmc_numba.fit_powerlaw(bincounts, Lmax=Lmax, is_individual=False, method=method)
    print(fit_params)
    auto_open = kwargs.get('auto_open', False)
    os.makedirs(outdir, exist_ok=1)
    fn_chart = os.path.join(outdir, 'fitted.html')
    fn_stat = os.path.join(outdir, 'stats.tsv')
    alpha = fit_params[0]
    beta = -fit_params[1]
    Lmax = fit_params[2]
    logger.info(f'power law fitting : alpha={alpha:.3f}, beta={beta:.3f}, Lmax={Lmax}')

    i = 1
    pvalues = [1.0, ]
    while i < bincounts.size:
        if bincounts[i] <= 0:
            p = 1.0
        elif -1 < beta <0:
            p = p_value_powerlaw_finite(i, beta, n_max=bincounts.size)
        else:
            p = p_value_powerlaw_discrete(i, beta)
        if bincounts[i] > 0:
            print(i, bincounts[i], p)
        pvalues.append(p)
        i += 1
        pass
    pvalues_expand = np.repeat(pvalues, bincounts)
    # print(len(pvalues_expand), sum(bincounts))
    qvalues_expand, pi0 = storey_q_value(pvalues_expand)
    # print(len(qvalues_expand), pi0)
    i = 1
    ptr = 0
    qvalues = [1.0,]
    while i < bincounts.size:
        if bincounts[i] > 0:
            qvals = qvalues_expand[ptr:ptr+bincounts[i]]
            q = np.mean(qvals)
            print('{}\t{}\t{}\t{:.3e}\t{:.3e}\t{:.3e}'.format(i, bincounts[i], ptr, pvalues_expand[ptr], qvals[0], qvals[-1]))
            ptr += bincounts[i]
        else:# bincounts[i] <= 0:
            q = 1.0
        qvalues.append(q)
        i += 1
        pass
#    print(len(pvalues), len(qvalues), len(bincounts))
#    exit()

    X, Y = [], []
    i = 1
    significance_occurrence = -1
    table = [[0, 1.]]
    # pvalues = [1.0,]
    # print(bincounts)
    # pvalues = [1.0,]
    while i < bincounts.size:
        y  = alpha * i ** beta
        if y >= 1.0:
            X.append(i)
            Y.append(y)
        i += 1
        pass
    # print(len(pvalues), len(bincounts), len(bincounts) - Lmax)
    # expanded_p = np.repeat(pvalues[Lmax:], bincounts[Lmax:])
    # print('size of data', sum(bincounts), len(expanded_p))
    # expanded_q = statsmodels.stats.multitest.multipletests(expanded_p)[1]
    # i = 0
    # ptr = 0
    # qvalues = []
    table = []
    while i < len(bincounts):
        table.append([i, bincounts[i], float(pvalues[i]), float(qvalues[i])])
        i += 1

    print('size of data', sum(bincounts), len(pvalues), len(qvalues))
    bc_df = pd.DataFrame({'sites':bincounts, 'pvalue':pvalues, 'qvalue':qvalues})
    print(bc_df)
    bc_df.drop(bc_df[bc_df['sites']<=0].index, inplace=True)
    bc_df.to_csv(fn_stat, sep='\t')

    # save cleavage map
    fn_map = os.path.join(outdir, 'cleavage_map.bedGraph')
    with open(fn_map, 'w') as fo:
        for r in _load_dump(fn_dumped):
            chrom, pos, cnt0, cnt1 = r
            n = cnt0 + cnt1
            if n > 0:
                p = pvalues[n]
                q = qvalues[n]
                if q < qthr:
                    fo.write('{}\t{}\t{}\t{}\t{:.3e}\t{:.3e}\n'.format(chrom, pos, pos + 1, n, p, q))
                    logger.info('{}\t{}\t{}\t{}\t{:.3e}\t{:.3e}\n'.format(chrom, pos, pos + 1, n, p, q))
                    pass
                pass
    traces = []
    xpoints = np.arange(len(bincounts))

    # traces.append(go.Scatter(x=xpoints, y=df.iloc[:,1], mode='markers', name='Foward'))
    # traces.append(go.Scatter(x=xpoints, y=df.iloc[:,2], mode='markers', name='Reverse'))
    traces.append(go.Scatter(x=xpoints, y=bincounts, mode='markers', name='Total'))
    traces.append(go.Scatter(x=X, y=Y, mode='lines', line=dict(color='crimson', width=2), name='Fitted'))
    fig = go.Figure(traces)
    fig.update_yaxes(type='log', title='Num sites', linewidth=1, linecolor='black', mirror='ticks')
    fig.update_xaxes(linecolor='black', linewidth=1, title='Count', mirror='ticks')
    plotly.offline.plot(fig, filename=fn_chart, auto_open=auto_open)
    results = {'table':table, 'threshold':significance_occurrence, 
        'files':types.SimpleNamespace(fitting=fn_chart, stats=fn_stat, map=fn_map, site=fn_sites)}#':{'chat':fn_chart, 'stat':fn_stat, 'map':fn_map}}
    retval = types.SimpleNamespace(results)#table=table, threshold=)
    # print(retval)
    # exit()
    return retval
    # return results

def draw_circleseq_charts(cleavages, outdir='outs', **kwargs):
    logger = kwargs.get('logger', logging.getLogger())
    fn_bincounts = os.path.join(outdir, 'bincount.tsv')
    pthr = kwargs.get('pvalue_threshold', 0.05)

    df = pd.read_csv(fn_bincounts, sep='\t', index_col=None)
    # print(df['occurrence'])
    bincounts = df['occurrence'].values.flatten()
    bincounts = np.concat([[0], bincounts])
    # print(bincounts)
    Lmax = kwargs.get('Lmax', 10)
    params = mcmc_numba.fit_powerlaw(bincounts, Lmax=Lmax, is_individual=False, method='loglog')
    # print(params)

    a0 = 1#sum(bincounts)#1#bincounts[1]
    alpha = params[0]
    beta = -params[1]
    X, Y = [], []
    for i in range(1, Lmax):
        x = i
        y = a0 * alpha * i ** beta  
        # print('{}\t{:.2f}\t{}'.format(i, y, bincounts[i]))
        X.append(x)
        Y.append(y)
        pass
    print(np.max(df, axis=0), df.shape)

    pvalues = [1.0,]
    nums = df['occurrence'].values.flatten()
    table = []
    significant_occurrence = -1
    pthr = 0.05
    for i in range(1, bincounts.size):#df.shape[0]):
        n_obs = i
        if bincounts[i] <= 0:
            p = 1.0
        elif -1 < beta <0:
            p = p_value_powerlaw_finite(n_obs, beta, n_max=bincounts.size) #p_value_powerlaw_finitep_value_powerlaw_discrete(i, beta)
        else:
            p = p_value_powerlaw_discrete(n_obs, beta) #p_value_powerlaw_finitep_value_powerlaw_discrete(i, beta)
        if bincounts[i] > 0:
            print(f'n_obs={n_obs}, beta={beta:.3f}, p={p:.3e}')
        if p < pthr:
            significant_occurrence = i
        table.append([int(bincounts[i]), float(p)])
        pvalues.append(p)
        pass
    # print(df.shape, len(pvalues))
    # pvalues = [p_value_powerlaw_discrete(x, beta) for x in range(1, df.shape[0])]
    # df = pd.concat([df, pd.DataFrame(pvalues[1:], columns=['pvalue', ])], axis=1)
    df = pd.DataFrame(table, columns=['occurrence', 'pvalue'])
    print(df)
    df.to_csv(os.path.join(outdir, 'stat.tsv'), sep='\t')

    traces = []
    xpoints = np.arange(1, df.shape[0])
    # traces.append(go.Scatter(x=xpoints, y=df.iloc[:,1], mode='markers', name='Foward'))
    # traces.append(go.Scatter(x=xpoints, y=df.iloc[:,2], mode='markers', name='Reverse'))
    traces.append(go.Scatter(x=xpoints, y=bincounts, mode='markers', name='Total'))
    traces.append(go.Scatter(x=X, y=Y, mode='lines', line=dict(color='crimson', width=2), name='Fitted'))
    fig = go.Figure(traces)
    fig.update_yaxes(type='log', title='Num sites', linewidth=1, linecolor='black', mirror='ticks')
    fig.update_xaxes(linecolor='black', linewidth=1, title='Count', mirror='ticks')
    plotly.offline.plot(fig, filename=os.path.join(outdir, 'bincount.html'), auto_open=True)
    pass

def main():
    # l0, r0, l1, r1 = 100, 10, 20, 100
    # pval = run_parallel_mcmc(l0, r0, l1, r1, int(1e8))
    # print(pval)
    # exit()

    logger =tkutil.get_logger(os.path.basename(__file__))
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', default='bwa_pe/S1_PE.nsorted.bam')
    parser.add_argument('-o', default='circleseq_out')
    parser.add_argument('--verbose', action='store_true')
    parser.add_argument('-w', type=int, default=10, help='indicator scanning distance')
    parser.add_argument('-x', '--limit', type=int, default=0)
    # parser.add_argument('--odn', default='auto')#default='TTAATTGAGTTGTCATATGTTAATAACGGT')
    # parser.add_argument('--odn-length', default=-1)#26)
    parser.add_argument('--blacklist')
    parser.add_argument('--open', action='store_true')
    parser.add_argument('--test')
    parser.add_argument('--fitting-method', default='ks')

    if 1:
        fn = 'test.1/dump.tsv'
        cleavages = {}
        with open(fn) as fi:
            for line in fi:
                items = line.split('\t')
                chrom = items[0]
                pos = int(items[1])
                if chrom not in cleavages:
                    cleavages[chrom] = {}
                cleavages[chrom][pos] = [int(items[2]), int(items[3])]
    process_circleseq_cleavages(cleavages, logger=logger)
    exit()

    args = parser.parse_args()
    auto_open = args.open
    outdir = args.o
    fn_bl = args.blacklist

    fitting_method = args.fitting_method or 'ks' # 'ks' or 'mcmc'
    os.makedirs(outdir, exist_ok=1)
    logger = tkutil.instanciate_standard_logger(os.path.join(__file__))
    if args.verbose:
        logger.setLevel(10)
    if args.test:
        stats = fit_and_evaluate_circleseq_statistics(None, outdir=args.test, logger=logger, auto_open=auto_open)
#        cleavages = None
#        draw_circleseq_charts(cleavages, outdir=outdir, logger=logger)
        exit()

    info = {
        'condition':{'blacklist':args.blacklist, 'window.size':args.w, 'limit':args.limit, 'fitting_method':fitting_method, 'command':sys.argv},
        'protocol':'circleseq',
        'input':args.i,
        'output':outdir,
        'analysis':{},
    }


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
    print(stats)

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

    exit()

    #dump_circleseq_results(cleavages, outdir=outdir, logger=logger, verbose=args.verbose)
    logger.info('drawing')

    draw_circleseq_charts(cleavages, outdir=outdir, logger=logger)

    #info['results'] = results

    with open(fn_info, 'w') as fo:
        json.dump(info, fo, indent=2)
        pass



    exit()


    fn_graph = os.path.join(outdir, 'output.bedGraph')
    fn_results = os.path.join(outdir, 'dump.tsv')
    fn_indicator = os.path.join(outdir, 'indicator.bedGraph')                
    fn_histogram = os.path.join(outdir, 'histogram.tsv')
    verbose = args.verbose
    if args.verbose:
        logger.setLevel(10)

    """
    chr3:129,527,614-129,530,215
    """
    fn_bam = args.i
    limit = args.x

    if args.verbose: logger.setLevel(10)
    odn = args.odn
    odn_length = args.odn_length

    if odn == 'auto':
        odn_estimation = estimate_oligo(fn_bam, size=odn_length)
        odn_length = odn_estimation['length']
        odn = odn_estimation['sequence']
        logger.info(f'detected oligo={odn_length}bp,{odn}')        
    else:
        odn_length = len(odn)
        odn_estimation = {'length':odn_length, 'sequence':odn, 'information':None}
#    exit()
    if odn.isdigit():
        odn = 'TTAATTGAGTTGTCATATGTTAATAACGGT'[int(odn):]
    elif odn == 'full':
        odn = 'TTAATTGAGTTGTCATATGTTAATAACGGT'
    elif odn == 'short':
        odn = 'TTGAGTTGTCATATGTTAATAACGGT'
    
#               TTGAGTTGTCATATGTTAATAACAAT
    def revcmp(seq):
        r = ''
        for i in range(len(seq)-1, -1, -1):
            r += {'A':'T', 'C':'G', 'G':'C', 'T':'A'}[seq[i]]
        return r
    oligo = odn
    oligo_r = revcmp(oligo)
    proc = subprocess.Popen(['samtools', 'view', fn_bam], stdout=subprocess.PIPE)
    window_size = args.w
    info = {'command':' '.join(sys.argv),
        'dsODN':odn,
        'window.size':window_size,
        'input':fn_bam,
        'odn.estimation':odn_estimation,
    }
    if args.blacklist:
        fn_blacklist = args.blacklist
        logger.info('load blacklist')
        info['blacklist'] = fn_blacklist
        blacklist = genometrack.load_blacklist(args.blacklist)
    else:
        blacklist = None

    prev = None
    reads = []
    cleavages = {}

    n_lines = n_reads = n_pairs = n_lowqual = 0
    n_mapped = n_unmapped = n_unmapped = n_nomates = n_unpair = 0
    n_fragments = 0

    with io.TextIOWrapper(proc.stdout, encoding='ascii') as fi:
        for line in fi:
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
            reads.append([sid, flag, chrom, read_position, cigar, mate_position, insert_size, seq])
            if prev is not None and prev != sid:
                # print(reads)
                n_reads += 1
                n_fragments += 1
                if obj := process_reads(reads, oligo, oligo_r):
                    n_pairs += 1
                    cleavages = pile_fragments(cleavages, obj)
                else:
                    n_unpair += 1
                prev = sid
                reads = []
            # else:
            #     reads.append(items)
            prev = sid
            pass
        pass
    if verbose:
        sys.stderr.write('\033[R\r')
    proc.stdout.close()
    proc.wait()
    if len(reads) > 0:
        n_reads += 1
        if obj := process_reads(reads, oligo, oligo_r):
            n_fragments += 1
            n_pairs += 1
            cleavages = pile_fragments(cleavages, obj)
        else:
            n_unpair += 1

    # Mask blacklist
    if blacklist is not None:
        cleavages = mask_blacklist(cleavages, blacklist, logger=logger)

    # output
    output_indicator(cleavages=cleavages, filename=fn_indicator, histogram=fn_histogram, binsize=window_size, logger=logger)
    dump_cleavage_sites(cleavages, fn_results, lgger=logger)
    output_cleavage_sites(cleavages, filename=fn_graph, logger=logger)
    # output_detection_results(cleavages, filename=fn_indicator, logger=logger)

    info.update({'stat':{'n.reads':n_reads, 'n.pairs':n_pairs, 'n.lines':n_lines, 'n.unmapped':n_unmapped,'n.mapped':n_mapped, 
                         'n.lowqual':n_lowqual, 'n.nomates':n_nomates, 'n_unpair':n_unpair, 'n.fragments':n_fragments}})
    with open(fn_info, 'w') as fo:
        json.dump(info, fo, indent=2)

if __name__ == '__main__':
    main()