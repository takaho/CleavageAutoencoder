import os, sys, re
import subprocess, io, argparse, logging, typing, json

sys.path.append(os.path.expanduser('~/share/tkscripts'))

import tkutil
import genometrack
import pysam

import numpy as np

def estimate_oligo_length(filename, **kwargs)->dict:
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
    return res#estimated_length

    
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

def _chrom2code(chrom):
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

def output_cleavage_sites(cleavages:typing.Dict[str,typing.List[typing.Any]], filename:str, **kwargs):
    with open(filename, 'w') as fo:
        for chrom in sorted(cleavages.keys(), key=lambda x_:_chrom2code(x_)):
            for pos in sorted(cleavages[chrom].keys()):
                toleft, toright = cleavages[chrom][pos]
                fo.write('{}\t{}\t{}\t{}\tleft={},right={}\n'.format(chrom, pos, pos + 1, toleft - toright, toleft, toright))#cleavages[chrom][pos]))
    pass
def dump_cleavage_sites(cleavages:typing.Dict[str,typing.List[typing.Any]], filename:str, **kwargs):
    sort_order = kwargs.get('sortby', 'position')
    #sort_by_position = 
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
    pass

#


def check_oligo(seq, oligo):
    # if seq.find(oligo) >= 0:
    #     print(seq, oligo)
    if seq.find(oligo) >= 0:
        return 1
    return 0


def mark_oligo_states(reads:list, oligo:str, oligo_r:str=None):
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

def _get_match_length(cigar):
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
    chrom, cleavage_site, orientation, pos1, pos2, insert_i, insert_j, oligo_flags = pair_info
    #     print('piling', pair_info)
    if chrom not in cleavages:
        cleavages[chrom] = {}
    # if cleavage_site == 129528760:
    #     print(cleavages[chrom].get(cleavage_site, -1))
    if cleavage_site not in cleavages[chrom]:
        cleavages[chrom][cleavage_site] = [0,0]
    cleavages[chrom][cleavage_site][orientation] += 1#= cleavages[chrom].get(cleavage_site, 0) + 1
    return cleavages

def output_indicator(cleavages, filename, **kwargs):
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
                # for j in range(i - 1, max(0, i - span), -1):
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
                              
import numpy as np                             
def mask_blacklist(cleavages:typing.Dict[str,typing.Dict[int, typing.List]], blacklist:genometrack.GenomeFile, **kwargs):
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
    for chrom in blacklist.chromosomes:
        if chrom not in cleavages:
            continue
        if chrom not in blacklist:
            continue
        positions = sorted(cleavages[chrom].keys())
        # print(blacklist[chrom])
        for r in blacklist[chrom]:
            start = r[0]
            end = r[1]
            # print(r)
            br = _find_range(positions, start, end)
            changed = False
            if br is not None:
                # print(br)
                for i in range(br[0], br[1]):
                    n_reads_removed += sum(cleavages[chrom].pop(positions[i]))
                    n_sites_removed += 1
                    changed = True
            if changed:
                positions = sorted(cleavages[chrom].keys())
    logger.info('{} reads on {} sites were removed by blacklist processing'.format(n_reads_removed, n_sites_removed))
    return cleavages

def main():
    logger =tkutil.get_logger(os.path.basename(__file__))
    parser = argparse.ArgumentParser()
    parser.add_argument('-i', default='bwa_pe/S1_PE.nsorted.bam')
    parser.add_argument('-o', default='out_proper')
    parser.add_argument('--verbose', action='store_true')
    parser.add_argument('-w', type=int, default=10, help='indicator scanning distance')
    parser.add_argument('-x', type=int, default=0)
    parser.add_argument('--odn', default='auto')#default='TTAATTGAGTTGTCATATGTTAATAACGGT')
    parser.add_argument('--odn-length', default=-1)#26)
    parser.add_argument('--blacklist')

    args = parser.parse_args()
    outdir = args.o
    os.makedirs(outdir, exist_ok=1)
    fn_info = os.path.join(outdir, 'run.info')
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