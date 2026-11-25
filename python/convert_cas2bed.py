import os, sys, re
import argparse

parser = argparse.ArgumentParser(description='Convert Cas-OFFinder output to BED format')

parser.add_argument('-i')
parser.add_argument('-o')
args = parser.parse_args()

fn_in = args.i
if args.o is None:
    fn_out = os.path.join(os.path.dirname(fn_in), re.sub('(.+).\\w+$', '\1.bed', os.path.basename(fn_in)))
    if os.path.abspath(fn_in) == os.path.abspath(fn_out):
        raise Exception('output filename is the same as input')
else:
    fn_out = args.o
with open(fn_in) as fi, open(fn_out, 'w') as fo:
    namecount = {}
    for line in fi:
        if line.startswith('#'): 
            continue
        items = line.strip().split('\t')
        if len(items) < 9: continue
        chrom = items[4]
        pos = int(items[5])
        name = items[0]
        namecount[name] = namecount.get(name, 0) + 1
        mmcount = 0
        for i, c in enumerate(items[3]):
            if not c in 'ACGT':
                mmcount += 1
        mm = int(items[7])
        score = 1.0 / (mm + 1)
        # print(mmcount, mm, score)
        if mmcount <= 3:
            fo.write(f'{chrom}\t{pos}\t{pos+1}\t{name}_{namecount[name]}\t{score:.2f}\n')
    pass

