import argparse
import os
import re
import sys
import types
import typing

sys.path.append("/Volumes/Analysis/tkscripts")

import genometrack

parser = argparse.ArgumentParser()
parser.add_argument("-i")
parser.add_argument("--bed", nargs="+")
parser.add_argument("-o")
parser.add_argument("--verbose", action="store_true")
parser.add_argument("--margin", type=int, default=250)
args = parser.parse_args()

margin: int = args.margin
peak_data = genometrack.load_genome_track(args.i)
peaks: dict[str, list[typing.Any]] = {}
fn_out = args.o
n_input_peaks = 0
with open(args.i) as fi:
    for line in fi:
        if line.startswith("#"):
            continue
        items = line.strip().split("\t")
        if len(items) >= 3 and items[1].isdigit() and items[2].isdigit():
            chrom = items[0]
            start = int(items[1])
            end = int(items[2])
            elems = [] if len(items) < 4 else items[3:]
            if chrom not in peaks:
                peaks[chrom] = []
            peaks[chrom].append((start, end, elems))
            n_input_peaks += 1
            pass

# accepted = {}
# for chrom in peak_data.chromosomes:
# accepted[chrom] = peak_data[chrom]
# peaks = accepted
# n_accepted_peaks = 0

for fn in args.bed:
    n_accepted_peaks = 0
    data = genometrack.load_genome_track(fn)
    accepted: dict[str, list[typing.Any]] = {}
    for chrom in peaks.keys():
        if chrom not in data:
            continue
        print(chrom)
        accepted[chrom] = []
        for r in peaks[chrom]:
            if data[chrom].contains(r[0] - margin, r[1] + margin):
                accepted[chrom].append(r)
                n_accepted_peaks += 1
                print(r)
        print(f"{chrom}\t{len(accepted[chrom])} / {len(peaks[chrom])}")
    peaks = accepted
print(n_accepted_peaks, n_input_peaks)
with open(fn_out, "w") as fo:
    for chrom in peaks.keys():  # chromosomes:
        for r in peaks[chrom]:
            start = r[0]
            end = r[1]
            elems = r[2]
            print(elems)
            fo.write(f"{chrom}\t{start}\t{end}")
            for el in elems:
                fo.write("\t{}".format(el))
            fo.write("\n")
