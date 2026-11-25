#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
diagnose_pairs.py  <bam>
PE BAM のリードペアの幾何を直接集計し、find_best_pair が全却下する理由を特定する。
genome/gRNA不要。coordinate-sorted でも可（名前でグルーピング）。

出力: ペア数、同一染色体/逆ストランドの割合、MAPQ分布、gap(fwd.start - rev.end)分布、
     そして gap_max=250/1000/5000/無制限 で「有効ペア」になる件数。
"""
import sys, collections, re
import pysam

EXCL = re.compile(r"(chrY|chrM|chrEBV|_|random|alt|Un)", re.I)

def main():
    if len(sys.argv) < 2:
        print("usage: diagnose_pairs.py <bam> [min_mapq=20]"); sys.exit(1)
    bam = sys.argv[1]; min_mapq = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    f = pysam.AlignmentFile(bam, "rb", check_sq=False)
    by = collections.defaultdict(list)
    n = 0
    for r in f:
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.query_sequence is None:
            continue
        by[r.query_name].append(r)
        n += 1
    groups = len(by)
    pairs = diffc = samestr = lowmapq = excl = 0
    gaps = []
    opp_same_chrom = 0
    for name, reads in by.items():
        if len(reads) < 2:
            continue
        a, b = reads[0], reads[1]   # 代表2本
        if a.reference_name != b.reference_name:
            diffc += 1; continue
        if EXCL.search(a.reference_name or ""):
            excl += 1; continue
        if a.is_reverse == b.is_reverse:
            samestr += 1; continue
        opp_same_chrom += 1
        if a.mapping_quality < min_mapq or b.mapping_quality < min_mapq:
            lowmapq += 1
        fwd = b if a.is_reverse else a
        rev = a if a.is_reverse else b
        gap = fwd.reference_start - rev.reference_end
        gaps.append(gap)
        pairs += 1
    print(f"reads={n:,} groups={groups:,}")
    print(f"  異染色体ペア diff_chrom = {diffc:,}")
    print(f"  除外染色体  excl_chrom = {excl:,}")
    print(f"  同一ストランド same_strand = {samestr:,}")
    print(f"  同染色体・逆ストランド(候補) = {opp_same_chrom:,}")
    print(f"    うち MAPQ<{min_mapq} = {lowmapq:,}")
    if gaps:
        import statistics as st
        ag = [abs(g) for g in gaps]
        print(f"  gap(符号付き): min={min(gaps)} max={max(gaps)} median={int(st.median(gaps))}")
        print(f"  |gap|: median={int(st.median(ag))} p90={sorted(ag)[int(len(ag)*0.9)-1]} max={max(ag)}")
        for lim in (250, 1000, 5000, 100000):
            ok = sum(1 for g in gaps if -lim <= g <= lim)
            print(f"  |gap|<= {lim:>6}: 有効ペア {ok:,} ({100*ok/len(gaps):.1f}%)")
    else:
        print("  逆ストランドの候補ペアが0（＝向きの問題。SEのまま/整列向き不一致の可能性）")

if __name__ == "__main__":
    main()
