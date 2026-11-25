#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
split_concat_pe.py  <in.fastq[.gz]>  <out_prefix>  [--rc-r2]
R1+R2 が連結された1リード(例:302bp=2x151)を中央で分割し、PE の _1/_2 に戻す。
  out_prefix_1.fastq.gz : 前半(R1)
  out_prefix_2.fastq.gz : 後半(R2)  (--rc-r2 指定時は逆相補)
各リードは len//2 で分割（奇数長はスキップ）。read名は同一（bwa mem はペア名一致で対応）。
"""
import sys, gzip

def op(path, mode):
    return gzip.open(path, mode) if path.endswith(".gz") else open(path, mode)

def rc(s):
    return s.translate(str.maketrans("ACGTNacgtn","TGCANtgcan"))[::-1]

def main():
    args=[a for a in sys.argv[1:] if not a.startswith("--")]
    rc_r2 = "--rc-r2" in sys.argv
    if len(args) < 2:
        print("usage: split_concat_pe.py <in.fastq[.gz]> <out_prefix> [--rc-r2]"); sys.exit(1)
    inp, pref = args[0], args[1]
    fin = op(inp, "rt")
    o1 = op(pref+"_1.fastq.gz","wt"); o2 = op(pref+"_2.fastq.gz","wt")
    n=skip=0
    while True:
        h=fin.readline()
        if not h: break
        seq=fin.readline().rstrip("\n"); p=fin.readline(); q=fin.readline().rstrip("\n")
        L=len(seq)
        if L < 2 or L % 2 != 0:
            skip+=1; continue
        half=L//2
        name=h.rstrip("\n").split()[0]
        if name.endswith("/1") or name.endswith("/2"): name=name[:-2]
        s1,q1=seq[:half],q[:half]
        s2,q2=seq[half:],q[half:]
        if rc_r2:
            s2=rc(s2); q2=q2[::-1]
        o1.write(f"{name}\n{s1}\n+\n{q1}\n")
        o2.write(f"{name}\n{s2}\n+\n{q2}\n")
        n+=1
    fin.close(); o1.close(); o2.close()
    print(f"分割完了: {n} ペア出力 (スキップ {skip})  -> {pref}_1.fastq.gz / _2.fastq.gz")

if __name__=="__main__":
    main()
