#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""find_ontarget.py - ゲノムFASTAから gRNA スペーサー(+PAM)の完全一致部位を探す。
on-target 座標 (targets.tsv の on_target 列) を実測で決めるためのヘルパー。

  python3 find_ontarget.py -g genome.fa --grna TTCACTTCAGAGATCTCCTC [--pam NGG] [--max-mm 0]

出力(TSV): chrom  start  end  strand  protospacer  pam  cut_site  region
  region は targets.tsv の on_target 列にそのまま貼れる 'chr:start-end' 形式。
"""
import argparse, sys, re

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def rc(s): return s.translate(COMP)[::-1]

IUPAC = {"A":"A","C":"C","G":"G","T":"T","R":"[AG]","Y":"[CT]","S":"[GC]","W":"[AT]",
         "K":"[GT]","M":"[AC]","B":"[CGT]","D":"[AGT]","H":"[ACT]","V":"[ACG]","N":"."}
def pam_re(p): return re.compile("".join(IUPAC[c] for c in p.upper()))

def mism(a, b):
    n = 0
    for x, y in zip(a, b):
        if x != y:
            n += 1
    return n

def scan(chrom, seq, grna, pam, maxmm, three_prime=True):
    L, P = len(grna), len(pam)
    rx = pam_re(pam)
    up = seq.upper()
    hits = []
    for strand, probe in (("+", grna), ("-", rc(grna))):
        if maxmm == 0:                      # 高速パス: 完全一致
            i = up.find(probe)
            while i != -1:
                hits.append((i, strand, probe)); i = up.find(probe, i + 1)
        else:                               # 低速パス: 総当たり
            for i in range(len(up) - L + 1):
                w = up[i:i+L]
                if "N" not in w and mism(w, probe) <= maxmm:
                    hits.append((i, strand, w))
    out = []
    for i, strand, proto in hits:
        if three_prime:
            ps, pe = (i + L, i + L + P) if strand == "+" else (i - P, i)
        else:
            ps, pe = (i - P, i) if strand == "+" else (i + L, i + L + P)
        if ps < 0 or pe > len(up): continue
        pseq = up[ps:pe] if strand == "+" else rc(up[ps:pe])
        if not rx.fullmatch(pseq): continue
        cut = (i + L - 3) if strand == "+" else (i + 3)   # SpCas9 blunt: PAMから3bp
        out.append((chrom, i, i + L, strand, up[i:i+L], pseq, cut,
                    f"{chrom}:{i+1}-{i+L}", mism(up[i:i+L], grna if strand=='+' else rc(grna))))
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-g", "--genome", required=True)
    ap.add_argument("--grna", required=True)
    ap.add_argument("--pam", default="NGG")
    ap.add_argument("--max-mm", type=int, default=0)
    ap.add_argument("--pam-side", choices=["3prime","5prime"], default="3prime")
    ap.add_argument("--primary-only", action="store_true", help="chr1..chrY のみ走査")
    a = ap.parse_args()
    grna = a.grna.strip().upper()
    prim = re.compile(r"^chr([0-9]{1,2}|[XYM])$")
    print("chrom\tstart\tend\tstrand\tprotospacer\tpam\tcut_site\tregion\tmismatch")
    name, buf, n = None, [], 0
    def flush():
        nonlocal n
        if name is None: return
        if a.primary_only and not prim.match(name): return
        for r in scan(name, "".join(buf), grna, a.pam, a.max_mm, a.pam_side == "3prime"):
            print("\t".join(map(str, r))); n += 1
    with open(a.genome) as f:
        for line in f:
            if line.startswith(">"):
                flush(); name = line[1:].split()[0]; buf = []
            else:
                buf.append(line.strip())
    flush()
    print(f"# {n} site(s) with PAM {a.pam}, mismatch<={a.max_mm}", file=sys.stderr)

if __name__ == "__main__":
    main()
