#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""parapeak_to_bed.py
parapeak の <name>_peaks.tsv を「有意ゲノム位置の BED(統計付き)」に整形する。
任意で on-target 領域(chr:start-end, カンマ区切り)を与えると site 列に on/off-target を付す。
出力列: #chrom start end name score strand fold_enrichment q_min neg_log10_q pileup summit site
  score = min(1000, round(neg_log10_q*10))  (IGV等での視認用)
  q_min = min(q_nb, q_z)
行は q_min 昇順(有意順)にソート。
"""
import sys, argparse, re, math


def parse_regions(s):
    out = []
    for part in re.split(r"[,;|]+", str(s or "")):
        m = re.match(r"^([\w.]+):(\d+)-(\d+)$", part.strip())
        if m:
            out.append((m.group(1), int(m.group(2)), int(m.group(3))))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--peaks-tsv", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--on-target", default=None, help="chr:start-end[,...] (任意)")
    ap.add_argument("--window", type=int, default=1000, help="on-target 領域判定の許容窓(bp)")
    ap.add_argument("--cluster-points", default=None,
                    help="on-targetクラスターの切断座標(chrom<TAB>pos)。有→in_cluster注釈")
    ap.add_argument("--cluster-window", type=int, default=1000, help="クラスター座標との許容窓(bp)")
    ap.add_argument("--require-cluster", action="store_true",
                    help="クラスター座標に重なるピークのみ出力(特徴空間でon-target同位置に限定)")
    a = ap.parse_args()
    regs = parse_regions(a.on_target)
    import bisect
    cpos = {}
    if a.cluster_points:
        with open(a.cluster_points) as fh:
            for line in fh:
                pp = line.split()
                if len(pp) >= 2:
                    try: cpos.setdefault(pp[0], []).append(int(float(pp[1])))
                    except Exception: pass
        for k in cpos: cpos[k].sort()
    def near_cluster(chrom, pos, win):
        arr = cpos.get(chrom)
        if not arr: return False
        i = bisect.bisect_left(arr, pos)
        for j in (i-1, i):
            if 0 <= j < len(arr) and abs(arr[j]-pos) <= win: return True
        return False

    rows = []
    with open(a.peaks_tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        def g(p, c, d=""):
            i = idx.get(c)
            return p[i] if (i is not None and i < len(p)) else d
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 4: continue
            chrom = g(p, "chrom"); start = int(float(g(p, "start", 0)))
            end = int(float(g(p, "end", 0))); name = g(p, "name", ".")
            fe = float(g(p, "fold_enrichment", "0") or 0)
            qnb = float(g(p, "q_nb", "nan") or "nan"); qz = float(g(p, "q_z", "nan") or "nan")
            qmin = min([q for q in (qnb, qz) if q == q] or [float("nan")])
            summit = g(p, "summit", str((start + end) // 2))
            pileup = g(p, "pileup", "0")
            nlq = (-math.log10(qmin) if (qmin == qmin and qmin > 0) else 0.0)
            score = min(1000, int(round(nlq * 10)))
            site = "off-target"
            try:
                sm = int(float(summit))
            except Exception:
                sm = (start + end) // 2
            for rc, rs, re_ in regs:
                if chrom == rc and rs - a.window <= sm <= re_ + a.window:
                    site = "on-target"; break
            in_cl = "yes" if (a.cluster_points and near_cluster(chrom, sm, a.cluster_window)) else \
                    ("no" if a.cluster_points else "")
            if a.require_cluster and in_cl != "yes":
                continue
            rows.append((chrom, start, end, name, score, ".", f"{fe:.4f}",
                         f"{qmin:.4e}", f"{nlq:.4f}", pileup, summit, site, in_cl, qmin))
    rows.sort(key=lambda r: (r[-1] if r[-1] == r[-1] else 9e9))
    cols = ["#chrom", "start", "end", "name", "score", "strand",
            "fold_enrichment", "q_min", "neg_log10_q", "pileup", "summit", "site", "in_ontarget_cluster"]
    with open(a.out, "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join(str(x) for x in r[:-1]) + "\n")
    n_on = sum(1 for r in rows if r[11] == "on-target")
    sys.stderr.write(f"[parapeak_to_bed] {len(rows)} 有意ピーク "
                     f"(on-target {n_on}, off-target {len(rows)-n_on}) -> {a.out}\n")


if __name__ == "__main__":
    main()
