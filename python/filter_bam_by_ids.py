#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""filter_bam_by_ids.py  -  BAM を リード名(query_name) 集合で絞り込む。
cluster_ontarget の clusters.tsv から on-target クラスターのリードだけを取り出す用途。"""
import sys, argparse, pysam


def load_ids(path, id_col, filters):
    """filters: [(col, val), ...] すべて一致した行の id_col を集める(AND)。"""
    ids = set()
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        def ix(name, default):
            try: return header.index(name)
            except ValueError: return default
        ci = ix(id_col, 0)
        fidx = [(ix(c, None), str(v)) for c, v in filters if c]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if not parts or ci >= len(parts): continue
            ok = True
            for fi, fv in fidx:
                if fi is None or fi >= len(parts) or str(parts[fi]) != fv:
                    ok = False; break
            if ok:
                ids.add(parts[ci])
    return ids


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("-i", "--input", required=True, help="入力 BAM")
    ap.add_argument("-o", "--output", required=True, help="出力 BAM")
    ap.add_argument("--ids", required=True, help="リード名を含む TSV(ヘッダ必須)")
    ap.add_argument("--id-col", default="read_id", help="リード名の列名(既定 read_id)")
    ap.add_argument("--filter-col", default=None, help="絞り込み列名(例 is_ontarget_cluster)")
    ap.add_argument("--filter-val", default=None, help="絞り込み値(例 1)")
    ap.add_argument("--filter2-col", default=None, help="第2絞り込み列(AND, 例 run)")
    ap.add_argument("--filter2-val", default=None, help="第2絞り込み値(例 1_S1_L001)")
    a = ap.parse_args()
    ids = load_ids(a.ids, a.id_col,
                   [(a.filter_col, a.filter_val), (a.filter2_col, a.filter2_val)])
    if not ids:
        sys.stderr.write("[filter_bam] 対象リードが0件です\n"); sys.exit(3)
    bam = pysam.AlignmentFile(a.input, "rb")
    out = pysam.AlignmentFile(a.output, "wb", template=bam)
    n = 0
    for r in bam:
        if r.query_name in ids:
            out.write(r); n += 1
    out.close(); bam.close()
    sys.stderr.write(f"[filter_bam] {n} alignments ({len(ids)} ids) -> {a.output}\n")


if __name__ == "__main__":
    main()
