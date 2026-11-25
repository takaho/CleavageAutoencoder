#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
summarize_clusters.py <clusters_out_dir>
cluster_ontarget.py が出した *.summary.json を集約し、common vs perexp を比較する TSV を出力。
低リード試料で共通モデルがクラスター同定を安定化するかを一覧化する。
"""
import sys, os, glob, json

def main():
    d = sys.argv[1]
    rows = []
    for p in sorted(glob.glob(os.path.join(d, "*.summary.json"))):
        s = json.load(open(p))
        st = s.get("stability") or {}
        def g(fr, k): return (st.get(fr, {}) or {}).get(k, "")
        rows.append({
            "tag": s.get("tag"), "mode": s.get("mode"),
            "n_reads": s.get("n_reads"), "n_on_target": s.get("n_on_target_reads"),
            "ot_cluster": s.get("ontarget_cluster_id"),
            "fallback": s.get("ontarget_fallback_largest"),
            "purity": s.get("purity"), "recall": s.get("recall"),
            "n_clusters": s.get("n_clusters"), "n_noise": s.get("n_noise"),
            "silhouette": s.get("silhouette"), "method": s.get("cluster_method"),
            "recall@1.0": g("1", "recall_mean"), "recall@0.25": g("0.25", "recall_mean"),
            "recall@0.1": g("0.1", "recall_mean"), "recall@0.1_std": g("0.1", "recall_std"),
        })
    cols = ["tag", "mode", "n_reads", "n_on_target", "ot_cluster", "fallback",
            "purity", "recall", "n_clusters", "n_noise", "silhouette",
            "recall@1.0", "recall@0.25", "recall@0.1", "recall@0.1_std", "method"]
    print("\t".join(cols))
    # tag -> mode 並びにして common と perexp が隣接するよう整列
    for r in sorted(rows, key=lambda x: (str(x["tag"]), x["mode"] != "common")):
        print("\t".join("" if r.get(c) is None else str(r.get(c, "")) for c in cols))

if __name__ == "__main__":
    main()
