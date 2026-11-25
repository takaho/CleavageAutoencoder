#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
pca_compare.py
共通モデル(全fastqで学習)埋め込み と 個別サンプルAE埋め込み の PCA 図を並べて出力する。
各サンプルにつき: <tag>.common.png / <tag>.indiv.png / <tag>.compare.png(2枚並べ)。
cluster_ontarget.py の埋め込み・クラスタ・on-target判定を再利用。
"""
import os, sys, argparse
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cluster_ontarget import (  # noqa
    embed_common, cluster as do_cluster, pca2d,
    label_on_target, pick_ontarget_cluster, load_targets)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def panel(ax, P, labels, on, oc, title):
    noise = labels == -1
    ax.scatter(P[noise, 0], P[noise, 1], s=3, c="#d9d9d9", linewidths=0, label="background")
    for c in [x for x in np.unique(labels) if x != -1]:
        m = labels == c
        isoc = (c == oc)
        ax.scatter(P[m, 0], P[m, 1], s=6,
                   c=("#d62728" if isoc else None), linewidths=0, alpha=0.8,
                   label=(f"on-target#{c}" if isoc else None))
    if on.any():
        ax.scatter(P[on, 0], P[on, 1], s=20, facecolors="none",
                   edgecolors="k", linewidths=0.5, label="on-target read")
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("PC1"); ax.set_ylabel("PC2")
    ax.legend(fontsize=6, loc="best", markerscale=1.3)


def embed(model_dir, X, meta, mcs, ms, on):
    z = embed_common(X, meta, os.path.join(model_dir, "model.h5"))
    labels, _ = do_cluster(z, mcs, ms)
    oc, _ = pick_ontarget_cluster(labels, on)
    return pca2d(z), labels, oc


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--features", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--common-model", required=True, help="全fastqで学習した共通モデルのdir")
    ap.add_argument("--indiv-model", required=True, help="このサンプル単体で学習したAEのdir")
    ap.add_argument("--out", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--targets", default="data/targets.tsv")
    ap.add_argument("--run", default=None)
    ap.add_argument("--grna", default=None)
    ap.add_argument("--on-target", dest="on_target", default=None)
    ap.add_argument("--mm-threshold", type=float, default=1.0)
    ap.add_argument("--window", type=int, default=1000)
    ap.add_argument("--ot-source", default="auto")
    ap.add_argument("--min-cluster-size", type=int, default=25)
    ap.add_argument("--min-samples", type=int, default=10)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    X = np.load(a.features)
    meta = pd.read_csv(a.meta, sep="\t")
    targets = load_targets(a.targets)
    on, _ = label_on_target(meta, targets, a.run, a.grna, a.on_target,
                            a.mm_threshold, a.window, ot_source=a.ot_source)

    Pc, lc, occ = embed(a.common_model, X, meta, a.min_cluster_size, a.min_samples, on)
    Pi, li, oci = embed(a.indiv_model, X, meta, a.min_cluster_size, a.min_samples, on)

    # 個別PNG
    for P, lab, oc, lbl, ttl in ((Pc, lc, occ, "common", "共通モデル(全fastq)"),
                                 (Pi, li, oci, "indiv", "個別サンプルAE")):
        fig, ax = plt.subplots(figsize=(6, 5))
        panel(ax, P, lab, on, oc, f"{a.tag} [{lbl}] {ttl}  on#{oc}")
        fig.tight_layout(); fig.savefig(os.path.join(a.out, f"{a.tag}.{lbl}.png"), dpi=130)
        plt.close(fig)

    # 並べた比較
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    panel(axes[0], Pc, lc, on, occ, f"{a.tag}  共通モデル(全fastq)  on#{occ}")
    panel(axes[1], Pi, li, on, oci, f"{a.tag}  個別サンプルAE  on#{oci}")
    fig.suptitle(f"{a.tag}: reads={len(X):,}  on-target={int(on.sum()):,}", fontsize=11)
    fig.tight_layout(); fig.savefig(os.path.join(a.out, f"{a.tag}.compare.png"), dpi=130)
    plt.close(fig)

    print(f"[ok] {a.tag}: common on#{occ} (clusters={len(set(lc))-1}), "
          f"indiv on#{oci} (clusters={len(set(li))-1}) -> {a.out}/{a.tag}.compare.png")


if __name__ == "__main__":
    main()
