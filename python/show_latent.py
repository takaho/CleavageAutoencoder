#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
show_latent.py  -  潜在空間の位置をローカルで表示（散布図）＋ TSV 出力。
コピーした out/ に対して実行する想定。

モードA（手軽・torch不要）: 既存 clusters.tsv(pc1/pc2/cluster/on_target 入り)から
  散布図と整形TSVを出す。
    python show_latent.py --clusters out/clusters/binds122/SERIES.common.clusters.tsv \
        --out-prefix latent_series [--run 1_S1_L001] [--show]

モードB（torch必要）: model.h5 + features.npy + meta.tsv から潜在16Dを再計算し、
  16D latent と PCA2D を TSV + 散布図に。共通/個別どちらのモデルdirでも可。
    python show_latent.py --model out/models/binds122 \
        --features out/work/binds122/combined_features.npy \
        --meta out/work/binds122/combined_meta.tsv \
        --out-prefix latent_series [--grna hRHO.txt] [--targets out/.../targets.tsv] [--show]

出力:
  <out-prefix>.tsv  … read_id/run/chrom/midpoint/on_target/cluster/pc1/pc2(+latent_0.. モードB)
  <out-prefix>.png  … PC1-PC2 散布図（cluster色分け、on-target強調）
"""
import os, sys, argparse
import numpy as np
import pandas as pd


def _log(msg):
    sys.stderr.write(msg + "\n"); sys.stderr.flush()


def _pick_device(pref):
    import torch
    if pref and pref != "auto":
        return torch.device(pref)
    if torch.cuda.is_available(): return torch.device("cuda")
    if hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
        return torch.device("mps")
    return torch.device("cpu")


def embed_fast(X, meta, model_path, device_pref, batch):
    """モデルを読み込み、デバイス(MPS等)でバッチ推論して潜在を返す(再学習しない)。"""
    import time, torch
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from train_ae import load_model_h5, stored_to_ae_input
    dev = _pick_device(device_pref)
    model = load_model_h5(model_path); model.eval(); model.to(dev)
    Xin = stored_to_ae_input(X, meta).astype(np.float32)
    T = torch.from_numpy(Xin)
    n = len(T); outs = []
    sys.stderr.write(f"[embed] device={dev}  N={n:,}  batch={batch}\n")
    t0 = time.time()
    with torch.no_grad():
        for i in range(0, n, batch):
            z = model.encode(T[i:i+batch].to(dev))
            outs.append(z.detach().to("cpu").numpy())
    sys.stderr.write(f"[embed] 完了 {time.time()-t0:.1f}s\n")
    return np.concatenate(outs, axis=0)


def _plot(df, title, png, show, color_by="cluster"):
    try:
        import matplotlib
        if not show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:
        sys.stderr.write(f"matplotlib 不可、PNG省略: {e}\n"); return
    fig, ax = plt.subplots(figsize=(7, 6))
    lab = df["cluster"].values if "cluster" in df.columns else np.zeros(len(df), int)
    on = (df["on_target"].astype(int).values == 1) if "on_target" in df.columns \
        else np.zeros(len(df), bool)
    oc = None
    if "is_ontarget_cluster" in df.columns:
        oc_rows = df[df["is_ontarget_cluster"].astype(int) == 1]
        if len(oc_rows) and "cluster" in df.columns:
            oc = oc_rows["cluster"].iloc[0]
    x = df["pc1"].values; y = df["pc2"].values
    if color_by == "run" and "run" in df.columns:
        runs = df["run"].astype(str).values
        for rv in sorted(set(runs)):
            m = runs == rv
            ax.scatter(x[m], y[m], s=5, linewidths=0, alpha=0.6, label=str(rv))
    elif color_by == "on_target":
        off = ~on
        ax.scatter(x[off], y[off], s=3, c="#9ecae1", linewidths=0, label="other")
    else:  # cluster（既定）
        noise = lab == -1
        ax.scatter(x[noise], y[noise], s=3, c="#d9d9d9", linewidths=0, label="background")
        for c in [u for u in np.unique(lab) if u != -1]:
            m = lab == c
            isoc = (oc is not None and c == oc)
            ax.scatter(x[m], y[m], s=6, c=("#d62728" if isoc else None),
                       linewidths=0, alpha=0.8,
                       label=(f"on-target#{c}" if isoc else None))
    # ターゲット(on-target)リードは常に最前面・大きな赤★で表示（クラスタ有無に関わらず）
    n_on = int(on.sum())
    if n_on:
        ax.scatter(x[on], y[on], s=90, marker="*", c="#e6194B",
                   edgecolors="black", linewidths=0.5, zorder=5,
                   label=f"on-target ({n_on})")
    sys.stderr.write(f"[plot] on-target リード: {n_on} 点\n")
    if n_on == 0:
        sys.stderr.write("  ※ on-target が0点です。--grna/--targets/--ot-source/--mm-threshold を確認してください。\n")
    ax.set_title(f"{title}  on-target={n_on}", fontsize=10); ax.set_xlabel("PC1"); ax.set_ylabel("PC2")
    ax.legend(fontsize=7, loc="best", markerscale=1.4)
    fig.tight_layout(); fig.savefig(png, dpi=130)
    sys.stderr.write(f"[plot] {png}\n")
    if show:
        plt.show()
    import matplotlib.pyplot as plt2  # noqa
    plt.close(fig)


def mode_a(args):
    import time
    # まずヘッダだけ読んで必要列を決め、usecols で高速読込
    hdr = pd.read_csv(args.clusters, sep="\t", nrows=0)
    want = ["read_id", "run", "chrom", "midpoint", "grna_mismatch",
            "on_target", "cluster", "is_ontarget_cluster", "pc1", "pc2"]
    keep = [c for c in want if c in hdr.columns]
    for c in ("pc1", "pc2"):
        if c not in keep:
            _log(f"{args.clusters} に {c} 列がありません(モードBを使用)"); sys.exit(2)
    _log(f"[read] clusters.tsv 読み込み中(必要{len(keep)}列)... {args.clusters}")
    t0 = time.time()
    df = pd.read_csv(args.clusters, sep="\t", usecols=keep)
    _log(f"[read] 完了 {len(df):,} 行 ({time.time()-t0:.1f}s)")
    if args.run and "run" in df.columns:
        df = df[df["run"].astype(str) == args.run]
        _log(f"[filter] run={args.run} → {len(df):,} 行")
    out = df
    if not args.no_tsv:
        n_tsv = len(out)
        if args.max_points and args.tsv_subsample and n_tsv > args.max_points:
            out_w = out.sample(n=args.max_points, random_state=0)
        else:
            out_w = out
        _log(f"[tsv] 書き出し中 {len(out_w):,} 行...")
        out_w.to_csv(args.out_prefix + ".tsv", sep="\t", index=False)
        _log(f"[tsv] {args.out_prefix}.tsv")
    plotdf = out
    if args.max_points and len(out) > args.max_points:
        plotdf = out.sample(n=args.max_points, random_state=0)
        _log(f"[subsample] 描画用に {len(out):,} -> {len(plotdf):,} 点")
    _log(f"[plot] 描画中 (color-by={args.color_by})...")
    _plot(plotdf, os.path.basename(args.out_prefix), args.out_prefix + ".png", args.show, args.color_by)
    _log("[done] 完了")


def mode_b(args):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from cluster_ontarget import (embed_common, cluster as do_cluster, pca2d,
                                   label_on_target, pick_ontarget_cluster, load_targets)
    mh5 = os.path.join(args.model, "model.h5")
    if not os.path.exists(mh5):
        if args.train_if_missing:
            import subprocess
            os.makedirs(args.model, exist_ok=True)
            cmd = [sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "train_ae.py"),
                   "--features", args.features, "--meta", args.meta, "--output", args.model]
            if args.epochs: cmd += ["--epochs", str(args.epochs)]
            sys.stderr.write(f"[train] 個別AEが無いので学習します: {' '.join(cmd)}\n")
            if subprocess.call(cmd) != 0:
                sys.stderr.write("個別AEの学習に失敗しました\n"); sys.exit(1)
        else:
            sys.stderr.write(
                f"モデルがありません: {mh5}\n"
                "  個別AEは batch_pca_compare.sh 実行後に作られます。\n"
                "  その場で学習するなら --train-if-missing を付けてください。\n"
                "  共通モデルを見るなら --model out/models/<model> を指定してください。\n")
            sys.exit(2)
    _log(f"[load] features(mmap) {args.features}")
    X = np.load(args.features, mmap_mode="r")   # 全読み込みせずmmap
    meta = pd.read_csv(args.meta, sep="\t")
    N0 = len(X)
    if args.max_points and N0 > args.max_points:
        rng = np.random.default_rng(0)
        idx = np.sort(rng.choice(N0, args.max_points, replace=False))
        X = np.asarray(X[idx])   # 必要行だけ実体化
        meta = meta.iloc[idx].reset_index(drop=True)
        _log(f"[subsample] {N0:,} -> {len(X):,} 点 (--max-points; 全件は --max-points 0)")
    else:
        X = np.asarray(X)
        _log(f"[load] 完了 {len(X):,} 行")
    targets = load_targets(args.targets) if args.targets else pd.DataFrame()
    on, _ = label_on_target(meta, targets, args.run, args.grna, args.on_target,
                            args.mm_threshold, args.window, ot_source=args.ot_source)
    Z = embed_fast(X, meta, os.path.join(args.model, "model.h5"), args.device, args.batch)
    if args.no_cluster:
        sys.stderr.write("[cluster] 省略 (--no-cluster)\n")
        labels = np.zeros(len(Z), dtype=int); oc = None
    else:
        sys.stderr.write(f"[cluster] クラスタリング中 (重い場合は --no-cluster か --max-points 小さめ)...\n")
        labels, _ = do_cluster(Z, args.min_cluster_size, args.min_samples)
        oc, _ = pick_ontarget_cluster(labels, on)
    sys.stderr.write("[pca] PCA 2D 計算中...\n")
    if args.pca_ref and args.pca_ref_meta:
        from sklearn.decomposition import PCA
        _log(f"[pca] 参照(mmap) {args.pca_ref}")
        Xr = np.load(args.pca_ref, mmap_mode="r")   # 5GB級を全読みしない
        metar = pd.read_csv(args.pca_ref_meta, sep="\t")
        if args.max_points and len(Xr) > args.max_points:
            ridx = np.sort(np.random.default_rng(0).choice(len(Xr), args.max_points, replace=False))
            Xr = np.asarray(Xr[ridx])   # 必要行だけ実体化
            metar = metar.iloc[ridx].reset_index(drop=True)
        else:
            Xr = np.asarray(Xr)
        sys.stderr.write(f"[pca] 共通基底を参照から学習 (N={len(Xr):,}) → サンプルを投影\n")
        Zr = embed_fast(Xr, metar, os.path.join(args.model, "model.h5"), args.device, args.batch)
        pca = PCA(n_components=min(2, Z.shape[1]), random_state=0).fit(Zr)
        P = pca.transform(Z)
        if P.shape[1] == 1: P = np.hstack([P, np.zeros((len(P), 1))])
    else:
        P = pca2d(Z)
    out = pd.DataFrame({
        "read_id": meta.get("read_id", pd.Series(range(len(meta)))),
        "run": (meta["run_accession"] if "run_accession" in meta.columns else ""),
        "chrom": meta.get("chrom"), "midpoint": meta.get("midpoint", meta.get("cut_pos_r1")),
        "grna_mismatch": meta.get("grna_mismatch"),
        "on_target": on.astype(int),
        "cluster": labels,
        "is_ontarget_cluster": (labels == oc).astype(int) if oc is not None else 0,
        "pc1": P[:, 0], "pc2": P[:, 1],
    })
    for k in range(Z.shape[1]):
        out[f"latent_{k}"] = Z[:, k]
    out.to_csv(args.out_prefix + ".tsv", sep="\t", index=False)
    sys.stderr.write(f"[tsv] {args.out_prefix}.tsv  ({len(out)} 行, latent {Z.shape[1]}D)\n")
    _plot(out, os.path.basename(args.out_prefix), args.out_prefix + ".png", args.show, args.color_by)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--clusters", help="モードA: 既存 clusters.tsv")
    ap.add_argument("--model", help="モードB: モデルdir(model.h5)")
    ap.add_argument("--features"); ap.add_argument("--meta")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--run", default=None, help="この run だけに絞る")
    ap.add_argument("--targets", default=None)
    ap.add_argument("--grna", default=None)
    ap.add_argument("--on-target", dest="on_target", default=None)
    ap.add_argument("--mm-threshold", type=float, default=1.0)
    ap.add_argument("--window", type=int, default=1000)
    ap.add_argument("--ot-source", default="auto")
    ap.add_argument("--min-cluster-size", type=int, default=25)
    ap.add_argument("--min-samples", type=int, default=10)
    ap.add_argument("--no-cluster", action="store_true",
                    help="クラスタリングを省略(表示だけ高速化; on_target で色分け)")
    ap.add_argument("--max-points", type=int, default=200000,
                    help="描画/クラスタ用サブサンプル点数(0で全件)。大きいデータの無反応対策")
    ap.add_argument("--pca-ref", default=None,
                    help="PCA基底を学習する参照 features.npy(例 combined_features.npy)。共通基底で投影し全サンプルの軸を揃える")
    ap.add_argument("--pca-ref-meta", default=None, help="--pca-ref に対応する meta.tsv")
    ap.add_argument("--device", default="auto", help="推論デバイス auto/mps/cpu/cuda(既定auto=MPS優先)")
    ap.add_argument("--batch", type=int, default=65536, help="エンコードのバッチサイズ")
    ap.add_argument("--train-if-missing", action="store_true",
                    help="モードBでモデルが無ければ features から個別AEを学習してから表示")
    ap.add_argument("--epochs", type=int, default=None, help="--train-if-missing 時の学習epoch")
    ap.add_argument("--color-by", choices=["cluster", "run", "on_target"], default="cluster",
                    help="散布図の色分け: cluster(既定)/run(サンプル別)/on_target")
    ap.add_argument("--no-tsv", action="store_true", help="TSVを書き出さない(大規模で高速化)")
    ap.add_argument("--tsv-subsample", action="store_true", help="TSVも--max-pointsにサブサンプル")
    ap.add_argument("--show", action="store_true", help="画面にも表示(GUI環境; 無い環境では付けない)")
    a = ap.parse_args()
    if a.clusters:
        mode_a(a)
    elif a.model and a.features and a.meta:
        mode_b(a)
    else:
        ap.error("--clusters (モードA) か --model/--features/--meta (モードB) のいずれかを指定")


if __name__ == "__main__":
    main()
