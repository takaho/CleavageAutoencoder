#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
cluster_ontarget.py
───────────────────
シリーズ全体で学習した共通 Autoencoder を使って個々の実験を特徴空間ベクトルへ変換し、
潜在空間(16D)で密度ベースクラスタリング(HDBSCAN→DBSCAN)を行う。
on-target を最も多く含むクラスターを「on-target クラスター」として同定し、
off-target 候補クラスター・背景(ノイズ)を分離して出力する。

2通りの埋め込みで実行して安定性を比較できる:
  --mode common : 共通AEの潜在16Dでクラスタ（固定基底・低リードでも安定）
  --mode perexp : その実験のみで特徴量にPCA→同次元でクラスタ（素朴ベースライン）
  --mode both   : 両方

on-target 判定（座標優先、無ければ gRNA mm≤1）:
  targets.tsv に on_target(chr:start-end) があれば midpoint が領域±window 内を on-target。
  無ければ grna_mismatch <= --mm-threshold を on-target とみなす。

出力(各 mode ごと):
  <out>/<tag>.<mode>.clusters.tsv        per-read: 座標/ mm / on_target / pca1,2 / cluster / is_ontarget_cluster
  <out>/<tag>.<mode>.ontarget_cluster.bed  on-target クラスター構成リードの切断部位(BED6, score=cluster size)
  <out>/<tag>.<mode>.summary.json        件数・純度・再現率・silhouette・クラスタ数・安定性
  <out>/<tag>.<mode>.png                 PCA-2D 散布図(クラスタ色分け・on-target強調)
"""
import os, sys, json, argparse, logging
import numpy as np
import pandas as pd

# 同じ python/ 内の train_ae からモデル I/O と特徴変換を再利用
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from train_ae import load_model_h5, stored_to_ae_input, STORED_DIM  # noqa

LOG = logging.getLogger("cluster_ontarget")


# ───────────────────────── クラスタリング ─────────────────────────
def _hdbscan(X, min_cluster_size, min_samples):
    """HDBSCAN を sklearn.cluster → hdbscan パッケージの順に試す。無ければ None。"""
    try:
        from sklearn.cluster import HDBSCAN  # sklearn>=1.3
        m = HDBSCAN(min_cluster_size=min_cluster_size,
                    min_samples=min_samples)
        return m.fit_predict(X), "sklearn.HDBSCAN"
    except Exception as e:
        LOG.debug(f"sklearn HDBSCAN 不可: {e}")
    try:
        import hdbscan
        m = hdbscan.HDBSCAN(min_cluster_size=min_cluster_size,
                            min_samples=min_samples)
        return m.fit_predict(X), "hdbscan.HDBSCAN"
    except Exception as e:
        LOG.debug(f"hdbscan パッケージ不可: {e}")
    return None, None


def _auto_eps(X, k):
    """k-距離グラフの肘(90パーセンタイル)から DBSCAN eps を推定。"""
    from sklearn.neighbors import NearestNeighbors
    k = max(2, min(k, len(X) - 1))
    nn = NearestNeighbors(n_neighbors=k).fit(X)
    d, _ = nn.kneighbors(X)
    kd = np.sort(d[:, -1])
    return float(np.percentile(kd, 90))


def _assign_rest(X, fit_idx, fit_labels):
    """サブサンプルで得たクラスタに、残り全点を最近傍重心で割り当てる。
    各クラスタの半径(メンバ距離の95パーセンタイル)を超える点は noise(-1)。"""
    from sklearn.neighbors import NearestNeighbors
    labels = np.full(len(X), -1, dtype=np.int64)
    labels[fit_idx] = fit_labels
    cl = np.array([c for c in np.unique(fit_labels) if c != -1])
    if len(cl) == 0:
        return labels
    Xf = X[fit_idx]
    cents = np.vstack([Xf[fit_labels == c].mean(axis=0) for c in cl])
    radii = np.array([np.percentile(
        np.linalg.norm(Xf[fit_labels == c] - cents[i], axis=1), 95)
        for i, c in enumerate(cl)])
    radii = np.maximum(radii, 1e-6)
    nn = NearestNeighbors(n_neighbors=1).fit(cents)
    rest = np.setdiff1d(np.arange(len(X)), fit_idx, assume_unique=False)
    # メモリを抑えるためブロック処理
    for s0 in range(0, len(rest), 200_000):
        blk = rest[s0:s0 + 200_000]
        d, i = nn.kneighbors(X[blk])
        d, i = d[:, 0], i[:, 0]
        ok = d <= radii[i]
        labels[blk[ok]] = cl[i[ok]]
    return labels


def cluster(X, min_cluster_size, min_samples, eps=None, max_points=0):
    """max_points を超える場合はサブサンプルでフィットし、残りを最近傍割当。"""
    if max_points and len(X) > max_points:
        rng = np.random.default_rng(0)
        fit_idx = rng.choice(len(X), size=max_points, replace=False)
        LOG.info(f"クラスタリング: {len(X):,} 点 → {max_points:,} 点でフィットし "
                 f"残りを最近傍クラスタ重心に割当")
        sub_lab, method = _cluster_core(X[fit_idx], min_cluster_size,
                                        min_samples, eps)
        labels = _assign_rest(X, fit_idx, sub_lab)
        n_cl = len([c for c in np.unique(labels) if c != -1])
        LOG.info(f"  → {n_cl:,} クラスタ, noise={int((labels == -1).sum()):,}")
        return labels, f"{method}+NNassign(fit={max_points})"
    return _cluster_core(X, min_cluster_size, min_samples, eps)


def _cluster_core(X, min_cluster_size, min_samples, eps=None):
    """
    密度ベースクラスタリング。背景はラベル -1(ノイズ)。
    戻り値: labels(np.ndarray), method(str)
    """
    labels, method = _hdbscan(X, min_cluster_size, min_samples)
    if labels is not None:
        return labels, method
    # フォールバック: DBSCAN(eps 自動)
    from sklearn.cluster import DBSCAN
    if eps is None:
        eps = _auto_eps(X, min_samples)
    LOG.info(f"HDBSCAN 不可 → DBSCAN(eps={eps:.4g}, min_samples={min_samples})")
    labels = DBSCAN(eps=eps, min_samples=min_samples).fit_predict(X)
    return labels, f"DBSCAN(eps={eps:.4g})"


# ───────────────────────── on-target 判定 ─────────────────────────
def load_targets(path):
    if not path or not os.path.exists(path):
        return pd.DataFrame()
    return pd.read_csv(path, sep="\t", dtype=str).fillna("")


def parse_region(s):
    import re
    if not s:
        return None
    m = re.match(r"^([\w.]+):(\d+)-(\d+)$", str(s).strip())
    if not m:
        return None
    return m.group(1), int(m.group(2)), int(m.group(3))


def parse_regions(s):
    """カンマ/セミコロン区切りの複数 on-target 領域を [(chrom,start,end), ...] で返す。"""
    import re as _re
    out = []
    for part in _re.split(r"[,;|]+", str(s or "")):
        r = parse_region(part)
        if r:
            out.append(r)
    return out


def label_on_target(meta, targets, run_override, grna_override,
                    ontarget_override, mm_threshold, window, ot_source='auto'):
    """
    行ごとに on_target(bool) と判定方式(method列)を付与。
    方式は run 単位: on_target 座標が分かれば coord、無ければ mm。
    combined(複数run)の場合は meta['run_accession'] 毎に解決する。
    """
    n = len(meta)
    on = np.zeros(n, dtype=bool)
    method_col = np.array(["none"] * n, dtype=object)

    # run ごとの on_target 領域を引く辞書
    def region_for(run):
        if ontarget_override:
            return parse_regions(ontarget_override)
        if not targets.empty and "run_accession" in targets.columns:
            row = targets[targets["run_accession"] == run]
            if len(row) and "on_target" in targets.columns:
                return parse_regions(row.iloc[0]["on_target"])
        return []

    runs = (meta["run_accession"] if "run_accession" in meta.columns
            else pd.Series([run_override or ""] * n))
    mm = meta["grna_mismatch"].astype(float).values if "grna_mismatch" in meta.columns \
        else np.full(n, np.nan)
    chrom = meta["chrom"].astype(str).values
    mid = meta["midpoint"].astype(float).values if "midpoint" in meta.columns \
        else meta.get("cut_pos_r1", pd.Series(np.zeros(n))).astype(float).values
    cas_flag = meta["cas_flag"].astype(str).values if "cas_flag" in meta.columns \
        else np.array(["na"] * n, dtype=object)
    cas_mm = (pd.to_numeric(meta["cas_mismatches"], errors="coerce").values
              if "cas_mismatches" in meta.columns else np.full(n, np.nan))

    def cas_available(idx):
        return np.any(np.isin(cas_flag[idx], ("in", "near", "out")))

    for run in pd.unique(runs):
        idx = np.where(runs.values == run)[0]
        regs = region_for(run)
        # 使用する方式を決定
        if ot_source == "coord":
            method = "coord" if regs else "mm"
        elif ot_source == "mm":
            method = "mm"
        elif ot_source == "cas":
            method = "cas"
        else:  # auto: coord > cas > mm
            method = "coord" if regs else ("cas" if cas_available(idx) else "mm")

        if method == "coord" and regs:
            hit = np.zeros(len(idx), dtype=bool)
            for rc, rs, re_ in regs:
                hit |= (chrom[idx] == rc) & (mid[idx] >= rs - window) & (mid[idx] <= re_ + window)
            on[idx] = hit
            method_col[idx] = "coord(%d領域)" % len(regs)
        elif method == "cas":
            fl = cas_flag[idx]; cm = cas_mm[idx]
            # on-target = PAM隣接プロトスペーサーが切断部位近傍にあり、ミスマッチ閾値以下
            hit = np.isin(fl, ("in", "near")) & (np.nan_to_num(cm, nan=9999) <= mm_threshold)
            on[idx] = hit
            method_col[idx] = "cas(mm<=%g)" % mm_threshold
        else:
            on[idx] = mm[idx] <= mm_threshold
            method_col[idx] = "mm<=%g" % mm_threshold
    return on, method_col


# ───────────────────────── 埋め込み ─────────────────────────
def embed_common(X_stored, meta, model_path):
    """共通AEの encoder で潜在16Dへ。"""
    import torch
    model = load_model_h5(model_path)
    model.eval()
    Xin = stored_to_ae_input(X_stored, meta)
    with torch.no_grad():
        z = model.encode(torch.from_numpy(Xin.astype(np.float32))).cpu().numpy()
    return z


def embed_perexp(X_stored, meta, n_comp):
    """その実験のみで AE入力相当の特徴に PCA（素朴ベースライン）。"""
    from sklearn.decomposition import PCA
    Xin = stored_to_ae_input(X_stored, meta)
    k = int(min(n_comp, Xin.shape[1], max(2, Xin.shape[0] - 1)))
    return PCA(n_components=k, random_state=0).fit_transform(Xin)


def pca2d(Z):
    from sklearn.decomposition import PCA
    if Z.shape[1] == 2:
        return Z.copy()
    k = min(2, Z.shape[1], max(1, Z.shape[0] - 1))
    p = PCA(n_components=k, random_state=0).fit_transform(Z)
    if p.shape[1] == 1:
        p = np.hstack([p, np.zeros((len(p), 1))])
    return p


# ───────────────────────── on-target クラスター選定 ─────────────────────────
def pick_ontarget_cluster(labels, on):
    """
    非ノイズのうち on-target を最多含むクラスターを選ぶ。
    on-target が皆無なら最大サイズ(=最も集積)のクラスターを候補とする。
    戻り値: (cluster_id or None, fallback:bool)
    """
    uniq = [c for c in np.unique(labels) if c != -1]
    if not uniq:
        return None, False
    if on.sum() > 0:
        best = max(uniq, key=lambda c: int(((labels == c) & on).sum()))
        return int(best), False
    best = max(uniq, key=lambda c: int((labels == c).sum()))
    return int(best), True


def silhouette_safe(Z, labels):
    try:
        from sklearn.metrics import silhouette_score
        m = labels != -1
        if m.sum() > 2 and len(np.unique(labels[m])) >= 2:
            # silhouette_score は O(n^2) なのでサブサンプルで近似
            n = int(m.sum())
            kw = {'sample_size': 20000, 'random_state': 0} if n > 20000 else {}
            return float(silhouette_score(Z[m], labels[m], **kw))
    except Exception:
        pass
    return None


# ───────────────────────── 安定性(サブサンプル) ─────────────────────────
def stability(Z, on, min_cluster_size, min_samples, fracs, reps, seed,
              max_points=0):
    """
    各 fraction でサブサンプル→再クラスタ→on-target再現率(on-targetクラスターに入る
    on-target 割合)の平均・標準偏差。低リードでの安定性を定量化。
    """
    rng = np.random.default_rng(seed)
    out = {}
    N = len(Z)
    for fr in fracs:
        rec = []
        for _ in range(reps):
            m = int(max(min_cluster_size * 2, N * fr))
            if m >= N:
                idx = np.arange(N)
            else:
                idx = rng.choice(N, size=m, replace=False)
            lab, _ = cluster(Z[idx], min_cluster_size, min_samples,
                             max_points=max_points)
            oc, _ = pick_ontarget_cluster(lab, on[idx])
            if oc is None or on[idx].sum() == 0:
                rec.append(0.0)
            else:
                rec.append(float(((lab == oc) & on[idx]).sum() / max(1, on[idx].sum())))
        out[f"{fr:g}"] = {"recall_mean": round(float(np.mean(rec)), 4),
                          "recall_std": round(float(np.std(rec)), 4),
                          "n": int(max(min_cluster_size * 2, N * fr))}
    return out


# ───────────────────────── プロット ─────────────────────────
def plot(P, labels, on, oc_id, title, path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:
        LOG.warning(f"matplotlib 不可、プロット省略: {e}")
        return
    fig, ax = plt.subplots(figsize=(7, 6))
    noise = labels == -1
    ax.scatter(P[noise, 0], P[noise, 1], s=3, c="#d9d9d9", label="background(noise)", linewidths=0)
    for c in [x for x in np.unique(labels) if x != -1]:
        m = labels == c
        is_oc = (c == oc_id)
        ax.scatter(P[m, 0], P[m, 1], s=6,
                   c=("#d62728" if is_oc else None),
                   label=(f"on-target cluster #{c}" if is_oc else f"cluster #{c}"),
                   linewidths=0, alpha=0.8)
    # on-target リードを×で強調
    ax.scatter(P[on, 0], P[on, 1], s=22, facecolors="none",
               edgecolors="black", linewidths=0.6, label="on-target read")
    ax.set_title(title); ax.set_xlabel("PC1"); ax.set_ylabel("PC2")
    ax.legend(loc="best", fontsize=7, markerscale=1.5)
    fig.tight_layout(); fig.savefig(path, dpi=130); plt.close(fig)


# ───────────────────────── 1 mode 実行 ─────────────────────────
def run_mode(mode, X, meta, on, method_col, args, tag):
    if mode == "common":
        Z = embed_common(X, meta, os.path.join(args.model, "model.h5"))
    else:
        Z = embed_perexp(X, meta, args.perexp_dim)
    labels, cmethod = cluster(Z, args.min_cluster_size, args.min_samples,
                              args.eps, args.max_cluster_points)
    oc_id, fallback = pick_ontarget_cluster(labels, on)
    P = pca2d(Z)

    is_oc = labels == oc_id if oc_id is not None else np.zeros(len(labels), bool)
    df = pd.DataFrame({
        "read_id": meta.get("read_id", pd.Series(range(len(meta)))),
        "run": (meta["run_accession"] if "run_accession" in meta.columns else ""),
        "chrom": meta["chrom"], "midpoint": meta.get("midpoint", meta.get("cut_pos_r1")),
        "grna_mismatch": meta.get("grna_mismatch"),
        "on_target": on.astype(int), "ot_method": method_col,
        "pc1": P[:, 0], "pc2": P[:, 1],
        "cluster": labels, "is_ontarget_cluster": is_oc.astype(int),
    })
    base = os.path.join(args.out, f"{tag}.{mode}")
    df.to_csv(base + ".clusters.tsv", sep="\t", index=False)

    # on-target クラスターの切断部位 BED6
    if oc_id is not None:
        sub = df[df["cluster"] == oc_id]
        bed = sub[["chrom", "midpoint"]].copy()
        bed["start"] = bed["midpoint"].astype(int)
        bed["end"] = bed["start"] + 1
        bed["name"] = sub["read_id"].values
        bed["score"] = len(sub)
        bed["strand"] = "."
        bed[["chrom", "start", "end", "name", "score", "strand"]].to_csv(
            base + ".ontarget_cluster.bed", sep="\t", index=False, header=False)

    n_noise = int((labels == -1).sum())
    n_clusters = int(len([c for c in np.unique(labels) if c != -1]))
    oc_mask = labels == oc_id if oc_id is not None else np.zeros(len(labels), bool)
    summary = {
        "tag": tag, "mode": mode, "cluster_method": cmethod,
        "n_reads": int(len(labels)), "n_on_target_reads": int(on.sum()),
        "n_clusters": n_clusters, "n_noise": n_noise,
        "ontarget_cluster_id": oc_id, "ontarget_fallback_largest": fallback,
        "ontarget_cluster_size": int(oc_mask.sum()),
        "on_target_in_cluster": int((oc_mask & on).sum()),
        # 純度: クラスター内 on-target 割合 / 再現率: 全 on-target のうちクラスターに入った割合
        "purity": round(float((oc_mask & on).sum() / max(1, oc_mask.sum())), 4),
        "recall": round(float((oc_mask & on).sum() / max(1, on.sum())), 4) if on.sum() else None,
        "silhouette": silhouette_safe(Z, labels),
    }
    if args.stability:
        try:
            summary["stability"] = stability(
                Z, on, args.min_cluster_size, args.min_samples,
                [float(x) for x in args.stability_fracs.split(",")],
                args.stability_reps, args.seed, args.max_cluster_points)
        except Exception as e:
            LOG.warning(f"stability 計算に失敗（非致命）: {e}")
            summary["stability"] = None
    with open(base + ".summary.json", "w") as fh:
        json.dump(summary, fh, ensure_ascii=False, indent=2)

    try:
        plot(P, labels, on, oc_id,
             f"{tag}  [{mode}]  on-target#{oc_id} "
             f"(purity={summary['purity']}, recall={summary['recall']})",
             base + ".png")
    except Exception as e:
        LOG.warning(f"プロット生成に失敗（非致命）: {e}")
    LOG.info(f"[{mode}] {tag}: clusters={n_clusters} noise={n_noise} "
             f"on-target#{oc_id} purity={summary['purity']} recall={summary['recall']}")
    return summary


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--features", required=True, help="_features.npy")
    p.add_argument("--meta", required=True, help="_meta.tsv")
    p.add_argument("--model", required=True, help="共通モデルのディレクトリ(model.h5 を含む)")
    p.add_argument("--out", required=True, help="出力ディレクトリ")
    p.add_argument("--tag", default=None, help="出力接頭辞(既定: features のベース名)")
    p.add_argument("--mode", choices=["common", "perexp", "both"], default="both")
    p.add_argument("--targets", default="data/targets.tsv", help="on_target/grna 参照 TSV")
    p.add_argument("--run", default=None, help="単一runのrun_accession(meta に無い場合)")
    p.add_argument("--grna", default=None)
    p.add_argument("--on-target", dest="on_target", default=None,
                   help="CHR:START-END で on-target 領域を直接指定")
    p.add_argument("--mm-threshold", type=float, default=1.0)
    p.add_argument("--ot-source", choices=["auto", "coord", "mm", "cas"], default="auto",
                   help="on-target判定の根拠: auto(coord>cas>mm)/coord/mm/cas(make_ae_inputのcas注釈)")
    p.add_argument("--window", type=int, default=1000, help="on-target 領域の許容窓(bp)")
    p.add_argument("--min-cluster-size", type=int, default=25)
    p.add_argument("--min-samples", type=int, default=10)
    p.add_argument("--eps", type=float, default=None, help="DBSCAN eps(既定:自動)")
    p.add_argument("--max-cluster-points", type=int, default=300000,
                   help="この点数を超えたらサブサンプルでフィットし残りを最近傍割当"
                        "(0=無効)。HDBSCAN は数百万点では実用的に停止する。")
    p.add_argument("--perexp-dim", type=int, default=16, help="perexp PCA 次元")
    p.add_argument("--stability", action="store_true", help="サブサンプル安定性を計算")
    p.add_argument("--stability-fracs", default="1.0,0.5,0.25,0.1")
    p.add_argument("--stability-reps", type=int, default=5)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("-v", "--verbose", action="store_true")
    return p.parse_args()


def main():
    args = parse_args()
    logging.basicConfig(level=logging.DEBUG if args.verbose else logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    os.makedirs(args.out, exist_ok=True)
    tag = args.tag or os.path.basename(args.features).replace("_features.npy", "").replace(".npy", "")

    X = np.load(args.features)
    if X.shape[1] != STORED_DIM:
        LOG.error(f"features 次元 {X.shape[1]} != {STORED_DIM}"); sys.exit(1)
    meta = pd.read_csv(args.meta, sep="\t")
    if len(meta) != len(X):
        LOG.error(f"meta 行数 {len(meta)} != features {len(X)}"); sys.exit(1)
    if "chrom_length" not in meta.columns:
        LOG.error("meta に chrom_length 列がありません"); sys.exit(1)

    targets = load_targets(args.targets)
    on, method_col = label_on_target(meta, targets, args.run, args.grna,
                                     args.on_target, args.mm_threshold, args.window,
                                     ot_source=args.ot_source)
    LOG.info(f"{tag}: reads={len(X):,}  on-target={int(on.sum()):,}  "
             f"({'座標' if 'coord' in set(method_col) else 'mm'}優先)")

    modes = ["common", "perexp"] if args.mode == "both" else [args.mode]
    results = {}
    for mode in modes:
        results[mode] = run_mode(mode, X, meta, on, method_col, args, tag)

    # both のとき安定性比較の要約を出す
    if len(modes) == 2 and args.stability:
        comp = {m: results[m].get("stability") for m in modes}
        with open(os.path.join(args.out, f"{tag}.stability_compare.json"), "w") as fh:
            json.dump(comp, fh, ensure_ascii=False, indent=2)
    print(json.dumps({m: {k: results[m][k] for k in
                          ("ontarget_cluster_id", "purity", "recall",
                           "n_clusters", "n_noise", "n_on_target_reads")}
                      for m in modes}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
