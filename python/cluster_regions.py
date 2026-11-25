#!/usr/bin/env python3
"""
cluster_regions.py  ─  bam2matrix.py 出力のゲノム領域を特徴類似性でクラスタリング

Autoencoder を用いず、各特徴成分ごとの距離を明示的に定義してクラスタリングする。

距離定義 (4成分の加重平均):
    d(i, j) = w_cas   * |cas_i  - cas_j|
            + w_gc    * |gc_i   - gc_j|
            + w_minus * H(minus_i,  minus_j)   # CIRCLE-seq 配置リードの距離分布
            + w_plus  * H(plus_i,   plus_j)    # Background 配置リードの距離分布

    H: ヒストグラム間距離 (--hist-metric)
        cosine      : 1 - コサイン類似度  [デフォルト, 高速, O(N^2 * K)]
        l1          : L1 ノルム (正規化ヒストグラム間の絶対差の和)
        wasserstein : Wasserstein-1 / EMD  [低速だが峰の位置に敏感, O(N^2 * K)]
        js          : Jensen-Shannon ダイバージェンス

クラスタリング手法 (--method):
    hierarchical : 凝集型階層クラスタリング  [デフォルト]
    dbscan       : DBSCAN (密度ベース, クラスタ数不要)
    optics       : OPTICS (DBSCAN の改良版, 密度変化に頑健)

Usage:
    # 基本 (デフォルト: hierarchical, cosine, 等重み, 10 クラスタ)
    python cluster_regions.py outs/sample1

    # CIRCLE-seq 分布を重視して 20 クラスタに分類
    python cluster_regions.py outs/sample1 --n-clusters 20 --w-minus 3.0

    # 距離閾値でクラスタリング (クラスタ数を自動決定)
    python cluster_regions.py outs/sample1 --dist-thresh 0.4

    # DBSCAN
    python cluster_regions.py outs/sample1 --method dbscan --eps 0.25 --min-samples 3

    # Wasserstein 距離 (低速, 精度重視)
    python cluster_regions.py outs/sample1 --hist-metric wasserstein

入力 (bam2matrix.py の -o プレフィックス):
    {input}_features.npz
    {input}_meta.tsv
    {input}_params.json

出力 (--output-dir, デフォルト: {input}_cl/):
    clusters.tsv          : メタ情報 + cluster_id + 各成分の距離記録
    cluster_summary.tsv   : クラスタごとの統計 (サイズ, 平均 cas/gc/reads など)
    distance_stats.tsv    : 距離行列の統計 (分布確認用)
    distance_matrix.npz   : 全ペア距離行列 sparse (--save-dist 指定時のみ)
"""

import argparse
import json
import logging
import os
import sys
import warnings
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import scipy.cluster.hierarchy as sch
import scipy.spatial.distance as ssd
import scipy.sparse as sp

DEFAULTS = {
    'method':      'hierarchical',
    'linkage':     'average',    # hierarchical のリンケージ (average/complete/single)
    'n_clusters':  10,           # hierarchical: クラスタ数
    'dist_thresh': None,         # hierarchical: 距離閾値 (指定時は n_clusters より優先)
    'eps':         0.3,          # DBSCAN/OPTICS: 近傍半径
    'min_samples': 5,            # DBSCAN/OPTICS: コアポイント最小サンプル数
    'hist_metric': 'cosine',     # ヒストグラム距離指標
    'w_cas':       1.0,          # Cas-offinder スコアの重み
    'w_gc':        1.0,          # GC% の重み
    'w_minus':     1.0,          # CIRCLE-seq 分布の重み
    'w_plus':      1.0,          # Background 分布の重み
}


# ─────────────────────────────────────────────────────────────────────────────
# 引数パーサ
# ─────────────────────────────────────────────────────────────────────────────
def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description='bam2matrix.py 出力のゲノム領域を特徴類似性でクラスタリング',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument('input',
                   help='bam2matrix.py の -o プレフィックス')
    p.add_argument('--output-dir', default=None,
                   help='出力ディレクトリ (デフォルト: {input}_cl/)')

    cl = p.add_argument_group('クラスタリング')
    cl.add_argument('--method', default=None,
                    choices=['hierarchical', 'dbscan', 'optics'],
                    help=f'手法  [default: {DEFAULTS["method"]}]')
    cl.add_argument('--linkage', default=None,
                    choices=['average', 'complete', 'single'],
                    help=f'hierarchical のリンケージ  [default: {DEFAULTS["linkage"]}]')
    cl.add_argument('--n-clusters', type=int, default=None,
                    help=f'hierarchical: クラスタ数  [default: {DEFAULTS["n_clusters"]}]')
    cl.add_argument('--dist-thresh', type=float, default=None,
                    help='hierarchical: 距離閾値でクラスタ数を自動決定 (指定時は --n-clusters より優先)')
    cl.add_argument('--eps', type=float, default=None,
                    help=f'DBSCAN/OPTICS: 近傍半径  [default: {DEFAULTS["eps"]}]')
    cl.add_argument('--min-samples', type=int, default=None,
                    help=f'DBSCAN/OPTICS: コアポイント最小サンプル数  [default: {DEFAULTS["min_samples"]}]')

    d = p.add_argument_group('距離定義')
    d.add_argument('--hist-metric', default=None,
                   choices=['cosine', 'l1', 'wasserstein', 'js'],
                   help=f'ヒストグラム距離指標  [default: {DEFAULTS["hist_metric"]}]')
    d.add_argument('--w-cas',   type=float, default=None,
                   help=f'Cas-offinder スコアの重み  [default: {DEFAULTS["w_cas"]}]')
    d.add_argument('--w-gc',    type=float, default=None,
                   help=f'GC%% の重み  [default: {DEFAULTS["w_gc"]}]')
    d.add_argument('--w-minus', type=float, default=None,
                   help=f'CIRCLE-seq 配置分布の重み  [default: {DEFAULTS["w_minus"]}]')
    d.add_argument('--w-plus',  type=float, default=None,
                   help=f'Background 配置分布の重み  [default: {DEFAULTS["w_plus"]}]')

    p.add_argument('--save-dist', action='store_true',
                   help='全ペア距離行列を distance_matrix.npz として保存する')
    p.add_argument('--verbose', action='store_true')
    return p.parse_args()


def setup_logger(verbose: bool = False) -> logging.Logger:
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format='%(asctime)s %(levelname)s  %(message)s',
        datefmt='%H:%M:%S',
    )
    return logging.getLogger(__name__)


def resolve(args: argparse.Namespace, key: str):
    v = getattr(args, key, None)
    return v if v is not None else DEFAULTS[key]


# ─────────────────────────────────────────────────────────────────────────────
# 入力ファイル検索・読み込み
# ─────────────────────────────────────────────────────────────────────────────
def find_input_files(prefix: str) -> Tuple[str, str, str]:
    npz   = prefix + '_features.npz'
    tsv   = prefix + '_meta.tsv'
    jpath = prefix + '_params.json'
    missing = [f for f in [npz, tsv, jpath] if not os.path.exists(f)]
    if missing:
        raise FileNotFoundError(
            'bam2matrix.py の出力ファイルが見つかりません:\n'
            + '\n'.join(f'  {f}' for f in missing)
        )
    return npz, tsv, jpath


# ─────────────────────────────────────────────────────────────────────────────
# 特徴成分の抽出
# ─────────────────────────────────────────────────────────────────────────────
def extract_components(X: np.ndarray, params: dict) -> Dict[str, np.ndarray]:
    """
    特徴ベクトルから 4 成分 (cas, gc, minus_hist, plus_hist) を抽出する。

    minus_hist: ヒストグラムの distance ≤ 0 の部分 (CIRCLE-seq 配置)
    plus_hist : ヒストグラムの distance > 0 の部分 (Background 配置)

    GUIDE-seq の場合は ODN あり/なしの両ヒストグラムを結合する。
    """
    max_dist  = int(params['max_dist'])
    hist_size = int(params['hist_size'])   # = 2 * max_dist + 1
    protocol  = params.get('protocol', 'circleseq')

    if protocol == 'guideseq':
        hist_odn   = X[:, 0:hist_size]
        hist_noodn = X[:, hist_size:hist_size * 2]
        gc  = X[:, hist_size * 2]
        cas = X[:, hist_size * 2 + 1]
        # ODN あり・なしを結合してそれぞれ minus/plus を構成
        minus = np.concatenate([
            hist_odn[:, :max_dist + 1],      # ODN あり, distance ≤ 0
            hist_noodn[:, :max_dist + 1],    # ODN なし, distance ≤ 0
        ], axis=1)
        plus = np.concatenate([
            hist_odn[:, max_dist + 1:],      # ODN あり, distance > 0
            hist_noodn[:, max_dist + 1:],    # ODN なし, distance > 0
        ], axis=1)
    else:
        hist = X[:, 0:hist_size]
        gc   = X[:, hist_size]
        cas  = X[:, hist_size + 1]
        minus = hist[:, :max_dist + 1]       # distance ≤ 0 (CIRCLE-seq + 隣接)
        plus  = hist[:, max_dist + 1:]       # distance > 0 (Background)

    return {
        'cas':   cas.reshape(-1, 1).astype(np.float32),
        'gc':    gc.reshape(-1, 1).astype(np.float32),
        'minus': minus.astype(np.float32),
        'plus':  plus.astype(np.float32),
    }


# ─────────────────────────────────────────────────────────────────────────────
# ヒストグラム距離
# ─────────────────────────────────────────────────────────────────────────────
def _safe_normalize_rows(H: np.ndarray) -> np.ndarray:
    """行を L1 正規化。ゼロ行は全 0 のまま保持。"""
    s = H.sum(axis=1, keepdims=True)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        return np.where(s > 0, H / s, 0.0)


def _cosine_dist(H: np.ndarray) -> np.ndarray:
    """pairwise cosine 距離。ゼロ行どうしは 0, 片側ゼロは 1 とする。"""
    D = ssd.cdist(H, H, 'cosine').astype(np.float32)
    norms = np.linalg.norm(H, axis=1)
    zero  = norms == 0
    # 両方ゼロ → 0, 片側ゼロ → 1
    D[np.ix_(zero, ~zero)] = 1.0
    D[np.ix_(~zero, zero)] = 1.0
    D[np.ix_(zero, zero)]  = 0.0
    np.nan_to_num(D, nan=1.0, copy=False)
    return D


def _l1_dist(H: np.ndarray) -> np.ndarray:
    """L1 距離 (正規化済みヒストグラム間)。最大値は 2.0 → 0-1 に正規化。"""
    Hn = _safe_normalize_rows(H)
    D  = ssd.cdist(Hn, Hn, 'cityblock').astype(np.float32)
    return D / 2.0   # 0 ≤ D ≤ 1


def _js_dist(H: np.ndarray) -> np.ndarray:
    """Jensen-Shannon ダイバージェンス距離。"""
    Hn = _safe_normalize_rows(H)
    # scipy.spatial.distance に jensenshannon が存在するかチェック
    try:
        D = ssd.cdist(Hn, Hn, 'jensenshannon').astype(np.float32)
    except ValueError:
        # 古い scipy: 手動計算
        N  = Hn.shape[0]
        D  = np.zeros((N, N), dtype=np.float32)
        for i in range(N):
            for j in range(i + 1, N):
                m = 0.5 * (Hn[i] + Hn[j])
                def _kl(p, q):
                    mask = (p > 0) & (q > 0)
                    return np.sum(p[mask] * np.log(p[mask] / q[mask]))
                js = 0.5 * _kl(Hn[i], m) + 0.5 * _kl(Hn[j], m)
                D[i, j] = D[j, i] = np.sqrt(max(0.0, js))
    np.nan_to_num(D, nan=1.0, copy=False)
    np.clip(D, 0.0, 1.0, out=D)
    return D


def _wasserstein_dist(H: np.ndarray, logger: logging.Logger) -> np.ndarray:
    """
    Wasserstein-1 距離 (EMD)。ビン位置を均等スケール [0,1] に正規化する。
    計算量: O(N^2 * K)。N が大きい場合は低速なため警告を出す。
    """
    from scipy.stats import wasserstein_distance as wd
    N, K = H.shape
    if N > 2000:
        logger.warning(
            f'wasserstein 距離: N={N:,} は大きく時間がかかる場合があります。'
            ' cosine/l1 の使用を検討してください。'
        )
    positions = np.linspace(0.0, 1.0, K)
    max_dist_possible = 1.0   # positions の範囲
    D = np.zeros((N, N), dtype=np.float32)
    for i in range(N):
        hi = H[i]
        si = hi.sum()
        for j in range(i + 1, N):
            hj = H[j]
            sj = hj.sum()
            if si == 0 and sj == 0:
                d = 0.0
            elif si == 0 or sj == 0:
                d = max_dist_possible
            else:
                d = wd(positions, positions, hi, hj)
            D[i, j] = D[j, i] = d
    # 0-1 正規化
    mx = D.max()
    if mx > 0:
        D /= mx
    return D


def histogram_distance(
    H: np.ndarray,
    metric: str,
    logger: logging.Logger,
) -> np.ndarray:
    if metric == 'cosine':
        return _cosine_dist(H)
    elif metric == 'l1':
        return _l1_dist(H)
    elif metric == 'js':
        return _js_dist(H)
    elif metric == 'wasserstein':
        return _wasserstein_dist(H, logger)
    else:
        raise ValueError(f'未知のヒストグラム距離指標: {metric!r}')


# ─────────────────────────────────────────────────────────────────────────────
# 統合距離行列の計算
# ─────────────────────────────────────────────────────────────────────────────
def compute_distance_matrix(
    comps:   Dict[str, np.ndarray],
    weights: Dict[str, float],
    metric:  str,
    logger:  logging.Logger,
) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    """
    4 成分距離を計算し、加重平均の統合距離行列を返す。

    Returns
    -------
    D_total  : (N, N) 統合距離行列 (float32)
    D_parts  : 成分ごとの距離行列 dict (統計出力用)
    """
    N = comps['cas'].shape[0]
    D_parts: Dict[str, np.ndarray] = {}
    D_total = np.zeros((N, N), dtype=np.float32)
    total_w = 0.0

    for name, w in weights.items():
        if w <= 0:
            continue
        logger.info(f'  {name} 距離を計算中 (weight={w})...')
        arr = comps[name]
        if arr.shape[1] == 1:
            # スカラー: L1
            D = ssd.cdist(arr, arr, 'cityblock').astype(np.float32)
        else:
            D = histogram_distance(arr, metric, logger)
        D_parts[name] = D
        D_total += w * D
        total_w += w

    if total_w > 0:
        D_total /= total_w

    # 対称性の保証と対角 0
    D_total = (D_total + D_total.T) / 2
    np.fill_diagonal(D_total, 0.0)

    return D_total, D_parts


# ─────────────────────────────────────────────────────────────────────────────
# クラスタリング
# ─────────────────────────────────────────────────────────────────────────────
def cluster_hierarchical(
    D: np.ndarray,
    linkage: str,
    n_clusters: Optional[int],
    dist_thresh: Optional[float],
    logger: logging.Logger,
) -> np.ndarray:
    logger.info(f'階層クラスタリング: linkage={linkage}')
    condensed = ssd.squareform(D, checks=False)
    Z = sch.linkage(condensed, method=linkage)

    if dist_thresh is not None:
        labels = sch.fcluster(Z, t=dist_thresh, criterion='distance') - 1
        logger.info(f'  距離閾値 {dist_thresh} → {labels.max() + 1} クラスタ')
    else:
        labels = sch.fcluster(Z, t=n_clusters, criterion='maxclust') - 1
        logger.info(f'  n_clusters={n_clusters}')

    return labels.astype(np.int32)


def cluster_dbscan(
    D: np.ndarray,
    eps: float,
    min_samples: int,
    logger: logging.Logger,
) -> np.ndarray:
    from sklearn.cluster import DBSCAN
    logger.info(f'DBSCAN: eps={eps}  min_samples={min_samples}')
    labels = DBSCAN(eps=eps, min_samples=min_samples, metric='precomputed',
                    n_jobs=-1).fit_predict(D)
    n_noise = (labels == -1).sum()
    n_cl    = labels.max() + 1 if labels.max() >= 0 else 0
    logger.info(f'  クラスタ数={n_cl}  ノイズ点={n_noise:,}')
    return labels.astype(np.int32)


def cluster_optics(
    D: np.ndarray,
    eps: float,
    min_samples: int,
    logger: logging.Logger,
) -> np.ndarray:
    from sklearn.cluster import OPTICS
    logger.info(f'OPTICS: max_eps={eps}  min_samples={min_samples}')
    labels = OPTICS(max_eps=eps, min_samples=min_samples, metric='precomputed',
                    n_jobs=-1).fit_predict(D)
    n_noise = (labels == -1).sum()
    n_cl    = labels.max() + 1 if labels.max() >= 0 else 0
    logger.info(f'  クラスタ数={n_cl}  ノイズ点={n_noise:,}')
    return labels.astype(np.int32)


# ─────────────────────────────────────────────────────────────────────────────
# メイン処理
# ─────────────────────────────────────────────────────────────────────────────
def main() -> None:
    args   = parse_args()
    logger = setup_logger(args.verbose)

    # ── 入力ファイル ───────────────────────────────────────────────────────
    npz_path, tsv_path, json_path = find_input_files(args.input)

    with open(json_path, encoding='utf-8') as f:
        in_params = json.load(f)

    protocol    = in_params.get('protocol', 'circleseq')
    feature_dim = int(in_params['feature_dim'])

    # ── パラメータ解決 ─────────────────────────────────────────────────────
    method      = resolve(args, 'method')
    linkage     = resolve(args, 'linkage')
    n_clusters  = resolve(args, 'n_clusters')
    dist_thresh = args.dist_thresh          # None or float (--dist-thresh 優先)
    eps         = resolve(args, 'eps')
    min_samples = resolve(args, 'min_samples')
    hist_metric = resolve(args, 'hist_metric')
    weights = {
        'cas':   resolve(args, 'w_cas'),
        'gc':    resolve(args, 'w_gc'),
        'minus': resolve(args, 'w_minus'),
        'plus':  resolve(args, 'w_plus'),
    }

    out_dir = args.output_dir or (args.input + '_cl')
    os.makedirs(out_dir, exist_ok=True)

    logger.info('=' * 60)
    logger.info(f'入力プレフィックス : {args.input}')
    logger.info(f'プロトコル         : {protocol}')
    logger.info(f'feature_dim        : {feature_dim}')
    logger.info(f'手法               : {method}')
    logger.info(f'hist_metric        : {hist_metric}')
    logger.info(f'重み               : cas={weights["cas"]}  gc={weights["gc"]}  '
                f'minus={weights["minus"]}  plus={weights["plus"]}')
    logger.info(f'出力ディレクトリ   : {out_dir}')
    logger.info('=' * 60)

    # ── データ読み込み ─────────────────────────────────────────────────────
    logger.info('特徴量読み込み中...')
    X       = sp.load_npz(npz_path).toarray().astype(np.float32)
    meta_df = pd.read_csv(tsv_path, sep='\t')
    N       = X.shape[0]
    logger.info(f'サンプル数={N:,}  feature_dim={feature_dim}')

    if N > 50_000:
        logger.warning(
            f'サンプル数 {N:,} が大きく、距離行列 ({N}x{N}) のメモリ使用量が'
            f' {N*N*4/1e9:.1f} GB に達する可能性があります。'
        )

    # ── 特徴成分の抽出 ─────────────────────────────────────────────────────
    logger.info('特徴成分を抽出中...')
    comps = extract_components(X, in_params)
    del X

    logger.info(
        f'  minus_hist={comps["minus"].shape[1]}次元  '
        f'plus_hist={comps["plus"].shape[1]}次元  '
        f'gc/cas: scalar'
    )

    # ── 距離行列の計算 ─────────────────────────────────────────────────────
    logger.info('距離行列を計算中...')
    D_total, D_parts = compute_distance_matrix(comps, weights, hist_metric, logger)

    # 距離分布の統計
    upper = D_total[np.triu_indices(N, k=1)]
    dist_stats = pd.DataFrame([{
        'component': 'total',
        'mean':   float(upper.mean()),
        'std':    float(upper.std()),
        'min':    float(upper.min()),
        'p25':    float(np.percentile(upper, 25)),
        'median': float(np.median(upper)),
        'p75':    float(np.percentile(upper, 75)),
        'max':    float(upper.max()),
    }] + [
        {
            'component': name,
            'mean':   float(D[np.triu_indices(N, k=1)].mean()),
            'std':    float(D[np.triu_indices(N, k=1)].std()),
            'min':    float(D[np.triu_indices(N, k=1)].min()),
            'p25':    float(np.percentile(D[np.triu_indices(N, k=1)], 25)),
            'median': float(np.median(D[np.triu_indices(N, k=1)])),
            'p75':    float(np.percentile(D[np.triu_indices(N, k=1)], 75)),
            'max':    float(D[np.triu_indices(N, k=1)].max()),
        }
        for name, D in D_parts.items()
    ])
    stats_path = os.path.join(out_dir, 'distance_stats.tsv')
    dist_stats.to_csv(stats_path, sep='\t', index=False)
    logger.info(f'距離統計 → {stats_path}')
    logger.info(
        f'  全体距離: mean={upper.mean():.4f}  '
        f'median={np.median(upper):.4f}  max={upper.max():.4f}'
    )

    # 距離行列保存 (オプション)
    if args.save_dist:
        dist_path = os.path.join(out_dir, 'distance_matrix.npz')
        sp.save_npz(dist_path, sp.csr_matrix(D_total))
        logger.info(f'距離行列 → {dist_path}')

    # ── クラスタリング ─────────────────────────────────────────────────────
    logger.info('クラスタリング実行中...')
    if method == 'hierarchical':
        labels = cluster_hierarchical(
            D_total, linkage, n_clusters, dist_thresh, logger
        )
    elif method == 'dbscan':
        labels = cluster_dbscan(D_total, eps, min_samples, logger)
    elif method == 'optics':
        labels = cluster_optics(D_total, eps, min_samples, logger)
    else:
        raise ValueError(f'未知の手法: {method!r}')

    n_clusters_result = int(labels.max()) + 1 if labels.max() >= 0 else 0
    logger.info(f'クラスタ数: {n_clusters_result}')

    # ── 結果 TSV ──────────────────────────────────────────────────────────
    # メタ列
    base_cols = [c for c in
                 ['idx', 'id', 'chrom', 'win_start', 'win_end', 'center',
                  'n_reads', 'n_pairs_minus', 'n_pairs_plus',
                  'gc_content', 'cas_score', 'scaled_pos']
                 if c in meta_df.columns]
    out_df = meta_df[base_cols].copy().reset_index(drop=True)
    out_df['cluster_id'] = labels

    # 各ウィンドウのクラスタ内平均距離 (凝集度の指標)
    intra_dists = []
    for i in range(N):
        cl = labels[i]
        if cl < 0:                # ノイズ点
            intra_dists.append(np.nan)
            continue
        members = np.where(labels == cl)[0]
        if len(members) > 1:
            intra_dists.append(float(D_total[i, members[members != i]].mean()))
        else:
            intra_dists.append(0.0)
    out_df['intra_cluster_dist'] = intra_dists

    # 成分ごとの距離 (最近傍クラスタメンバーとの距離)
    for name, D in D_parts.items():
        col_vals = []
        for i in range(N):
            cl = labels[i]
            if cl < 0:
                col_vals.append(np.nan)
                continue
            members = np.where(labels == cl)[0]
            others  = members[members != i]
            col_vals.append(float(D[i, others].mean()) if len(others) > 0 else 0.0)
        out_df[f'intra_dist_{name}'] = col_vals

    cl_path = os.path.join(out_dir, 'clusters.tsv')
    out_df.to_csv(cl_path, sep='\t', index=False)
    logger.info(f'クラスタ割り当て → {cl_path}')

    # ── クラスタサマリ ────────────────────────────────────────────────────
    summary_rows = []
    for cl_id in sorted(out_df['cluster_id'].unique()):
        mask = out_df['cluster_id'] == cl_id
        sub  = out_df[mask]
        row  = {'cluster_id': cl_id, 'n_windows': int(mask.sum())}
        for col in ['n_reads', 'gc_content', 'cas_score', 'intra_cluster_dist']:
            if col in sub.columns:
                row[f'{col}_mean'] = round(float(sub[col].mean()), 4)
                row[f'{col}_max']  = round(float(sub[col].max()),  4)
        # 染色体の多様性
        if 'chrom' in sub.columns:
            row['n_chroms'] = int(sub['chrom'].nunique())
            row['chroms']   = ','.join(sorted(sub['chrom'].unique()))
        summary_rows.append(row)

    summary_df  = pd.DataFrame(summary_rows).sort_values('n_windows', ascending=False)
    summ_path   = os.path.join(out_dir, 'cluster_summary.tsv')
    summary_df.to_csv(summ_path, sep='\t', index=False)
    logger.info(f'クラスタサマリ → {summ_path}')

    # ── サマリ表示 ────────────────────────────────────────────────────────
    logger.info('─' * 60)
    logger.info(f'サンプル数          : {N:,}')
    logger.info(f'クラスタ数          : {n_clusters_result}')
    if (labels == -1).any():
        logger.info(f'ノイズ点            : {(labels == -1).sum():,}')
    logger.info('上位クラスタ (サイズ順):')
    for _, row in summary_df.head(10).iterrows():
        cas_mean = row.get('cas_score_mean', float('nan'))
        gc_mean  = row.get('gc_content_mean', float('nan'))
        intra    = row.get('intra_cluster_dist_mean', float('nan'))
        logger.info(
            f'  cl={int(row["cluster_id"]):>3}  '
            f'n={int(row["n_windows"]):>6}  '
            f'cas={cas_mean:.3f}  gc={gc_mean:.3f}  '
            f'intra_dist={intra:.4f}  '
            f'chroms={row.get("n_chroms", "?")}染色体'
        )
    logger.info('完了')


if __name__ == '__main__':
    main()
