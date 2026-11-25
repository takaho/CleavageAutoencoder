#!/usr/bin/env python3
"""
preview_npy.py  ─  bam2matrix.py 出力から特定ウィンドウの特徴ベクトルを表示する

Usage:
    # ID 指定 (id 列 "chrom:center" と完全一致)
    python preview_npy.py outs/sample1 chr1:55055000

    # 位置範囲指定 (center がその範囲に含まれるウィンドウを全表示)
    python preview_npy.py outs/sample1 chr1:55047126-55067096

    # 行インデックス指定 (meta.tsv の idx 列)
    python preview_npy.py outs/sample1 42

    # PNG に保存
    python preview_npy.py outs/sample1 chr1:55055000 -o out.png

入力ファイル (bam2matrix.py の -o プレフィックスから自動解決):
    {prefix}_features.npz
    {prefix}_meta.tsv
    {prefix}_params.json  (オプション; max_dist の自動検出に使用)
"""

import argparse
import json
import os
import sys
from typing import List, Tuple

import numpy as np
import pandas as pd
import scipy.sparse as sp


def _load_data(prefix: str) -> Tuple[sp.csr_matrix, pd.DataFrame, dict]:
    npz_path  = prefix + '_features.npz'
    meta_path = prefix + '_meta.tsv'
    par_path  = prefix + '_params.json'

    if not os.path.exists(npz_path):
        sys.exit(f'[ERROR] 見つかりません: {npz_path}')
    if not os.path.exists(meta_path):
        sys.exit(f'[ERROR] 見つかりません: {meta_path}')

    mat  = sp.load_npz(npz_path)          # sparse CSR のまま保持 (全 dense 化しない)
    meta = pd.read_csv(meta_path, sep='\t')

    params: dict = {}
    if os.path.exists(par_path):
        with open(par_path, encoding='utf-8') as f:
            params = json.load(f)

    return mat, meta, params


def _find_rows(query: str, meta: pd.DataFrame) -> List[int]:
    """クエリ文字列から対象行インデックスを返す。

    対応形式:
      - 整数          → meta.idx の行番号
      - "chrom:pos"   → id 列と完全一致
      - "chrom:s-e"   → center が [s, e] のウィンドウ
    """
    if query.lstrip('-').isdigit():
        idx  = int(query)
        hits = meta[meta['idx'] == idx].index.tolist()
        if not hits:
            sys.exit(f'[ERROR] idx={idx} が見つかりません')
        return hits

    parts = query.split(':', 1)
    if len(parts) == 2 and '-' in parts[1]:
        chrom = parts[0]
        s_str, e_str = parts[1].rsplit('-', 1)
        try:
            s, e = int(s_str), int(e_str)
        except ValueError:
            sys.exit(f'[ERROR] 無効なクエリ: {query}')
        hits = meta[
            (meta['chrom'] == chrom) &
            (meta['center'] >= s) &
            (meta['center'] <= e)
        ].index.tolist()
        if not hits:
            sys.exit(f'[ERROR] {chrom}:{s}-{e} に一致するウィンドウがありません')
        return hits

    hits = meta[meta['id'] == query].index.tolist()
    if not hits:
        sys.exit(f'[ERROR] id="{query}" が見つかりません')
    return hits


def _plot_row(vec: np.ndarray, row: pd.Series, params: dict, ax, title: str = '') -> None:
    max_dist  = params.get('max_dist', (len(vec) - 2) // 2)
    hist_size = 2 * max_dist + 1

    hist      = vec[:hist_size]
    gc        = float(vec[hist_size])     if len(vec) > hist_size     else float('nan')
    cas       = float(vec[hist_size + 1]) if len(vec) > hist_size + 1 else float('nan')

    distances = np.arange(-max_dist, max_dist + 1)
    colors    = ['steelblue' if d <= 0 else 'tomato' for d in distances]

    ax.bar(distances, hist, width=1.0, color=colors, linewidth=0)
    ax.axvline(0, color='black', linewidth=0.8, linestyle='--')
    ax.set_xlabel('distance (bp)')
    ax.set_ylabel('normalized count')

    chrom     = row.get('chrom',         '?')
    center    = row.get('center',        '?')
    win_start = row.get('win_start',     '?')
    win_end   = row.get('win_end',       '?')
    n_pairs   = row.get('n_reads',       '?')
    n_minus   = row.get('n_pairs_minus', '?')
    n_plus    = row.get('n_pairs_plus',  '?')

    info = (f'gc={gc:.3f}  cas={cas:.3f}  '
            f'n_pairs={n_pairs}  (−{n_minus} / +{n_plus})')
    head = f'{chrom}:{win_start}-{win_end}  center={center}'
    ax.set_title(
        (f'{title}\n{head}\n{info}' if title else f'{head}\n{info}'),
        fontsize=9,
    )

    import matplotlib.patches as mpatches
    ax.legend(
        handles=[
            mpatches.Patch(color='steelblue', label='CIRCLE-seq (dist ≤ 0)'),
            mpatches.Patch(color='tomato',    label='Background (dist > 0)'),
        ],
        fontsize=7, loc='upper right',
    )


def main():
    p = argparse.ArgumentParser(
        description='bam2matrix.py 出力の特定ウィンドウを可視化する',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument('prefix', help='bam2matrix.py の -o プレフィックス')
    p.add_argument('query',  help='"chrom:pos" / "chrom:start-end" / 行インデックス')
    p.add_argument('-o', '--output', default=None, help='PNG 保存先 (省略時は画面表示)')
    p.add_argument('--no-show', action='store_true', help='画面表示せずに保存のみ')
    args = p.parse_args()

    mat, meta, params = _load_data(args.prefix)
    row_indices       = _find_rows(args.query, meta)

    try:
        import matplotlib
        if args.no_show or args.output:
            matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        import matplotlib.patches as _  # noqa: F401
    except ImportError:
        sys.exit('[ERROR] matplotlib が必要です: pip install matplotlib')

    n     = len(row_indices)
    ncols = min(n, 3)
    nrows = (n + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols,
                             figsize=(6 * ncols, 4 * nrows),
                             squeeze=False)

    for i, row_i in enumerate(row_indices):
        ax  = axes[i // ncols][i % ncols]
        vec = mat[row_i].toarray().flatten().astype(np.float32)
        _plot_row(vec, meta.iloc[row_i], params,
                  ax, title=f'row {row_i}' if n > 1 else '')

    for j in range(n, nrows * ncols):
        axes[j // ncols][j % ncols].set_visible(False)

    plt.tight_layout()

    if args.output:
        plt.savefig(args.output, dpi=150)
        print(f'保存: {args.output}')
    if not args.no_show:
        plt.show()

    print(f'\n{"─"*60}')
    print(f'prefix : {args.prefix}')
    print(f'query  : {args.query}  → {n} ウィンドウ')
    for row_i in row_indices:
        row = meta.iloc[row_i]
        n_pairs = row.get('n_reads', '?')
        gc_val  = row.get('gc_content', float('nan'))
        cas_val = row.get('cas_score',  float('nan'))
        print(f'  [{row_i:6d}] id={row.get("id","?")}  '
              f'n_pairs={n_pairs}  gc={gc_val:.3f}  cas={cas_val:.3f}')


if __name__ == '__main__':
    main()
