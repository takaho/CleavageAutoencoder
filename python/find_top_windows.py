#!/usr/bin/env python3
"""
find_top_windows.py  -  マイナス側 (CIRCLE-seq 方向) リード数が多いウィンドウを検索

ヒストグラムの符号規則 (query_window.py と共通):
    dist ≤ 0  → CIRCLE-seq 配置 (<-R1 R2->, n_pairs_minus)
    dist > 0  → Background  配置 (R1-> <-R2,  n_pairs_plus)

Usage:
    python find_top_windows.py PREFIX [PREFIX ...] [options]

    例:
        # 上位 20 ウィンドウをテーブル表示
        python find_top_windows.py /path/ae/sample

        # 複数サンプル、上位 50、ヒストグラム付き JSON 保存
        python find_top_windows.py /path/ae/s1 /path/ae/s2 --top 50 --json out.json

        # 染色体・最小リード数フィルタ
        python find_top_windows.py /path/ae/sample --chrom chr1 --min-reads 10

Library:
    from find_top_windows import find_top_windows
    rows = find_top_windows("/path/ae/sample", top=20, min_reads=5)
    # → list of dict (meta 列 + hist_minus/hist_plus を含む)
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from typing import List, Optional

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from query_window import load_prefix_data, query_windows_from_data


# ─────────────────────────────────────────────────────────────────────────────
# コア関数
# ─────────────────────────────────────────────────────────────────────────────

def find_top_windows(
    prefix:     str,
    top:        int          = 20,
    min_reads:  int          = 0,
    chrom:      Optional[str]= None,
    sort_by:    str          = 'n_pairs_minus',
    with_hist:  bool         = False,
) -> List[dict]:
    """
    マイナス側リード数が多い上位ウィンドウを返す。

    Parameters
    ----------
    prefix     : bam2matrix.py の -o プレフィックス
    top        : 返すウィンドウ数
    min_reads  : n_reads の最小値フィルタ
    chrom      : 染色体フィルタ (None = 全染色体)
    sort_by    : ソートキー ('n_pairs_minus' | 'n_pairs_plus' | 'n_reads' | 'ratio')
                 'ratio' = n_pairs_minus / (n_reads + 1)
    with_hist  : True の場合 hist_minus / hist_plus を結果に付加する

    Returns
    -------
    list[dict]  各要素が 1 ウィンドウ (meta 列 + オプションで hist_*) を表す辞書
    """
    data = load_prefix_data(prefix)
    meta = data.meta.copy()

    # ── フィルタ ─────────────────────────────────────────────────────────
    if min_reads > 0:
        meta = meta[meta['n_reads'] >= min_reads]
    if chrom:
        meta = meta[meta['chrom'] == chrom]

    if meta.empty:
        return []

    # ── ソート ───────────────────────────────────────────────────────────
    if sort_by == 'ratio':
        meta = meta.copy()
        meta['_ratio'] = meta['n_pairs_minus'] / (meta['n_reads'] + 1)
        meta = meta.sort_values('_ratio', ascending=False).drop(columns='_ratio')
    else:
        meta = meta.sort_values(sort_by, ascending=False)

    # ── 重複除去: 同一カットサイトが隣接ウィンドウ (shift=0/step) に 2 回現れる ──
    # top × 4 件を候補として取り、オーバーラップしないものを貪欲に top 件選ぶ
    candidates = meta.head(top * 4).to_dict(orient='records')

    selected: list = []
    used: list = []   # (chrom, win_start, win_end) の選択済みリスト
    for r in candidates:
        chrom_r  = r['chrom']
        ws, we   = r['win_start'], r['win_end']
        # 既選択ウィンドウと重なるか
        overlap = any(
            chrom_r == c and ws < e and we > s
            for c, s, e in used
        )
        if not overlap:
            selected.append(r)
            used.append((chrom_r, ws, we))
        if len(selected) >= top:
            break

    rows = selected

    # ── ヒストグラム付加 ─────────────────────────────────────────────────
    if with_hist:
        queries = [f"{r['chrom']}:{r['center']}" for r in rows]
        result  = query_windows_from_data(data, queries)
        hist_map = {w['id']: w for w in result['windows']}

        for r in rows:
            wid = f"{r['chrom']}:{r['center']}"
            w   = hist_map.get(wid, {})
            r['hist_minus']     = w.get('hist_minus')
            r['hist_plus']      = w.get('hist_plus')
            r['hist_max_minus'] = w.get('hist_max_minus')
            r['hist_max_plus']  = w.get('hist_max_plus')
            if '_note' in w:
                r['_note'] = w['_note']

    return rows


# ─────────────────────────────────────────────────────────────────────────────
# 表示ユーティリティ
# ─────────────────────────────────────────────────────────────────────────────

def _print_table(rows: List[dict], prefix: str, sort_by: str = 'n_pairs_minus') -> None:
    """コンソール用テーブル表示。"""
    if not rows:
        print('[INFO] 条件に一致するウィンドウがありません')
        return

    cols = ['idx', 'chrom', 'center', 'win_start', 'win_end',
            'n_reads', 'n_pairs_minus', 'n_pairs_plus', 'gc_content', 'cas_score']
    cols = [c for c in cols if c in rows[0]]

    col_w = {c: max(len(c), max(len(str(r.get(c, ''))) for r in rows)) for c in cols}
    fmt   = '  '.join(f'{{:<{col_w[c]}}}' for c in cols)

    print(f'\nprefix: {prefix}  (上位 {len(rows)} 件, {sort_by} 降順)')
    print('─' * (sum(col_w.values()) + 2 * (len(cols) - 1)))
    print(fmt.format(*cols))
    print('─' * (sum(col_w.values()) + 2 * (len(cols) - 1)))
    for r in rows:
        print(fmt.format(*[str(r.get(c, '')) for c in cols]))
    print()


# ─────────────────────────────────────────────────────────────────────────────
# CLI
# ─────────────────────────────────────────────────────────────────────────────

def _parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description='マイナス側リード数が多いウィンドウを検索する',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument('prefixes', nargs='+', metavar='PREFIX',
                   help='bam2matrix.py の -o プレフィックス（複数可）')
    p.add_argument('--top', type=int, default=20,
                   help='表示するウィンドウ数')
    p.add_argument('--min-reads', type=int, default=0,
                   help='n_reads の最小値フィルタ')
    p.add_argument('--chrom', default=None,
                   help='染色体フィルタ (例: chr1)')
    p.add_argument('--sort-by', default='n_pairs_minus',
                   choices=['n_pairs_minus', 'n_pairs_plus', 'n_reads', 'ratio'],
                   help='ソートキー (ratio = n_pairs_minus / (n_reads+1))')
    p.add_argument('--json', default=None, metavar='FILE',
                   help='JSON 形式で保存するファイルパス (ヒストグラム付き)')
    p.add_argument('--no-table', action='store_true',
                   help='テーブル表示を省略する')
    p.add_argument('--pretty', action='store_true',
                   help='JSON をインデント付きで出力する')
    return p.parse_args()


def main() -> None:
    args   = _parse_args()
    output = {}

    for prefix in args.prefixes:
        with_hist = args.json is not None
        try:
            rows = find_top_windows(
                prefix    = prefix,
                top       = args.top,
                min_reads = args.min_reads,
                chrom     = args.chrom,
                sort_by   = args.sort_by,
                with_hist = with_hist,
            )
        except FileNotFoundError as exc:
            print(f'[ERROR] {exc}', file=sys.stderr)
            sys.exit(1)

        if not args.no_table:
            _print_table(rows, prefix, sort_by=args.sort_by)

        if args.json is not None:
            output[prefix] = {
                'top':        args.top,
                'sort_by':    args.sort_by,
                'min_reads':  args.min_reads,
                'chrom':      args.chrom,
                'windows':    rows,
            }

    if args.json:
        result = list(output.values())[0] if len(output) == 1 else output
        indent = 2 if args.pretty else None
        os.makedirs(os.path.dirname(os.path.abspath(args.json)), exist_ok=True)
        with open(args.json, 'w', encoding='utf-8') as f:
            json.dump(result, f, ensure_ascii=False, indent=indent,
                      default=lambda x: x.item() if hasattr(x, 'item') else str(x))
        print(f'JSON 保存: {args.json}')


if __name__ == '__main__':
    main()
