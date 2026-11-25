#!/usr/bin/env python3
"""
query_window.py  -  bam2matrix.py 出力から染色体位置でウィンドウを検索し JSON を返す

ヒストグラムの符号規則:
    dist ≤ 0  → CIRCLE-seq 配置 (<-R1 R2->)  ※ユーザー表記: "-"
    dist > 0  → Background  配置 (R1-> <-R2)  ※ユーザー表記: "+"
  _norm_split の min/plus 分割がこの区分と一致するため、最大値で逆正規化するだけで
  生カウントを復元できる（距離符号が方向を兼ねる設計）。

Usage (CLI):
    python query_window.py PREFIX QUERY [QUERY ...] [options]

    PREFIX  : bam2matrix.py の -o プレフィックス
    QUERY   :
        "chrom:center"         → center が一致するウィンドウ
        "chrom:start-end"      → center がその範囲に含まれる全ウィンドウ
        整数                   → meta.tsv の idx 列で検索

    例:
        python query_window.py /path/ae/sample chr1:55055000
        python query_window.py /path/ae/sample chr1:55047126-55067096 -o result.json
        python query_window.py /path/ae/sample 42 --pretty

    複数 PREFIX:
        python query_window.py --prefix /path/s1 /path/s2 -- chr1:55055000

Library:
    from query_window import query_windows, load_prefix_data, PrefixData

    result = query_windows("/path/ae/sample", ["chr1:55055000"])
    # → {"prefix": str, "max_dist": int, "windows": [WindowRecord, ...]}

    # 同一 prefix を繰り返し使う場合はキャッシュ
    data   = load_prefix_data("/path/ae/sample")
    result = query_windows_from_data(data, ["chr1:55055000", "chr2:1000-2000"])

JSON 構造:
    windows[i]:
        idx                 : int   - meta.tsv の行番号
        id                  : str   - "chrom:center"
        chrom               : str
        center              : int
        win_start           : int
        win_end             : int
        n_reads             : int   - フィルタ前の全ペア数
        n_pairs_circleseq   : int   - CIRCLE-seq 方向ペア数 (<-R1 R2->)
        n_pairs_background  : int   - Background 方向ペア数 (R1-> <-R2)
        gc_content          : float
        cas_score           : float
        distances           : list[int]  - [-max_dist, ..., max_dist]
        hist_minus          : list[int]  - CIRCLE-seq 側生カウント (dist ≤ 0)
        hist_plus           : list[int]  - Background  側生カウント (dist > 0)
        hist_max_minus      : int   - CIRCLE-seq 側の最大生カウント値
        hist_max_plus       : int   - Background  側の最大生カウント値
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from dataclasses import dataclass, field
from typing import List, Optional

import numpy as np
import pandas as pd
import scipy.sparse as sp


# ─────────────────────────────────────────────────────────────────────────────
# キャッシュ可能なデータ構造
# ─────────────────────────────────────────────────────────────────────────────

@dataclass
class PrefixData:
    """prefix のロード済みデータをまとめて保持するキャッシュ用クラス。"""
    prefix:    str
    max_dist:  int
    hist_size: int
    meta:      pd.DataFrame
    feat_csr:  sp.csr_matrix


def load_prefix_data(prefix: str) -> PrefixData:
    """
    prefix に対応するファイル群をロードして PrefixData を返す。

    ロードするファイル:
        {prefix}_features.npz  : sparse CSR 特徴行列 (必須)
        {prefix}_meta.tsv      : ウィンドウメタデータ (必須)
        {prefix}_params.json   : max_dist 等のパラメータ (任意)
    """
    npz_path  = prefix + '_features.npz'
    meta_path = prefix + '_meta.tsv'
    par_path  = prefix + '_params.json'

    for p in (npz_path, meta_path):
        if not os.path.exists(p):
            raise FileNotFoundError(f'見つかりません: {p}')

    meta     = pd.read_csv(meta_path, sep='\t')
    feat_csr = sp.load_npz(npz_path)   # sparse のまま保持

    params = {}
    if os.path.exists(par_path):
        with open(par_path, encoding='utf-8') as f:
            params = json.load(f)

    if 'max_dist' in params:
        max_dist = int(params['max_dist'])
    else:
        # features.npz の次元から逆算 (CIRCLE-seq: dim = 2*max_dist+3, GUIDE-seq: 4*max_dist+4)
        feat_dim = feat_csr.shape[1]
        # CIRCLE-seq 判定: (feat_dim - 2) が奇数
        hist_size_guess = feat_dim - 2
        if hist_size_guess > 0 and hist_size_guess % 2 == 1:
            max_dist = (hist_size_guess - 1) // 2
        else:
            max_dist = 250  # デフォルト

    return PrefixData(
        prefix    = prefix,
        max_dist  = max_dist,
        hist_size = 2 * max_dist + 1,
        meta      = meta,
        feat_csr  = feat_csr,
    )


# ─────────────────────────────────────────────────────────────────────────────
# クエリパース
# ─────────────────────────────────────────────────────────────────────────────

def _parse_query(query: str, meta: pd.DataFrame) -> List[int]:
    """クエリ文字列 → meta DataFrame の行インデックスリスト (iloc 用)。"""
    # 整数: idx 列で検索
    if query.lstrip('-').isdigit():
        idx = int(query)
        hits = meta.index[meta['idx'] == idx].tolist()
        if not hits:
            raise ValueError(f'idx={idx} が見つかりません')
        return hits

    if ':' not in query:
        raise ValueError(f'クエリ形式が無効: {query}  ("chrom:pos" か "chrom:start-end" を指定)')

    chrom, coord = query.split(':', 1)

    if '-' in coord:
        # 範囲クエリ: center が [start, end] に含まれるウィンドウ
        try:
            s_str, e_str = coord.rsplit('-', 1)
            s, e = int(s_str), int(e_str)
        except ValueError:
            raise ValueError(f'クエリ形式が無効: {query}')
        hits = meta.index[
            (meta['chrom'] == chrom) &
            (meta['center'] >= s) &
            (meta['center'] <= e)
        ].tolist()
    else:
        # 単点クエリ: id 列と完全一致 → なければ center と一致
        try:
            pos = int(coord)
        except ValueError:
            raise ValueError(f'クエリ形式が無効: {query}')
        hits = meta.index[meta['id'] == query].tolist()
        if not hits:
            hits = meta.index[meta['center'] == pos].tolist()
        if not hits:
            # win_start ≤ pos < win_end を含むウィンドウ
            hits = meta.index[
                (meta['chrom'] == chrom) &
                (meta['win_start'] <= pos) &
                (meta['win_end'] > pos)
            ].tolist()

    if not hits:
        raise ValueError(f'{query!r} に一致するウィンドウがありません')
    return hits


# ─────────────────────────────────────────────────────────────────────────────
# コアクエリ関数
# ─────────────────────────────────────────────────────────────────────────────

def _build_window_record(
    ri:        int,
    row:       pd.Series,
    feat_vec:  np.ndarray,
    max_dist:  int,
    hist_size: int,
) -> dict:
    """1 行のメタデータと特徴ベクトルからウィンドウ辞書を構築する。

    hist_max_minus/plus が meta に存在する場合 (bam2matrix.py 新形式) は
    生カウントを復元する。存在しない旧形式ファイルでは正規化済み値を返す。
    """
    # dist ≤ 0 側 (CIRCLE-seq 配置) が vec[0..max_dist]
    # dist > 0 側 (Background 配置) が vec[max_dist+1..hist_size-1]
    norm_minus = feat_vec[:max_dist + 1]           # 正規化済み (0〜1)
    norm_plus  = feat_vec[max_dist + 1:hist_size]  # 正規化済み (0〜1)

    has_max = 'hist_max_minus' in row.index
    if has_max:
        m_minus = int(row['hist_max_minus'])
        m_plus  = int(row['hist_max_plus'])
        hist_minus: list = np.round(norm_minus * m_minus).astype(int).tolist()
        hist_plus:  list = np.round(norm_plus  * m_plus ).astype(int).tolist()
        normalized = False
    else:
        m_minus = m_plus = None
        hist_minus = [round(v, 6) for v in norm_minus.tolist()]
        hist_plus  = [round(v, 6) for v in norm_plus.tolist()]
        normalized = True

    rec = {
        'idx':                int(row.get('idx', ri)),
        'id':                 str(row.get('id', '')),
        'chrom':              str(row.get('chrom', '')),
        'center':             int(row.get('center', 0)),
        'win_start':          int(row.get('win_start', 0)),
        'win_end':            int(row.get('win_end', 0)),
        'n_reads':            int(row.get('n_reads', 0)),
        'n_pairs_circleseq':  int(row.get('n_pairs_minus', 0)),
        'n_pairs_background': int(row.get('n_pairs_plus', 0)),
        'hist_max_minus':     m_minus,
        'hist_max_plus':      m_plus,
        'gc_content':         float(row.get('gc_content', float('nan'))),
        'cas_score':          float(row.get('cas_score', float('nan'))),
        'hist_minus':         hist_minus,
        'hist_plus':          hist_plus,
    }
    if normalized:
        rec['_note'] = 'hist values are max-normalized (0-1); rerun bam2matrix to get raw counts'
    return rec


def query_windows_from_data(data: PrefixData, queries: List[str]) -> dict:
    """
    ロード済み PrefixData を受け取り、クエリに一致するウィンドウの JSON 辞書を返す。

    Returns
    -------
    {
        "prefix":   str,
        "max_dist": int,
        "windows":  list[dict]
    }
    """
    seen: set = set()
    ordered: List[int] = []
    errors: List[str]  = []

    for q in queries:
        try:
            for ri in _parse_query(q, data.meta):
                if ri not in seen:
                    seen.add(ri)
                    ordered.append(ri)
        except ValueError as exc:
            errors.append(str(exc))

    if errors:
        raise ValueError('\n'.join(errors))

    windows = []
    for ri in ordered:
        row      = data.meta.iloc[ri]
        feat_vec = data.feat_csr[ri].toarray().flatten().astype(np.float32)
        windows.append(_build_window_record(ri, row, feat_vec, data.max_dist, data.hist_size))

    return {
        'prefix':    data.prefix,
        'max_dist':  data.max_dist,
        'distances': list(range(-data.max_dist, data.max_dist + 1)),  # 全ウィンドウ共通
        'windows':   windows,
    }


def query_windows(prefix: str, queries: List[str]) -> dict:
    """
    prefix と クエリリストを受け取り、ウィンドウ情報の JSON 辞書を返す。

    Parameters
    ----------
    prefix  : bam2matrix.py の -o プレフィックス
    queries : ["chrom:pos", "chrom:start-end", "整数", ...]

    Returns
    -------
    {"prefix": str, "max_dist": int, "windows": list[dict]}
    """
    data = load_prefix_data(prefix)
    return query_windows_from_data(data, queries)


# ─────────────────────────────────────────────────────────────────────────────
# CLI
# ─────────────────────────────────────────────────────────────────────────────

def _parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description='bam2matrix.py 出力から染色体位置でウィンドウを検索し JSON で表示する',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    p.add_argument(
        'queries', nargs='*', metavar='QUERY',
        help='"chrom:pos", "chrom:start-end", または整数 (idx)',
    )
    p.add_argument(
        '--prefix', nargs='+', metavar='PREFIX',
        help='bam2matrix.py の -o プレフィックス（複数可）。'
             '位置引数として PREFIX を最初に与える方法も可',
    )
    p.add_argument('-o', '--output', default=None, metavar='FILE',
                   help='JSON 保存先ファイルパス（省略時は stdout）')
    p.add_argument('--pretty', action='store_true',
                   help='インデント付きで整形出力する')
    p.add_argument('--no-hist', action='store_true',
                   help='distances / hist_minus / hist_plus を省いてコンパクトに表示')
    return p.parse_args()


def main() -> None:
    args = _parse_args()

    # prefix と query の解決
    # 使い方 A: query_window.py PREFIX QUERY ...  (prefix を先頭クエリとして解釈)
    # 使い方 B: query_window.py --prefix P1 P2 -- QUERY ...
    if args.prefix:
        prefixes = args.prefix
        queries  = args.queries
    elif args.queries:
        prefixes = [args.queries[0]]
        queries  = args.queries[1:]
    else:
        sys.exit('[ERROR] PREFIX と QUERY を指定してください')

    if not queries:
        sys.exit('[ERROR] クエリが指定されていません')

    all_results = []
    for prefix in prefixes:
        try:
            result = query_windows(prefix, queries)
        except (FileNotFoundError, ValueError) as exc:
            print(f'[ERROR] {exc}', file=sys.stderr)
            sys.exit(1)

        if args.no_hist:
            result.pop('distances', None)
            for w in result['windows']:
                w.pop('hist_minus', None)
                w.pop('hist_plus', None)

        all_results.append(result)

    # 単一 prefix なら result をそのまま出力
    output = all_results[0] if len(all_results) == 1 else all_results
    indent = 2 if args.pretty else None
    text   = json.dumps(output, ensure_ascii=False, indent=indent)

    if args.output:
        os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
        with open(args.output, 'w', encoding='utf-8') as f:
            f.write(text)
        print(f'保存: {args.output}')
    else:
        print(text)


if __name__ == '__main__':
    main()
