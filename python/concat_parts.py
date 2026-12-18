#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""concat_parts.py - 特徴量パーツを省メモリ(memmap)で連結する。
   python3 concat_parts.py -o OUTPREFIX --run RUN prefix1 prefix2 ...
"""
import argparse, os, sys
import numpy as np, pandas as pd

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-o', '--out', required=True)
    ap.add_argument('--run', default=None, help='meta の run_accession に設定する値')
    ap.add_argument('inputs', nargs='+', help='prefix の並び (RUN=prefix も可)')
    a = ap.parse_args()

    prefixes, runs = [], []
    for tok in a.inputs:
        if '=' in tok:
            r, p = tok.split('=', 1)
        else:
            r, p = (a.run or os.path.basename(tok)), tok
        if os.path.exists(p + '_features.npy') and os.path.exists(p + '_meta.tsv'):
            prefixes.append(p); runs.append(r)
        else:
            print(f'[warn] 欠損スキップ: {p}', file=sys.stderr)
    if not prefixes: sys.exit('連結対象がありません')

    # 1st pass: 形状を調べる
    total, dim, dtype = 0, None, None
    for p in prefixes:
        X = np.load(p + '_features.npy', mmap_mode='r')
        if dim is None: dim, dtype = X.shape[1], X.dtype
        elif X.shape[1] != dim: sys.exit(f'次元不一致 {X.shape[1]} vs {dim}')
        total += X.shape[0]
        del X
    print(f'[concat] {len(prefixes)} parts -> ({total}, {dim}) {dtype}')

    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    out = np.lib.format.open_memmap(a.out + '_features.npy', mode='w+',
                                    dtype=np.float32, shape=(total, dim))
    off = 0
    metas = []
    for p, r in zip(prefixes, runs):
        X = np.load(p + '_features.npy', mmap_mode='r')
        n = X.shape[0]
        step = 100_000                       # 小分けにコピーしてピークメモリを抑える
        for s in range(0, n, step):
            e = min(s + step, n)
            out[off + s: off + e] = X[s:e]
        off += n
        m = pd.read_csv(p + '_meta.tsv', sep='\t')
        if len(m) != n: sys.exit(f'{p}: 行数不一致 {n} vs {len(m)}')
        m['run_accession'] = r
        metas.append(m)
        del X
        print(f'   + {os.path.basename(p)} {n:,} 行')
    out.flush(); del out

    meta = pd.concat(metas, ignore_index=True)
    if 'idx' in meta.columns: meta['idx'] = range(len(meta))
    else: meta.insert(0, 'idx', range(len(meta)))
    meta.to_csv(a.out + '_meta.tsv', sep='\t', index=False)
    print(f'連結完了: {a.out}_features.npy shape=({total}, {dim})  meta={len(meta):,} 行')

if __name__ == '__main__':
    main()
