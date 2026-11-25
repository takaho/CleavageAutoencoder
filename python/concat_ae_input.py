#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
concat_ae_input.py
make_ae_input.py が Run ごとに出力した _features.npy / _meta.tsv を
モデル群単位で連結し、1つの学習入力にまとめる。

各 meta に由来 Run を示す 'run_accession' 列を付与し、idx を振り直す。
（train_ae.py の manifest はこの run_accession 列から source_runs を記録する）

使い方:
  concat_ae_input.py -o work/<model>/combined  RUN1=prefix1 RUN2=prefix2 ...
    prefixX は make_ae_input.py の -o 値（{prefix}_features.npy / {prefix}_meta.tsv）
"""
import argparse, os, sys
import numpy as np
import pandas as pd

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-o', '--out', required=True, help='出力プレフィックス')
    ap.add_argument('inputs', nargs='+', help='RUN=prefix の並び')
    a = ap.parse_args()

    feats, metas, dims = [], [], set()
    for tok in a.inputs:
        if '=' not in tok:
            sys.exit(f'不正な入力トークン(RUN=prefix 形式で指定): {tok}')
        run, prefix = tok.split('=', 1)
        fnpy, fmeta = prefix + '_features.npy', prefix + '_meta.tsv'
        if not (os.path.exists(fnpy) and os.path.exists(fmeta)):
            print(f'[warn] 入力欠損スキップ: {run} ({prefix})', file=sys.stderr); continue
        X = np.load(fnpy).astype(np.float32)
        m = pd.read_csv(fmeta, sep='\t')
        if len(X) != len(m):
            sys.exit(f'{run}: 行数不一致 features={len(X)} meta={len(m)}')
        m = m.copy(); m['run_accession'] = run
        feats.append(X); metas.append(m); dims.add(X.shape[1])

    if not feats:
        sys.exit('連結対象がありません')
    if len(dims) != 1:
        sys.exit(f'特徴量次元が不一致: {sorted(dims)}')

    X = np.vstack(feats)
    meta = pd.concat(metas, ignore_index=True)
    if 'idx' in meta.columns:
        meta['idx'] = range(len(meta))
    else:
        meta.insert(0, 'idx', range(len(meta)))

    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    np.save(a.out + '_features.npy', X)
    meta.to_csv(a.out + '_meta.tsv', sep='\t', index=False)
    print(f'連結完了: {a.out}_features.npy shape={X.shape}  '
          f'({len(feats)} runs, {len(meta)} rows)')

if __name__ == '__main__':
    main()
