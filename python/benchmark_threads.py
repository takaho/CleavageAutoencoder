#!/usr/bin/env python3
"""
benchmark_threads.py  -  bam2matrix の workers / pysam_threads 効果測定

測定項目:
  - workers      : 染色体並列プロセス数 (1, 2, 4, 8, ...)
  - pysam_threads: 各ワーカーの BGZF デコンプレッションスレッド数 (1, 2, 4)

実行例:
  python benchmark_threads.py \\
      -i sorted.bam \\
      -o /tmp/bench_out \\
      --chroms chr1 chr2 chr3 chr4 \\
      --workers 1 2 4 8 \\
      --pysam-threads 1 2 4 \\
      --repeat 2

出力:
  benchmark_results.tsv  : 条件ごとの wall/cpu 時間
  benchmark_results.png  : ヒートマップ / 折れ線グラフ
"""

import argparse
import itertools
import json
import logging
import multiprocessing
import os
import subprocess
import sys
import tempfile
import time
from typing import List, Optional, Tuple

import numpy as np
import pandas as pd

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    datefmt='%H:%M:%S',
)
logger = logging.getLogger('benchmark')


# ── bam2matrix の内部関数を直接呼ぶためにインポート ──────────────────────
sys.path.insert(0, os.path.dirname(__file__))
import bam2matrix as bm


def _run_one(
    bam_path:     str,
    eff_path:     str,
    chroms:       List[Tuple[str, int]],
    workers:      int,
    pysam_threads: int,
    params:       dict,
) -> Tuple[float, float, int]:
    """
    指定条件で _chrom_worker を走らせ (wall_sec, cpu_sec, n_used) を返す。
    """
    tasks = [
        dict(
            bam_path          = bam_path,
            eff_path          = eff_path,
            chrom             = chrom,
            chrom_len         = chrom_len,
            min_mapq          = params['min_mapq'],
            max_dist          = params['max_dist'],
            wsize             = params['wsize'],
            step              = params['wsize'] // 2,
            min_reads         = params['min_reads'],
            feature_dim       = params['feature_dim'],
            is_guideseq       = params.get('is_guideseq', False),
            dsodn             = params.get('dsodn', ''),
            dsodn_rc          = params.get('dsodn_rc', ''),
            genome_dir        = params.get('genome_dir'),
            blacklist_paths   = params.get('blacklist'),
            cas_offinder_path = params.get('cas_offinder'),
            cas_threshold     = params.get('cas_threshold', 3),
            pysam_threads     = pysam_threads,
        )
        for chrom, chrom_len in chroms
    ]

    t0_wall = time.perf_counter()
    t0_cpu  = time.process_time()

    if workers == 1:
        results = [bm._chrom_worker(t) for t in tasks]
    else:
        with multiprocessing.Pool(min(workers, len(tasks))) as pool:
            results = pool.map(bm._chrom_worker, tasks)

    wall = time.perf_counter() - t0_wall
    cpu  = time.process_time()  - t0_cpu
    n_used = sum(r['n_used'] for r in results)
    return wall, cpu, n_used


def _get_chroms(bam_path: str, wanted: Optional[List[str]]) -> List[Tuple[str, int]]:
    chroms = bm.get_bam_chroms(bam_path, logger)
    if wanted:
        s = set(wanted)
        chroms = [(c, l) for c, l in chroms if c in s]
    return chroms


def parse_args():
    p = argparse.ArgumentParser(description='bam2matrix スレッド数ベンチマーク')
    p.add_argument('-i', '--bam', required=True, help='座標ソート済み BAM')
    p.add_argument('-o', '--output', default='benchmark_results',
                   help='出力プレフィックス (.tsv / .png)')
    p.add_argument('--chroms', nargs='+', metavar='CHR',
                   help='測定に使う染色体 (省略時: BAM 全染色体)')
    p.add_argument('--workers', nargs='+', type=int,
                   default=[1, 2, 4, 8],
                   help='workers 候補リスト  [default: 1 2 4 8]')
    p.add_argument('--pysam-threads', nargs='+', type=int,
                   default=[1, 2, 4],
                   help='pysam_threads 候補リスト  [default: 1 2 4]')
    p.add_argument('--repeat', type=int, default=2,
                   help='各条件の繰り返し回数 (平均を記録)  [default: 2]')
    p.add_argument('--config', help='bam2matrix の config.json')
    p.add_argument('--no-plot', action='store_true',
                   help='グラフ出力をスキップ (matplotlib 不要)')
    return p.parse_args()


def main():
    args = parse_args()

    # ── デフォルトパラメータ ────────────────────────────────────────────
    params = dict(bm.DEFAULTS)
    if args.config:
        with open(args.config) as f:
            params.update(json.load(f))

    hist_size   = params['max_dist'] * 2 + 1
    feature_dim = hist_size + 2 if not params.get('is_guideseq') else hist_size * 2 + 2
    params['feature_dim'] = feature_dim

    # ── 染色体リスト ────────────────────────────────────────────────────
    all_chroms = _get_chroms(args.bam, args.chroms)
    if not all_chroms:
        logger.error('測定対象の染色体がありません')
        sys.exit(1)
    logger.info(f'測定染色体: {[c for c, _ in all_chroms]}')

    # ── BAM ヘッダ検証 ──────────────────────────────────────────────────
    eff_path, tmp_bam = bm._open_bam_safe(args.bam, logger)
    logger.info(f'effective BAM: {eff_path}')

    # ── CPU コア数を超える workers を除外 ─────────────────────────────
    cpu_count = os.cpu_count() or 1
    max_useful_workers = min(cpu_count, len(all_chroms))
    worker_list = sorted(set(w for w in args.workers if w <= max_useful_workers))
    if not worker_list:
        worker_list = [1]
    logger.info(f'workers 候補: {worker_list}  (CPU: {cpu_count}コア, 染色体: {len(all_chroms)}本)')

    thread_list = sorted(set(args.pysam_threads))

    # ── 測定ループ ─────────────────────────────────────────────────────
    records = []
    conditions = list(itertools.product(worker_list, thread_list))
    n_cond = len(conditions)

    for i, (workers, pthreads) in enumerate(conditions, 1):
        total_threads = workers * pthreads
        logger.info(
            f'[{i}/{n_cond}] workers={workers}  pysam_threads={pthreads}  '
            f'合計スレッド={total_threads}'
        )
        wall_times, cpu_times = [], []
        n_used_list = []

        for rep in range(args.repeat):
            wall, cpu, n_used = _run_one(
                bam_path      = args.bam,
                eff_path      = eff_path,
                chroms        = all_chroms,
                workers       = workers,
                pysam_threads = pthreads,
                params        = params,
            )
            wall_times.append(wall)
            cpu_times.append(cpu)
            n_used_list.append(n_used)
            logger.info(f'  rep {rep+1}: wall={wall:.1f}s  cpu={cpu:.1f}s  windows={n_used}')

        records.append(dict(
            workers        = workers,
            pysam_threads  = pthreads,
            total_threads  = total_threads,
            wall_mean      = np.mean(wall_times),
            wall_std       = np.std(wall_times),
            cpu_mean       = np.mean(cpu_times),
            cpu_std        = np.std(cpu_times),
            speedup        = None,     # baseline (workers=1, threads=1) で後から算出
            n_chroms       = len(all_chroms),
            n_windows      = int(np.mean(n_used_list)),
        ))

    # ── クリーンアップ ──────────────────────────────────────────────────
    if tmp_bam:
        for p in [tmp_bam, tmp_bam + '.bai']:
            try:
                os.unlink(p)
            except OSError:
                pass

    # ── 結果集計 ────────────────────────────────────────────────────────
    df = pd.DataFrame(records)

    baseline_rows = df[(df['workers'] == 1) & (df['pysam_threads'] == 1)]
    if not baseline_rows.empty:
        baseline_wall = baseline_rows.iloc[0]['wall_mean']
        df['speedup'] = baseline_wall / df['wall_mean']

    out_tsv = args.output + '_results.tsv'
    df.to_csv(out_tsv, sep='\t', index=False, float_format='%.3f')
    logger.info(f'結果を保存: {out_tsv}')

    # ── コンソール表示 ──────────────────────────────────────────────────
    print('\n=== ベンチマーク結果 ===')
    cols = ['workers', 'pysam_threads', 'total_threads',
            'wall_mean', 'wall_std', 'cpu_mean', 'speedup']
    print(df[cols].to_string(index=False, float_format=lambda x: f'{x:.2f}'))

    if not args.no_plot:
        _plot(df, args.output, len(all_chroms))


def _plot(df: pd.DataFrame, prefix: str, n_chroms: int) -> None:
    try:
        import matplotlib.pyplot as plt
        import matplotlib.cm as cm
    except ImportError:
        logger.warning('matplotlib が見つかりません。--no-plot で省略できます。')
        return

    worker_vals = sorted(df['workers'].unique())
    thread_vals = sorted(df['pysam_threads'].unique())

    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    fig.suptitle(f'bam2matrix スレッド効率  (染色体数={n_chroms})')

    # ── (1) wall time ヒートマップ ────────────────────────────────────
    ax = axes[0]
    heat = np.full((len(thread_vals), len(worker_vals)), np.nan)
    for r in df.itertuples():
        wi = worker_vals.index(r.workers)
        ti = thread_vals.index(r.pysam_threads)
        heat[ti, wi] = r.wall_mean
    im = ax.imshow(heat, aspect='auto', cmap='RdYlGn_r')
    ax.set_xticks(range(len(worker_vals))); ax.set_xticklabels(worker_vals)
    ax.set_yticks(range(len(thread_vals))); ax.set_yticklabels(thread_vals)
    ax.set_xlabel('workers (プロセス数)'); ax.set_ylabel('pysam_threads/worker')
    ax.set_title('wall time (秒、低いほど良)')
    fig.colorbar(im, ax=ax)
    for ti in range(len(thread_vals)):
        for wi in range(len(worker_vals)):
            v = heat[ti, wi]
            if not np.isnan(v):
                ax.text(wi, ti, f'{v:.1f}s', ha='center', va='center', fontsize=8)

    # ── (2) speedup ヒートマップ ──────────────────────────────────────
    ax = axes[1]
    heat2 = np.full((len(thread_vals), len(worker_vals)), np.nan)
    for r in df.itertuples():
        wi = worker_vals.index(r.workers)
        ti = thread_vals.index(r.pysam_threads)
        if r.speedup and not np.isnan(r.speedup):
            heat2[ti, wi] = r.speedup
    im2 = ax.imshow(heat2, aspect='auto', cmap='RdYlGn')
    ax.set_xticks(range(len(worker_vals))); ax.set_xticklabels(worker_vals)
    ax.set_yticks(range(len(thread_vals))); ax.set_yticklabels(thread_vals)
    ax.set_xlabel('workers (プロセス数)'); ax.set_ylabel('pysam_threads/worker')
    ax.set_title('speedup (workers=1, threads=1 基準)')
    fig.colorbar(im2, ax=ax)
    for ti in range(len(thread_vals)):
        for wi in range(len(worker_vals)):
            v = heat2[ti, wi]
            if not np.isnan(v):
                ax.text(wi, ti, f'{v:.2f}x', ha='center', va='center', fontsize=8)

    # ── (3) workers vs wall time 折れ線 (threads 別) ─────────────────
    ax = axes[2]
    colors = cm.tab10(np.linspace(0, 0.5, len(thread_vals)))
    for color, pt in zip(colors, thread_vals):
        sub = df[df['pysam_threads'] == pt].sort_values('workers')
        ax.errorbar(sub['workers'], sub['wall_mean'], yerr=sub['wall_std'],
                    label=f'pysam_threads={pt}', marker='o', color=color, capsize=4)
    ideal_base = df[(df['workers'] == 1) & (df['pysam_threads'] == 1)]
    if not ideal_base.empty:
        base = ideal_base.iloc[0]['wall_mean']
        ws = np.array(sorted(worker_vals), dtype=float)
        ax.plot(ws, base / ws, 'k--', alpha=0.4, label='理想スケーリング')
    ax.set_xlabel('workers (プロセス数)')
    ax.set_ylabel('wall time (秒)')
    ax.set_title('workers vs wall time')
    ax.legend(fontsize=8)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    out_png = prefix + '_results.png'
    plt.savefig(out_png, dpi=150, bbox_inches='tight')
    logger.info(f'グラフを保存: {out_png}')
    plt.show()


if __name__ == '__main__':
    main()
