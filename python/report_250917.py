#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""共通モデル解析(CIRCLE-seq 250917)の結果可視化。

入力  : out250917/{models,work,clusters,parapeak}
出力  : out250917/report/<model>/*.png  +  out250917/report/index.html

使い方:
    python3 python/report_250917.py --outdir out250917
"""
import argparse, json, os, sys, glob, html
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

PALETTE = ['#4C78A8', '#F58518', '#54A24B', '#E45756',
           '#72B7B2', '#EECA3B', '#B279A2', '#9D755D']
FLAG_COLOR = {'in': '#E45756', 'near': '#F58518', 'out': '#9AA0A6'}


def _ex_re(patterns):
    import fnmatch
    return '|'.join('(?:%s)' % fnmatch.translate(p).rstrip('\\Z') for p in patterns)


def _excluded(name, patterns):
    import fnmatch
    return any(fnmatch.fnmatch(name, p) for p in patterns)


def _save(fig, path, figures, caption):
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    figures.append((os.path.basename(path), caption))
    print(f'  [fig] {path}')


def chrom_order(chroms):
    def key(c):
        s = c.replace('chr', '')
        if s.isdigit():
            return (0, int(s))
        return (1, {'X': 1, 'Y': 2, 'M': 3, 'MT': 3}.get(s, 9), s)
    return sorted(set(chroms), key=key)


def load_chrom_sizes(meta_path, fai_candidates):
    for fai in fai_candidates:
        if fai and os.path.exists(fai):
            d = {}
            with open(fai) as fh:
                for line in fh:
                    f = line.split('\t')
                    d[f[0]] = int(f[1])
            if d:
                return d
    if os.path.exists(meta_path):
        df = pd.read_csv(meta_path, sep='\t', usecols=['chrom', 'chrom_length'])
        return df.drop_duplicates('chrom').set_index('chrom')['chrom_length'].to_dict()
    return {}


# ---------------------------------------------------------------- 1. 学習曲線
def fig_training(model_dir, outdir, figures):
    p = os.path.join(model_dir, 'training_loss.csv')
    if not os.path.exists(p):
        return
    df = pd.read_csv(p)
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    ax.plot(df['epoch'], df['loss'], color=PALETTE[0], lw=1.6)
    ax.set_xlabel('epoch'); ax.set_ylabel('reconstruction loss (MSE)')
    ax.set_title('Autoencoder training')
    ax.grid(alpha=.25)
    lo = df['loss'].iloc[-1]
    ax.annotate(f'final = {lo:.4f}', xy=(df['epoch'].iloc[-1], lo),
                xytext=(-8, 14), textcoords='offset points',
                ha='right', fontsize=8, color='#555')
    _save(fig, os.path.join(outdir, 'f1_training_loss.png'), figures,
          '共通モデルの学習曲線。プラトーに達していれば学習は十分。')


# ------------------------------------------------- 2. 潜在空間 / 再構成誤差
def load_latent(model_dir, work_dir, max_points, exclude=()):
    p = os.path.join(model_dir, 'latent_coords.csv')
    if not os.path.exists(p):
        return None
    cols = ['idx', 'chrom', 'gap_length', 'grna_mismatch',
            'cas_flag', 'cas_mismatches', 'latent_0', 'latent_1', 'latent_2']
    chunks = []
    total = 0
    for ch in pd.read_csv(p, usecols=lambda c: c in cols, chunksize=500_000):
        total += len(ch)
        chunks.append(ch)
    df = pd.concat(chunks, ignore_index=True)
    del chunks
    # run ラベルを combined_meta から付与
    meta = os.path.join(work_dir, 'combined_meta.tsv')
    if os.path.exists(meta):
        m = pd.read_csv(meta, sep='\t', usecols=['idx', 'run_accession'])
        df = df.merge(m, on='idx', how='left')
    else:
        df['run_accession'] = 'all'
    if exclude:
        n0 = len(df)
        df = df[~df['run_accession'].astype(str).str.match(_ex_re(exclude))]
        print(f'  除外: {n0 - len(df):,} 点 ({", ".join(exclude)})')
    err = os.path.join(model_dir, 'reconstruction_error.csv')
    if os.path.exists(err):
        e = pd.read_csv(err, usecols=['idx', 'recon_error'])
        df = df.merge(e, on='idx', how='left')
    print(f'  latent: {total:,} 点 読み込み')
    if len(df) > max_points:
        # PAM 近傍(in/near)は希少なので全件残し、out のみ層化サブサンプル
        rare = df[df['cas_flag'].isin(['in', 'near'])]
        bulk = df[~df['cas_flag'].isin(['in', 'near'])]
        n_bulk = max(1000, max_points - len(rare))
        if len(bulk) > n_bulk:
            bulk = bulk.sample(n_bulk, random_state=0)
        df = pd.concat([bulk, rare], ignore_index=True)
        print(f'          → {len(df):,} 点にサブサンプル '
              f'(PAM in/near {len(rare):,} 件は全件保持)')
    return df


def fig_latent(df, outdir, figures):
    runs = [r for r in df['run_accession'].dropna().unique()]
    runs.sort()
    n = max(1, len(runs))
    fig, axes = plt.subplots(1, n, figsize=(3.2 * n, 3.4), squeeze=False,
                             sharex=True, sharey=True)
    for ax, run in zip(axes[0], runs):
        sub = df[df['run_accession'] == run]
        ax.hexbin(sub['latent_0'], sub['latent_1'], gridsize=60,
                  cmap='Blues', bins='log', mincnt=1, linewidths=0)
        hit = sub[sub['cas_flag'] == 'in']
        if len(hit):
            ax.scatter(hit['latent_0'], hit['latent_1'], s=4, c=FLAG_COLOR['in'],
                       alpha=.6, linewidths=0, label=f'PAM in ({len(hit):,})')
            ax.legend(fontsize=7, loc='upper right', framealpha=.8)
        ax.set_title(run, fontsize=9)
        ax.set_xlabel('latent 0')
    axes[0][0].set_ylabel('latent 1')
    fig.suptitle('Latent space (common model)', fontsize=11)
    _save(fig, os.path.join(outdir, 'f2_latent_space.png'), figures,
          '共通モデルの潜在空間。密度=全リード、赤=PAM 一致部位。'
          'Target と NTC で分布が重なれば共通モデルとして妥当、'
          '赤点が特定領域に集まれば切断シグナルが潜在空間で分離できている。')


def fig_recon(df, outdir, figures):
    if 'recon_error' not in df.columns or df['recon_error'].isna().all():
        return
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.4))
    ax = axes[0]
    for i, (run, sub) in enumerate(df.groupby('run_accession')):
        ax.hist(sub['recon_error'].dropna(), bins=120, histtype='step',
                density=True, lw=1.4, color=PALETTE[i % len(PALETTE)], label=run)
    ax.set_xlabel('reconstruction error'); ax.set_ylabel('density')
    ax.set_title('by sample'); ax.legend(fontsize=7); ax.grid(alpha=.2)
    ax.set_xlim(*df['recon_error'].quantile([.001, .999]))

    ax = axes[1]
    lo, hi = df['recon_error'].quantile([.001, .999])
    edges = np.linspace(lo, hi, 80)
    for flag in ['out', 'near', 'in']:
        sub = df[df['cas_flag'] == flag]['recon_error'].dropna()
        if len(sub) < 10:
            continue
        b = edges if len(sub) > 2000 else np.linspace(lo, hi, 25)
        ax.hist(sub, bins=b, histtype='step', density=True, lw=1.4,
                color=FLAG_COLOR[flag], label=f'{flag} (n={len(sub):,})')
    ax.set_xlabel('reconstruction error')
    ax.set_title('by PAM proximity'); ax.legend(fontsize=7); ax.grid(alpha=.2)
    ax.set_xlim(lo, hi)
    fig.suptitle('Reconstruction error', fontsize=11)
    _save(fig, os.path.join(outdir, 'f3_recon_error.png'), figures,
          '再構成誤差。PAM 近傍(in/near)が out より系統的にずれていれば、'
          'オートエンコーダが切断由来の構造を捉えている。'
          'Target と NTC の差は切断特異的シグナルの指標。')


def fig_mismatch(df, outdir, figures):
    if 'grna_mismatch' not in df.columns:
        return
    fig, ax = plt.subplots(figsize=(5.6, 3.4))
    bins = np.arange(-0.5, 21.5, 1)
    for i, (run, sub) in enumerate(df.groupby('run_accession')):
        v = sub['grna_mismatch'].dropna()
        if not len(v):
            continue
        ax.hist(v, bins=bins, histtype='step', density=True, lw=1.4,
                color=PALETTE[i % len(PALETTE)], label=run)
    ax.set_xlabel('gRNA mismatch count'); ax.set_ylabel('fraction of reads')
    ax.set_title('gRNA mismatch profile'); ax.legend(fontsize=7); ax.grid(alpha=.2)
    _save(fig, os.path.join(outdir, 'f4_mismatch_profile.png'), figures,
          'リードが載る位置の gRNA ミスマッチ数分布。Target で低ミスマッチ側に'
          '肩が出れば on/off-target 由来の切断が濃縮されている。')


# ---------------------------------------------------------------- 3. クラスタ
def fig_clusters(cluster_dir, outdir, figures, exclude=()):
    tsvs = sorted(glob.glob(os.path.join(cluster_dir, '*clusters.tsv')))
    if not tsvs:
        return
    df = pd.read_csv(tsvs[0], sep='\t')
    if exclude and 'run' in df.columns:
        n0 = len(df)
        df = df[~df['run'].astype(str).str.match(_ex_re(exclude))]
        print(f'  除外(cluster): {n0 - len(df):,} 点')
    if len(df) > 300_000:
        df = df.sample(300_000, random_state=0)
    fig, ax = plt.subplots(figsize=(6.4, 5.0))
    noise = df[df['cluster'] < 0]
    ax.scatter(noise['pc1'], noise['pc2'], s=2, c='#E2E5E9', linewidths=0,
               label=f'noise ({len(noise):,})')
    cl = df[df['cluster'] >= 0]
    # クラスタは潜在空間でほぼ1点に縮退するため重心+サイズで表示
    cen = cl.groupby('cluster').agg(pc1=('pc1', 'mean'), pc2=('pc2', 'mean'),
                                    n=('pc1', 'size'),
                                    ot=('is_ontarget_cluster', 'max')
                                    if 'is_ontarget_cluster' in cl.columns
                                    else ('pc1', 'size')).reset_index()
    cen = cen.sort_values('n')
    sc = ax.scatter(cen['pc1'], cen['pc2'], s=8 + 42 * np.sqrt(cen['n'] / cen['n'].max()),
                    c=np.log10(cen['n']), cmap='viridis', alpha=.75,
                    linewidths=.3, edgecolors='white')
    cb = fig.colorbar(sc, ax=ax, pad=.02, fraction=.045)
    cb.set_label('log10 cluster size', fontsize=8)
    cb.ax.tick_params(labelsize=7)
    if 'is_ontarget_cluster' in cl.columns:
        ot = cen[cen['ot'] == 1]
        if len(ot):
            ax.scatter(ot['pc1'], ot['pc2'], s=180, marker='*', c='none',
                       edgecolors='#E45756', linewidths=1.4, zorder=5,
                       label=f'on-target cluster ({len(ot)})')
    ax.set_xlabel('PC1'); ax.set_ylabel('PC2')
    ax.set_title('Cleavage-site clusters (latent PCA)', fontsize=11)
    ax.text(.02, .02,
            f'clusters={cen.shape[0]:,}  clustered reads={len(cl):,}  '
            f'largest={int(cen["n"].max()):,}',
            transform=ax.transAxes, fontsize=7, color='#666')
    ax.legend(fontsize=7, markerscale=1.4, loc='upper right', framealpha=.85)
    _save(fig, os.path.join(outdir, 'f5_clusters.png'), figures,
          '潜在空間 PCA 上のクラスタ重心。1クラスタ=1つの推定切断部位で、'
          '点の大きさと色がそのクラスタに属するリード数。灰色は noise(未クラスタ化)。'
          '赤い星が on-target と判定されたクラスタ。'
          '大きく孤立したクラスタほど強い切断シグナル。')

    comp = os.path.join(cluster_dir, 'COMPARISON.tsv')
    if os.path.exists(comp):
        c = pd.read_csv(comp, sep='\t')
        keep = [k for k in ['tag', 'mode', 'n_reads', 'n_on_target', 'n_clusters',
                            'purity', 'recall', 'silhouette'] if k in c.columns]
        c[keep].to_csv(os.path.join(outdir, 'cluster_metrics.tsv'),
                       sep='\t', index=False)


# ---------------------------------------------------------------- 4. parapeak
def fig_peaks(peak_root, chrom_sizes, outdir, figures, qthr, exclude=(),
              sites=None, ot_window=1000, controls=(),
              min_fold=0.0, min_pileup=0.0):
    samples = sorted(d for d in glob.glob(os.path.join(peak_root, '*'))
                     if os.path.isdir(d)
                     and not _excluded(os.path.basename(d), exclude))
    if not samples:
        return None
    rows, ot_rows = [], []
    manh, qcols = {}, {}
    for s in samples:
        name = os.path.basename(s)
        pk = os.path.join(s, f'{name}_peaks.tsv')
        sig = os.path.join(s, f'{name}.significant.bed')
        n_pk = n_sig = n_on = n_q = 0
        n_on_reg = n_off_reg = n_sites = 0
        role = 'control' if _excluded(name, controls) else 'target'
        if os.path.exists(pk):
            d = pd.read_csv(pk, sep='\t')
            n_pk = len(d)
            # site 列に頼らず、同定済み on-target 座標との重なりで判定する
            if sites:
                qc = 'q_nb' if 'q_nb' in d.columns else 'q_z'
                keep = ((d[qc] < qthr)
                        & (d['fold_enrichment'] >= min_fold)
                        & (d['pileup'] >= min_pileup))
                dq = d[keep]
                is_ot = pd.Series(False, index=dq.index)
                for si in sites:
                    if not si['chrom']:
                        continue
                    n_sites += 1
                    lo, hi = si['cut'] - ot_window, si['cut'] + ot_window
                    is_ot |= ((dq['chrom'] == si['chrom']) & (dq['end'] > lo)
                              & (dq['start'] < hi))
                    m = d[(d['chrom'] == si['chrom']) & (d['end'] > lo)
                          & (d['start'] < hi)]
                    if len(m):
                        b = m.loc[m[qc].idxmin()]
                        ok = bool(b[qc] < qthr
                                  and b['fold_enrichment'] >= min_fold
                                  and b['pileup'] >= min_pileup)
                        ot_rows.append(dict(
                            sample=name, grna=si['grna'],
                            locus=f"{si['chrom']}:{si['cut']:,}",
                            summit=int(b['summit']), pileup=float(b['pileup']),
                            fold=float(b['fold_enrichment']), q=float(b[qc]),
                            detected=ok))
                        n_on += int(ok)
                    else:
                        ot_rows.append(dict(
                            sample=name, grna=si['grna'],
                            locus=f"{si['chrom']}:{si['cut']:,}", summit=None,
                            pileup=0.0, fold=0.0, q=1.0, detected=False))
                # ピーク(ゲノム領域)の分類: 同一ピークが複数 gRNA に重なっても1領域
                n_on_reg = int(is_ot.sum())
                n_off_reg = int(len(dq) - n_on_reg)
            # q_z は飽和しやすい(全点 1e-300)ので、動的範囲のある方を選ぶ
            qcol = 'q_nb' if 'q_nb' in d.columns else 'q_z'
            if qcol in d.columns and d[qcol].max() < 1e-290 and 'q_z' in d.columns:
                qcol = 'q_z'
            d['_q'] = d[qcol]
            qcols[name] = qcol
            n_q = int(((d['_q'] < qthr)
                       & (d['fold_enrichment'] >= min_fold)
                       & (d['pileup'] >= min_pileup)).sum())
            manh[name] = d[['chrom', 'summit', '_q', 'fold_enrichment']]
        if os.path.exists(sig):
            d = pd.read_csv(sig, sep='\t')
            d.columns = [c.lstrip('#') for c in d.columns]
            n_sig = len(d)
        rows.append(dict(
            sample=name, role=role, peaks=n_pk, q_pass=n_q,
            on_target_regions=n_on_reg, off_target_regions=n_off_reg,
            on_target_detected=(f'{n_on}/{n_sites}' if n_sites else '-'),
            cluster_matched=n_sig))
    summary = pd.DataFrame(rows)
    summary.to_csv(os.path.join(outdir, 'peak_summary.tsv'), sep='\t', index=False)

    thr_txt = f'q<{qthr}'
    if min_fold: thr_txt += f', fold>={min_fold:g}'
    if min_pileup: thr_txt += f', pileup>={min_pileup:g}'
    nS = len(summary)
    labels = [f"{r['sample']}\n(control)" if r['role'] == 'control' else r['sample']
              for _, r in summary.iterrows()]
    x = np.arange(nS)
    fig, axes = plt.subplots(1, 2, figsize=(max(9.0, 2.0 * nS), 4.0),
                             gridspec_kw={'width_ratios': [1.6, 1]})

    # (a) ピーク数: 全ピーク / 有意 off-target / 有意 on-target
    ax = axes[0]
    w = .26
    ax.bar(x - w, summary['peaks'], width=w, color='#DCE2EA',
           label='all peaks called')
    ax.bar(x, summary['off_target_regions'], width=w, color=PALETTE[0],
           label=f'off-target ({thr_txt})')
    ax.bar(x + w, np.maximum(summary['on_target_regions'], 0), width=w,
           color=FLAG_COLOR['in'], label=f'on-target ({thr_txt})')
    for i, r in summary.iterrows():
        ax.text(i + w, max(r['on_target_regions'], 0.5) * 1.3,
                str(r['on_target_regions']), ha='center', fontsize=7,
                color=FLAG_COLOR['in'])
    ax.set_yscale('symlog'); ax.set_ylim(bottom=0)
    ax.set_xticks(x); ax.set_xticklabels(labels, rotation=18, ha='right', fontsize=7.5)
    ax.set_ylabel('number of peaks (genomic regions)')
    ax.set_title(f'(a) peaks classified by this pipeline  [{thr_txt}]',
                 fontsize=9.5)
    ax.legend(fontsize=7, loc='upper left'); ax.grid(alpha=.2, axis='y')

    # (b) on-target 部位の検出数 n/N
    ax = axes[1]
    nsite = max(1, int(summary['on_target_detected'].str.split('/').str[-1]
                       .astype(int).max()))
    det = summary['on_target_detected'].str.split('/').str[0].astype(int)
    ax.bar(x, det, width=.55,
           color=[FLAG_COLOR['in'] if r == 'target' else '#9AA0A6'
                  for r in summary['role']])
    ax.axhline(nsite, color='#888', lw=.8, ls='--')
    ax.text(nS - .4, nsite, f' N={nsite}', fontsize=7, color='#666', va='bottom')
    for i, v in enumerate(det):
        ax.text(i, v + nsite * .03, summary['on_target_detected'][i],
                ha='center', fontsize=7.5)
    ax.set_ylim(0, nsite * 1.25)
    ax.set_xticks(x); ax.set_xticklabels(labels, rotation=18, ha='right', fontsize=7.5)
    ax.set_ylabel('on-target sites with a significant peak')
    ax.set_title('(b) on-target detection (n / N gRNA)', fontsize=10)
    ax.grid(alpha=.2, axis='y')

    _save(fig, os.path.join(outdir, 'f6_peak_counts.png'), figures,
          f'判定基準: {thr_txt}。'
          '(a) 本パイプラインが分類したピーク(ゲノム領域)の数。'
          '灰=parapeak が呼んだ全ピーク、青=有意かつ on-target 座標から外れる領域'
          f'(off-target 候補)、赤=有意かつ on-target 座標 ±{ot_window}bp と重なる領域。'
          '同じピークが複数の gRNA に重なっても1領域として数える。'
          ' (b) gRNA N 本の on-target 部位のうち、有意ピークが得られた箇所数 n。'
          '(control) は gRNA を入れていない対照サンプルで、'
          'ここが 0 に近いことが実験の妥当性を示す。')

    # Manhattan
    if manh and chrom_sizes:
        order = [c for c in chrom_order(chrom_sizes) if c in chrom_sizes
                 and not any(t in c for t in ('_', 'Un', 'random'))]
        offset, acc = {}, 0
        for c in order:
            offset[c] = acc
            acc += chrom_sizes[c]
        n = len(manh)
        fig, axes = plt.subplots(n, 1, figsize=(11, 2.3 * n), squeeze=False,
                                 sharex=True)
        for ax, (name, d) in zip(axes[:, 0], manh.items()):
            d = d[d['chrom'].isin(offset)]
            xs = d['chrom'].map(offset) + d['summit']
            ys = -np.log10(np.clip(d['_q'], 1e-300, 1))
            idxs = np.array([order.index(c) for c in d['chrom']])
            col = np.where(idxs % 2 == 0, PALETTE[0], '#9AA0A6')
            sig = ys >= -np.log10(qthr)
            ax.scatter(xs[~sig], ys[~sig], s=4, c=col[~sig], linewidths=0)
            if sig.any():
                ax.scatter(xs[sig], ys[sig], s=14, c=FLAG_COLOR['in'],
                           linewidths=0, zorder=4,
                           label=f'q<{qthr} ({int(sig.sum())})')
                ax.legend(fontsize=6.5, loc='upper right', framealpha=.85)
            ax.axhline(-np.log10(qthr), color=FLAG_COLOR['in'], lw=.8, ls='--')
            ax.set_ylabel(f'{name}\n-log10 {qcols.get(name, "q")}', fontsize=8)
            ax.margins(y=.14)
            ax.grid(alpha=.15)
        main = [c for c in order if c.replace('chr', '') not in ('Y', 'M', 'MT')]
        axes[-1, 0].set_xticks([offset[c] + chrom_sizes[c] / 2 for c in main])
        axes[-1, 0].set_xticklabels([c.replace('chr', '') for c in main],
                                    fontsize=7)
        axes[-1, 0].set_xlim(0, acc)
        fig.suptitle('Genome-wide cleavage signal', fontsize=11)
        _save(fig, os.path.join(outdir, 'f7_manhattan.png'), figures,
              'ゲノム全体の切断シグナル(負の二項検定 q 値)。破線が有意水準、'
              '赤点が有意ピーク。サンプル間で共通に立つピークは系統的バイアス、'
              '特定サンプルだけに立つ高いピークが切断由来の候補。')
    return summary


# ------------------------------------------------- 4.5 on-target pileup
def resolve_sites(out, model, odir, args):
    """gRNA 1本につき1箇所の on-target 部位を同定して返す。"""
    import importlib.util
    here = os.path.dirname(os.path.abspath(__file__))
    spec = importlib.util.spec_from_file_location(
        'ontarget_pileup', os.path.join(here, 'ontarget_pileup.py'))
    op = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(op)

    kv = lambda lst: dict(x.split('=', 1) for x in lst if '=' in x)
    gmap, fmap = kv(args.grnas), kv(args.genome)

    # gRNA の入手元: --grnas model=path があればそれ、無ければ targets TSV
    grnas = None
    if model in gmap:
        grnas = op.parse_grnas(gmap[model])
    elif args.targets and os.path.exists(args.targets):
        t = pd.read_csv(args.targets, sep='\t')
        t = t[t['model'] == model] if 'model' in t.columns else t
        seqs, seen = [], set()
        for _, r in t.iterrows():
            for g in str(r.get('grna', '')).split(','):
                g = g.strip().upper()
                if g and g not in seen and set(g) <= set('ACGT'):
                    seen.add(g)
                    seqs.append((str(r.get('sample_title', '') or f'gRNA{len(seqs)+1}')
                                 .split()[0], g))
        grnas = seqs
    if not grnas:
        print('  on-target: gRNA が特定できないためスキップ')
        return None, None
    asm = 'mm10' if model.endswith('mm10') else 'hg38'
    fa = fmap.get(model) or os.path.join('refs', asm, 'genome.fa')
    fai = fa + '.fai'
    if not os.path.exists(fai):
        alt = os.path.join('refs', asm, 'genome.fa.fai')
        fai = alt if os.path.exists(alt) else None
    if not os.path.exists(fa):
        print(f'  on-target: ゲノム {fa} が無いためスキップ')
        return None, None
    # 同定済みならキャッシュを使う(ゲノム全走査は数十秒かかる)
    cache = os.path.join(odir, 'ontarget_sites.tsv')
    want = {g[0] for g in grnas}
    if os.path.exists(cache) and not getattr(args, 'rescan_ontarget', False):
        try:
            c = pd.read_csv(cache, sep='\t')
            if want <= set(c['grna'].astype(str)):
                print(f'  on-target: キャッシュを使用 ({len(c)} 箇所) — '
                      f'再走査は --rescan-ontarget')
                return c.where(pd.notna(c), None).to_dict('records'), op
        except Exception as e:
            print(f'  on-target: キャッシュを読めません({e})。再走査します')
    print(f'  on-target: gRNA {len(grnas)} 本 → {len(grnas)} 箇所を探索')
    sites = op.locate(grnas, fa, fai)
    pd.DataFrame(sites).to_csv(os.path.join(odir, 'ontarget_sites.tsv'),
                               sep='\t', index=False)
    return sites, op


def fig_ontarget(out, model, odir, figures, args, exclude, sites, op):
    bam_dir = args.bam_dir or os.path.join(out, 'alignments', model)
    bams = sorted(b for b in glob.glob(os.path.join(bam_dir, '*.bam'))
                  if not _excluded(os.path.basename(b).replace('.sorted.bam', ''),
                                   exclude))
    if not bams:
        print(f'  on-target: BAM が {bam_dir} に無いためスキップ')
        return
    per = {}
    for b in bams:
        n = os.path.basename(b).replace('.sorted.bam', '').replace('.bam', '')
        print(f'    BAM 走査: {n}')
        per[n], _ = op.collect(b, sites, args.flank)
    path = op.plot(sites, per, os.path.join(odir, 'f8_ontarget_pileup.png'),
                   args.flank, f'On-target read mapping — {model}')
    if path:
        hit = sum(1 for s in sites if s['chrom'])
        figures.append((os.path.basename(path),
                        f'gRNA {len(sites)} 本それぞれの on-target 部位({hit} 箇所を同定)'
                        'における BAM のリードマップ状況。上向き(青)が + 鎖、'
                        '下向き(橙)が − 鎖のカバレッジ、赤破線が推定切断点、'
                        '灰線は同じ窓に入る他 gRNA の切断点。'
                        '切断点を挟んで + 鎖が左・− 鎖が右に収束していれば'
                        '真の切断シグナル。縦軸は行(部位)ごとに共通で、'
                        'サンプル間の強度を直接比較できる(重複除去なしの生カバレッジ)。'
                        '※ は PAM が NGG と一致しない部位。'))


# ---------------------------------------------------------------- HTML
def write_index(report_root, per_model, thresholds=None):
    parts = ["""<!doctype html><html lang="ja"><meta charset="utf-8">
<title>CIRCLE-seq 250917 共通モデル解析</title>
<style>
:root{--fg:#1a1a1a;--mut:#666;--bd:#e3e3e3;--bg:#fff}
@media (prefers-color-scheme:dark){:root{--fg:#e8e8e8;--mut:#a0a0a0;--bd:#333;--bg:#141414}}
body{font-family:-apple-system,"Hiragino Sans",sans-serif;max-width:1040px;
margin:0 auto;padding:32px 20px;color:var(--fg);background:var(--bg);line-height:1.7}
.thr{border:1px solid var(--bd);border-left:4px solid #E45756;border-radius:6px;
padding:.7em 1em;margin:1.2em 0;font-size:.9rem}
.thr code{background:rgba(128,128,128,.14);padding:.1em .35em;border-radius:3px}
h1{font-size:1.5rem;border-bottom:2px solid var(--bd);padding-bottom:.4em}
h2{font-size:1.2rem;margin-top:2.4em;border-left:4px solid #4C78A8;padding-left:.5em}
figure{margin:1.6em 0;padding-bottom:1.2em;border-bottom:1px solid var(--bd)}
img{max-width:100%;border:1px solid var(--bd);border-radius:6px}
figcaption{font-size:.86rem;color:var(--mut);margin-top:.6em}
table{border-collapse:collapse;font-size:.86rem;margin:1em 0}
th,td{border:1px solid var(--bd);padding:4px 10px;text-align:right}
th:first-child,td:first-child{text-align:left}
</style><body><h1>CIRCLE-seq 250917 共通モデル解析</h1>"""]
    if thresholds:
        rows = ''.join(f'<li>{html.escape(k)}: <code>{html.escape(str(v))}</code></li>'
                       for k, v in thresholds.items())
        parts.append('<div class="thr"><b>判定基準</b>'
                     '<ul style="margin:.4em 0 0 1.1em;padding:0">' + rows + '</ul>'
                     '<div style="margin-top:.5em;color:var(--mut)">'
                     'ピークを有意と見なす条件。fold / pileup のしきい値は'
                     '実験由来の弱い背景ピークを落とすための任意設定で、'
                     '値を変えると下表の領域数と検出数 n/N が変わる。</div></div>')
    for model, (figs, summary) in per_model.items():
        parts.append(f'<h2>{html.escape(model)}</h2>')
        if summary is not None and len(summary):
            parts.append(summary.to_html(index=False, border=0))
        for fn, cap in figs:
            parts.append(f'<figure><img src="{model}/{fn}" alt="{html.escape(cap[:60])}">'
                         f'<figcaption>{html.escape(cap)}</figcaption></figure>')
    parts.append('</body></html>')
    p = os.path.join(report_root, 'index.html')
    with open(p, 'w') as fh:
        fh.write('\n'.join(parts))
    print(f'\n[done] {p}')
    return p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--outdir', default='out250917')
    ap.add_argument('--report', default=None, help='既定は <outdir>/report')
    ap.add_argument('--models', nargs='*', default=None)
    ap.add_argument('--max-points', type=int, default=400_000)
    ap.add_argument('-q', '--qvalue', type=float, default=0.01)
    ap.add_argument('--targets', default='data/targets_250917.tsv',
                    help='gRNA 配列を取る targets TSV')
    ap.add_argument('--grnas', nargs='*', default=[],
                    help='model=gRNAファイル で targets TSV を上書き')
    ap.add_argument('--genome', nargs='*', default=[],
                    help='model=genome.fa で refs/<asm>/genome.fa を上書き')
    ap.add_argument('--bam-dir', default=None,
                    help='既定は <outdir>/alignments/<model>')
    ap.add_argument('--flank', type=int, default=10000,
                    help='on-target 部位の前後 bp (既定 10000 = ±10kb)')
    ap.add_argument('--controls', nargs='*',
                    default=['*NTC*', '*ntc*', '*control*', '*Control*'],
                    help='gRNA を入れていない対照サンプル名のパターン')
    ap.add_argument('--rescan-ontarget', action='store_true',
                    help='on-target 座標のキャッシュを無視して再走査する')
    ap.add_argument('--no-ontarget', action='store_true')
    ap.add_argument('--min-fold', type=float, default=0.0,
                    help='fold enrichment の下限(例 10 で 10倍以上のみ採用)')
    ap.add_argument('--min-pileup', type=float, default=0.0,
                    help='pileup(重複除去後の断片数)の下限')
    ap.add_argument('--ot-window', type=int, default=1000,
                    help='ピークを on-target と見なす切断点からの距離 bp')
    ap.add_argument('--exclude', nargs='*', default=['Undetermined*'],
                    help='除外するサンプル名パターン (既定: Undetermined*)')
    a = ap.parse_args()

    out = a.outdir
    report_root = a.report or os.path.join(out, 'report')
    models = a.models or sorted(
        os.path.basename(d) for d in glob.glob(os.path.join(out, 'models', '*'))
        if os.path.isdir(d))
    if not models:
        sys.exit(f'モデルが見つかりません: {out}/models')

    per_model = {}
    for model in models:
        print(f'\n=== {model} ===')
        mdir = os.path.join(out, 'models', model)
        wdir = os.path.join(out, 'work', model)
        odir = os.path.join(report_root, model)
        os.makedirs(odir, exist_ok=True)
        figs = []
        fig_training(mdir, odir, figs)
        df = load_latent(mdir, wdir, a.max_points, a.exclude)
        if df is not None:
            fig_latent(df, odir, figs)
            fig_recon(df, odir, figs)
            fig_mismatch(df, odir, figs)
            del df
        fig_clusters(os.path.join(out, 'clusters', model), odir, figs, a.exclude)
        sites, op_mod = (None, None)
        if not a.no_ontarget:
            try:
                sites, op_mod = resolve_sites(out, model, odir, a)
            except Exception as e:
                print(f'  on-target 部位を同定できません: {e}')
        asm = 'mm10' if model.endswith('mm10') else 'hg38'
        sizes = load_chrom_sizes(os.path.join(wdir, 'combined_meta.tsv'),
                                 [f'refs/{asm}/genome.fa.fai'])
        summary = fig_peaks(os.path.join(out, 'parapeak', model), sizes,
                            odir, figs, a.qvalue, a.exclude, sites, a.ot_window,
                            a.controls, a.min_fold, a.min_pileup)
        if sites:
            try:
                fig_ontarget(out, model, odir, figs, a, a.exclude, sites, op_mod)
            except Exception as e:
                print(f'  on-target 図を生成できません: {e}')
        per_model[model] = (figs, summary)

    thr = {'q 値 (negative binomial)': f'< {a.qvalue}',
           'fold enrichment': (f'>= {a.min_fold:g}' if a.min_fold else '制限なし'),
           'pileup (重複除去後の断片数)': (f'>= {a.min_pileup:g}' if a.min_pileup else '制限なし'),
           'on-target 判定窓': f'切断点 ±{a.ot_window} bp',
           'on-target リード図の範囲': f'±{a.flank} bp',
           '対照サンプル': ' '.join(a.controls) if a.controls else '指定なし'}
    write_index(report_root, per_model, thr)


if __name__ == '__main__':
    main()
