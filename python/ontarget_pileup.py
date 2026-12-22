#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""gRNA ごとの on-target 部位を特定し、BAM のリードマップ状況を可視化する。

on-target 部位は gRNA 数に比例して配置される(gRNA 1本につき 1部位)。

使い方:
    python3 python/ontarget_pileup.py \
        --grnas data/hRHO.txt --genome refs/hg38/genome.fa \
        --bams out/alignments/binds122/*.sorted.bam \
        --out out/report/binds122
"""
import argparse, os, re, sys, glob
import numpy as np

DNA = re.compile(r'^[ACGTNacgtn]{15,30}$')


# ───────────────────────── gRNA 読み込み ─────────────────────────
def parse_grnas(path):
    """name<TAB>…<TAB>seq / seq のみ / cas-offinder conf のいずれにも対応。"""
    out, seen = [], set()
    for ln in open(path):
        ln = ln.strip()
        if not ln or ln.startswith('#') or ln.startswith('/'):
            continue
        toks = re.split(r'[\t ,]+', ln)
        cand = [t for t in toks if DNA.match(t)]
        if not cand:
            continue
        seq = max(cand, key=len).upper().strip('N')
        if len(seq) < 15 or set(seq) - set('ACGT'):
            continue
        nontok = [t for t in toks if not DNA.match(t) and not t.isdigit()]
        name = nontok[-1] if nontok else f'gRNA{len(out)+1}'
        if seq in seen:
            continue
        seen.add(seq)
        out.append((name, seq))
    return out


def rc(s):
    return s.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def pam_ok(p, pam='NGG'):
    m = {'N': 'ACGT', 'R': 'AG', 'Y': 'CT', 'V': 'ACG', 'G': 'G', 'A': 'A',
         'C': 'C', 'T': 'T'}
    return len(p) == len(pam) and all(c in m.get(q, 'ACGT') for q, c in zip(pam, p))


# ───────────────────────── 部位の特定 ─────────────────────────
def locate(grnas, fasta, fai=None, pam='NGG', main_only=True):
    """各 gRNA の完全一致部位(PAM 付き優先)をゲノム走査で求める。"""
    import pysam
    f = pysam.FastaFile(fasta, filepath_index=fai) if fai else pysam.FastaFile(fasta)
    chroms = list(f.references)
    if main_only:
        chroms = [c for c in chroms if '_' not in c and c not in ('chrEBV',)]
    # 19/20/21nt いずれでも当たるよう 5' を削る候補を用意
    cands = []
    for name, sp in grnas:
        vs = [sp]
        for L in (20, 19):
            if len(sp) > L:
                vs.append(sp[-L:])
        cands.append((name, sp, vs))
    hits = {name: [] for name, _ in grnas}
    # 全 gRNA x 両鎖を1本の正規表現にまとめ、染色体あたり1パスで走査する
    import re as _re
    lut = {}
    for name, sp, vs in cands:
        for vi, v in enumerate(vs):
            for strand, sq in (('+', v), ('-', rc(v))):
                lut.setdefault(sq, []).append((name, v, strand, vi))
    # pyahocorasick があれば単一オートマトンで走査(ゲノム全体で数十秒)
    try:
        import ahocorasick
        _A = ahocorasick.Automaton()
        for k in lut:
            _A.add_word(k, k)
        _A.make_automaton()
    except Exception:
        _A = None
    big = (None if _A is not None else
           _re.compile('|'.join(_re.escape(k) for k in sorted(lut, key=len, reverse=True))))
    for c in chroms:
        seq = f.fetch(c).upper()
        found = {}
        if _A is not None:
            for end, k in _A.iter(seq):
                found.setdefault(k, []).append(end - len(k) + 1)
        else:
            for m in big.finditer(seq):
                found.setdefault(m.group(0), []).append(m.start())
        for name, sp, vs in cands:
            if hits[name]:
                continue
            for v in vs:
                L = len(v)
                for strand, sq in (('+', v), ('-', rc(v))):
                    for i in found.get(sq, []):
                        # spacer 長が 19/20/21 と揺れるため PAM 位置を ±1 まで探す
                        best = None
                        for off in (0, 1, 2, 3, -1):
                            if strand == '+':
                                e = i + L + off
                                p = seq[e:e + len(pam)]
                                cut = e - 3
                            else:
                                st = i - off
                                p = rc(seq[st - len(pam):st]) if st >= len(pam) else ''
                                cut = st + 3
                            ok = pam_ok(p, pam)
                            if best is None or (ok and not best[1]):
                                best = (p, ok, cut, off)
                            if ok:
                                break
                        hits[name].append(dict(
                            grna=name, spacer=v, chrom=c, start=i, end=i + L,
                            strand=strand, pam=best[0], pam_ok=best[1],
                            cut=best[2], pam_offset=best[3]))
                if hits[name]:
                    break
    rows = []
    for name, sp in grnas:
        h = hits[name]
        if not h:
            rows.append(dict(grna=name, spacer=sp, chrom=None, start=None,
                             end=None, strand=None, pam=None, pam_ok=False,
                             cut=None, pam_offset=0, n_sites=0))
            continue
        h.sort(key=lambda d: (not d['pam_ok'],))   # PAM 一致を優先
        b = dict(h[0]); b['n_sites'] = len(h)
        rows.append(b)
    return rows


# ───────────────────────── BAM からリード収集 ─────────────────────────
def collect(bam, sites, flank):
    """各部位の窓内のリードを集める。index があれば fetch、無ければ1パス走査。"""
    import pysam
    wins = {}
    for k, s in enumerate(sites):
        if s['chrom'] is None:
            continue
        wins.setdefault(s['chrom'], []).append(
            (max(0, s['cut'] - flank), s['cut'] + flank, k))
    W = 2 * flank + 1
    res = {k: dict(n=0, cov_p=np.zeros(W, np.int32), cov_m=np.zeros(W, np.int32),
                   cut_p=np.zeros(W, np.int32), cut_m=np.zeros(W, np.int32))
           for k in range(len(sites))}
    af = pysam.AlignmentFile(bam, 'rb')
    indexed = False
    try:
        # ヘッダに @HD が複数あると to_dict() が落ちるのでテキストから読む
        so = ''
        for ln in str(af.text or '').split('\n'):
            if ln.startswith('@HD'):
                for f in ln.split('\t'):
                    if f.startswith('SO:'):
                        so = f[3:].strip()
                if so:
                    break
        indexed = bool(af.has_index()) and so == 'coordinate'
    except Exception:
        try:
            indexed = bool(af.has_index())
        except Exception:
            indexed = False

    def take(r):
        if r.is_unmapped or r.reference_name not in wins:
            return
        for lo, hi, k in wins[r.reference_name]:
            if r.reference_start < hi and r.reference_end > lo:
                d = res[k]
                d['n'] += 1
                rev = r.is_reverse
                a = max(r.reference_start, lo) - lo
                b = min(r.reference_end, hi) - lo
                if b > a:
                    (d['cov_m'] if rev else d['cov_p'])[a:b] += 1
                # 切断点候補 = リードの 5' 末端
                e = (r.reference_end - 1) if rev else r.reference_start
                if lo <= e < hi:
                    (d['cut_m'] if rev else d['cut_p'])[e - lo] += 1

    if indexed:
        for ch, ws in wins.items():
            for lo, hi, k in ws:
                try:
                    for r in af.fetch(ch, lo, hi):
                        take(r)
                except ValueError:
                    pass
    else:
        for r in af.fetch(until_eof=True):
            take(r)
    total = af.mapped if indexed else None
    af.close()
    return res, total


# ───────────────────────── 作図 ─────────────────────────
def plot(sites, per_sample, outpath, flank, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    names = list(per_sample)
    used = [k for k, s in enumerate(sites) if s['chrom'] is not None]
    if not used or not names:
        return None
    nr, nc = len(used), len(names)
    fig, axes = plt.subplots(nr, nc, figsize=(3.0 * nc, 1.6 * nr),
                             squeeze=False, sharex=True)
    # 窓が広いと1bp刻みでは描画が潰れるので ~600 点になるようビニング
    bs = max(1, (2 * flank + 1) // 600)
    W = 2 * flank + 1
    nb = W // bs
    def binned(v):
        return (v[:nb * bs].reshape(nb, bs).mean(axis=1)
                if bs > 1 else v[:nb].astype(float))
    x = (np.arange(nb) * bs) - flank + bs / 2.0
    unit, div = ('kb', 1000.0) if flank >= 2000 else ('bp', 1.0)
    x = x / div
    for ri, k in enumerate(used):
        st = sites[k]
        bp_ = {n: binned(per_sample[n][k]['cov_p']) for n in names}
        bm_ = {n: binned(per_sample[n][k]['cov_m']) for n in names}
        vmax = float(max(1.0, max(max(bp_[n].max(), bm_[n].max())
                                  for n in names)))
        # 同一窓内にある他 gRNA の切断点
        others = [((sites[j]['cut'] - st['cut']) / div, sites[j]['grna'])
                  for j in used if j != k and sites[j]['chrom'] == st['chrom']
                  and abs(sites[j]['cut'] - st['cut']) <= flank]
        for ci, n in enumerate(names):
            ax = axes[ri][ci]
            d = per_sample[n][k]
            ax.fill_between(x, bp_[n], 0, color='#4C78A8', alpha=.85, lw=0,
                            step='mid',
                            label='+ strand' if (ri == 0 and ci == 0) else None)
            ax.fill_between(x, -bm_[n], 0, color='#F58518', alpha=.85, lw=0,
                            step='mid',
                            label='- strand' if (ri == 0 and ci == 0) else None)
            for off, _ in others:
                ax.axvline(off, color='#C8CDD4', lw=.7, zorder=0)
            ax.axvline(0, color='#E45756', lw=1.0, ls='--')
            ax.axhline(0, color='#888', lw=.5)
            ax.set_xlim(-flank / div, flank / div)
            ax.set_ylim(-vmax * 1.12, vmax * 1.12)
            ax.set_yticks([-vmax, 0, vmax])
            lab = (f'{vmax:,.0f}' if vmax >= 10 else f'{vmax:.2g}')
            ax.set_yticklabels([lab, '0', lab], fontsize=6)
            ax.tick_params(labelsize=6.5)
            ax.text(.02, .95, f'n={d["n"]:,}', transform=ax.transAxes,
                    fontsize=6.5, color='#444', va='top')
            if ri == 0:
                ax.set_title(n, fontsize=8)
            if ci == 0:
                lab = f"{st['grna']}\n{st['chrom']}:{st['cut']:,} ({st['strand']})"
                if not st['pam_ok']:
                    lab += f"\nPAM={st['pam']} ※"
                ax.set_ylabel(lab, fontsize=6.5, rotation=0, ha='right',
                              va='center', labelpad=34)
    for ax in axes[-1]:
        ax.set_xlabel(f'distance from cut site ({unit}) — {bs} bp/bin', fontsize=7)
    h, l = axes[0][0].get_legend_handles_labels()
    if h:
        fig.legend(h, l, loc='upper right', fontsize=7, ncol=2,
                   bbox_to_anchor=(.995, .995))
    fig.suptitle(title, fontsize=11, x=.5, y=.997)
    fig.tight_layout(rect=(0, 0, 1, .975))
    fig.savefig(outpath, dpi=130)
    plt.close(fig)
    return outpath


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--grnas', required=True)
    ap.add_argument('--genome', required=True)
    ap.add_argument('--fai', default=None)
    ap.add_argument('--bams', nargs='+', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--flank', type=int, default=10000,
                    help='on-target 部位の前後 bp (既定 10000 = ±10kb)')
    ap.add_argument('--pam', default='NGG')
    ap.add_argument('--title', default='On-target read mapping')
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    gr = parse_grnas(a.grnas)
    print(f'gRNA {len(gr)} 本 → on-target 部位を {len(gr)} 箇所探索')
    sites = locate(gr, a.genome, a.fai, a.pam)
    import pandas as pd
    pd.DataFrame(sites).to_csv(os.path.join(a.out, 'ontarget_sites.tsv'),
                               sep='\t', index=False)
    for s in sites:
        if s['chrom']:
            print(f"  {s['grna']:<10} {s['chrom']}:{s['cut']:,} {s['strand']} "
                  f"PAM={s['pam']}{'' if s['pam_ok'] else ' (NGG不一致)'} "
                  f"完全一致={s['n_sites']}箇所")
        else:
            print(f"  {s['grna']:<10} 一致なし")

    per = {}
    for b in a.bams:
        n = os.path.basename(b).replace('.sorted.bam', '').replace('.bam', '')
        print(f'  BAM 走査: {n}')
        per[n], _ = collect(b, sites, a.flank)
    p = plot(sites, per, os.path.join(a.out, 'f8_ontarget_pileup.png'),
             a.flank, a.title)
    print(f'[done] {p}')


if __name__ == '__main__':
    main()
