#!/usr/bin/env python3
"""
make_ae_input.py  -  CIRCLE-seq / GUIDE-seq AE入力データ生成スクリプト

仕様書 v1.0 準拠 (入力ベクトル 404次元)

Usage:
    python make_ae_input.py \\
        -i  input.namesorted.bam \\
        -g  /path/to/genome_fasta_dir \\
        --cas-offinder  offinder_results.txt \\
        --grna  GAGTCCGAGCAGAAGAAGAA \\
        --protocol circleseq \\
        -o  output/prefix

出力:
    {output}_meta.tsv      : リードID・染色体位置・Cas-offinder注釈 (N行)
    {output}_features.npy  : float32配列 shape=(N, 404)  (AE入力)
    両ファイルの行は idx 列で対応する。

生データ格納形式 (仕様書 v1.2, 406次元):
    [  0:100] r1_outer      R1外側25bp one-hot
    [100:200] r1_inner      R1切断位置側25bp one-hot
    [200:300] r2_inner      R2切断位置側25bp one-hot
    [300:400] r2_outer      R2外側25bp one-hot
    [400    ] chrom_number  染色体番号整数 (chr1=1 .. chr22=22, chrX=23, 未知=0)
    [401    ] gap_norm      ギャップ長正規化 (−250〜+250 → 0〜1)
    [402    ] gc_content    GC含量 midpoint±250bp窓 (0〜1)
    [403    ] grna_mm_norm  gRNAミスマッチ/gRNA長 (0〜1)
    [404    ] protocol      CIRCLE-seq=0.0, GUIDE-seq=1.0
    [405    ] position      midpoint 生整数値 (bp, float32格納)

AE入力形式 (train_ae.py が変換, 428次元):
    [  0:400] DNA one-hot  (そのまま)
    [400:423] chrom_onehot (chrom_number → 23次元 one-hot に展開)
    [423    ] gap_norm
    [424    ] gc_content
    [425    ] grna_mm_norm
    [426    ] protocol
    [427    ] scaled_pos   (position / chrom_length → 0〜1 に正規化)
"""

import argparse
import bisect
import gzip
import json
import logging
import os
import re
import sys
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import pysam

# ─────────────────────────────────────────────────────────────────────────────
# 定数
# ─────────────────────────────────────────────────────────────────────────────
INNER_BP    = 25        # 切断位置側の配列長 (bp)
OUTER_BP    = 25        # 外側の配列長 (bp)
GAP_MIN     = -250      # 受け入れるギャップ下限 (bp, 負=オーバーラップ)
GAP_MAX     =  250      # 受け入れるギャップ上限 (bp)
GC_HALF_WIN =  250      # GC計算ウィンドウの半径 (bp)

# 使用する染色体: chr1-22 + chrX
# chrY (pseudoautosomal region) と chrM (高コピー数) は除外
# 格納形式では1本の整数で表現; AE入力時に one-hot 23次元に展開する
CHROM_LIST   = [f'chr{i}' for i in range(1, 23)] + ['chrX']  # 23 chroms
CHROM_NUMBER = {c: i + 1 for i, c in enumerate(CHROM_LIST)}  # chr1→1 .. chrX→23
CHROM_DIM    = len(CHROM_LIST)                                # = 23 (AE入力時の次元)

# 除外染色体パターン (フィルタリング用)
_EXCLUDE_CHROM_RE = re.compile(r'^(chr(Y|M|MT)|M|MT)$', re.IGNORECASE)

# ベクトル次元数
#   格納形式: DNA one-hot (400) + chrom_number (1) + scalars (5) = 406
#   AE入力 : DNA one-hot (400) + chrom one-hot (23) + scalars (5) = 428
SEQ_DIM          = (INNER_BP + OUTER_BP) * 2 * 4   # = 400
STORED_SCALAR_DIM = 6   # chrom_number + gap_norm + gc + grna_mm + protocol + position
FEATURE_DIM      = SEQ_DIM + STORED_SCALAR_DIM      # = 406  (格納次元)
AE_INPUT_DIM     = SEQ_DIM + CHROM_DIM + 5          # = 428  (AE入力次元)

_ONEHOT = {
    'A': np.array([1, 0, 0, 0], dtype=np.float32),
    'C': np.array([0, 1, 0, 0], dtype=np.float32),
    'G': np.array([0, 0, 1, 0], dtype=np.float32),
    'T': np.array([0, 0, 0, 1], dtype=np.float32),
}
_ZERO4 = np.zeros(4, dtype=np.float32)


# ─────────────────────────────────────────────────────────────────────────────
# 引数パーサ
# ─────────────────────────────────────────────────────────────────────────────
def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description='CIRCLE-seq/GUIDE-seq Autoencoder入力データ生成',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument('-i', '--bam',         required=True,
                   help='Name-sorted BAMファイル')
    p.add_argument('-g', '--genome-dir',  required=True,
                   help='ゲノムFASTAファイルのディレクトリ')
    p.add_argument('--cas-offinder',      required=False, default=None,
                   help='Cas-offinder出力ファイル (任意; 未指定なら cas_flag=na)')
    p.add_argument('--grna',              required=True,
                   help='gRNA配列(PAMなし)。多重編集は区切りで複数、またはファイルパス可。'
                        ' ファイルは配列(A/C/G/T 15-30bp)を自動抽出(名前/説明の列は無視)。'
                        ' 各リードは最一致gRNAで採点')
    p.add_argument('--protocol',
                   choices=['circleseq', 'guideseq'], default='circleseq',
                   help='プロトコル種別')
    p.add_argument('--dsODN', '--odn', default='auto', metavar='SEQ',
                   help='GUIDE-seq dsODN 配列。"auto" で BAM から自動検出。'
                        'circleseq では無視される。'
                        '例: TTAATTGAGTTGTCATATGTTAATAACGGT')
    p.add_argument('--skip-groups', type=int, default=0,
                   help='先頭から N グループをスキップ(分割実行用)')
    p.add_argument('--max-groups', type=int, default=0,
                   help='処理するグループ数の上限(0=無制限, 分割実行用)')
    p.add_argument('-o', '--output',      required=True,
                   help='出力プレフィックス (_meta.tsv / _features.npy を生成)')
    p.add_argument('--min-mapq',  type=int, default=20,
                   help='許容する最小マッピングクオリティ')
    p.add_argument('--blacklist', nargs='+', metavar='BED',
                   help='ブラックリストBEDファイル (.bed または .bed.gz)。複数指定可。')
    p.add_argument('--cas-margin', type=int, default=50,
                   help='Cas-offinder近傍判定のマージン (bp)')
    p.add_argument('--ot-method', choices=['auto', 'builtin', 'external', 'none'],
                   default='auto',
                   help='off-target注釈: auto(=--cas-offinder指定時external, 既定builtin)/builtin/external/none')
    p.add_argument('--pam', default=None,
                   help='PAM配列(IUPAC可)。builtin注釈で使用。未指定は--enzymeから既定、無ければNGG')
    p.add_argument('--enzyme', default=None,
                   help='酵素名(例SpCas9/Cas12a)。PAM既定の解決に使用。モデル名を渡しても可(トークン照合)')
    p.add_argument('--pam-side', choices=['3prime', '5prime'], default=None,
                   help='PAM位置。未指定は酵素既定(SpCas9=3prime, Cas12a=5prime)')
    p.add_argument('--ot-margin', type=int, default=50,
                   help='builtin off-target 走査の near 窓 (bp)')
    p.add_argument('--ot-max-mm', type=int, default=6,
                   help='builtin で有効 off-target サイトとみなす最大ミスマッチ数')
    p.add_argument('--gap-max', type=int, default=GAP_MAX,
                   help='受け入れるギャップの最大絶対値 (bp); フィルタ範囲 ±gap_max')
    p.add_argument('--params-file',
                   help='実行パラメータを書き出す JSON ファイルパス'
                        '(省略時は --output と同じディレクトリに _params.json を生成)')
    p.add_argument('--verbose', action='store_true',
                   help='デバッグログを表示')
    return p.parse_args()


def setup_logger(verbose: bool = False) -> logging.Logger:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format='%(asctime)s %(levelname)s  %(message)s',
        datefmt='%H:%M:%S',
    )
    return logging.getLogger(__name__)


# ─────────────────────────────────────────────────────────────────────────────
# 配列ユーティリティ
# ─────────────────────────────────────────────────────────────────────────────
def seq_to_onehot(seq: str, length: int) -> np.ndarray:
    """
    塩基配列を固定長 one-hot ベクトルに変換。
    length に満たない場合は 3' 側を N (=[0,0,0,0]) で埋める。
    """
    seq = (seq or '').upper()[:length].ljust(length, 'N')
    return np.concatenate([_ONEHOT.get(b, _ZERO4) for b in seq])


def revcomp(seq: str) -> str:
    return seq.upper().translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def calc_min_mismatch(reconstructed: str, grna: str) -> int:
    """
    再構築配列 (R2_RC + gap + R1) に対してスライディングウィンドウで
    gRNA との最小ミスマッチ数を計算 (順鎖・逆鎖両方を探索)。
    """
    grna = grna.upper()
    n = len(grna)
    if not reconstructed or len(reconstructed) < n:
        return n
    rc = revcomp(reconstructed)
    best = n
    for strand_seq in (reconstructed, rc):
        for i in range(len(strand_seq) - n + 1):
            mm = sum(a != b for a, b in zip(strand_seq[i:i + n], grna))
            if mm < best:
                best = mm
            if best == 0:
                return 0
    return best


def calc_min_mismatch_multi(reconstructed: str, grnas) -> tuple:
    """複数 gRNA のうち最も一致する gRNA を選び (ミスマッチ数, その gRNA長) を返す。
    各 gRNA を長さで正規化して比較し、最小正規化ミスマッチの gRNA を採用する
    (多重編集サンプル: 各リードは由来 gRNA で採点される)。"""
    best = None  # (norm, mm, glen)
    for g in grnas:
        g = (g or '').upper()
        if not g:
            continue
        m = calc_min_mismatch(reconstructed, g)
        norm = m / len(g)
        if best is None or norm < best[0]:
            best = (norm, m, len(g))
    if best is None:
        return 0, 1
    return best[1], best[2]


def load_grnas(spec: str) -> list:
    """gRNA 指定を解釈する。
    - 既存ファイルパスなら中身から DNA スペーサー (A/C/G/T 15-30bp) を抽出。
      名前/説明/配列が混在する表形式(例: 'RHO-2  CDS exon1  CCGAAG...')でも配列列だけ拾う。
    - そうでなければ区切り(カンマ/セミコロン/縦棒/空白)で分割した配列列とみなす。
    重複は順序保持で除去。"""
    import os, re
    toks = []
    if os.path.isfile(spec):
        with open(spec) as fh:
            text = fh.read()
        for tok in re.split(r'[^A-Za-z]+', text):
            if re.fullmatch(r'[ACGTacgt]{15,30}', tok):
                toks.append(tok.upper())
    else:
        toks = [g for g in re.split(r'[,;|\s]+', spec.upper()) if g]
    seen = set(); out = []
    for t in toks:
        if t and t not in seen:
            seen.add(t); out.append(t)
    return out


# ───── builtin off-target 注釈 (外部 Cas-OFFinder 非依存) ─────────────────
_IUPAC = {'A':'A','C':'C','G':'G','T':'T','R':'[AG]','Y':'[CT]','S':'[GC]','W':'[AT]',
          'K':'[GT]','M':'[AC]','B':'[CGT]','D':'[AGT]','H':'[ACT]','V':'[ACG]','N':'[ACGT]'}
# 酵素 → (PAM, side)。side: 3prime=プロトスペーサーの3'側にPAM(SpCas9), 5prime=5'側(Cas12a)
ENZYME_PAM = {
    'SPCAS9':('NGG','3prime'), 'WT-SPCAS9':('NGG','3prime'), 'CAS9':('NGG','3prime'),
    'SPCAS9-NG':('NG','3prime'), 'SPCAS9-VQR':('NGA','3prime'), 'SPCAS9-VRER':('NGCG','3prime'),
    'SACAS9':('NNGRRT','3prime'),
    'CAS12A':('TTTV','5prime'), 'CPF1':('TTTV','5prime'),
    'ASCAS12A':('TTTV','5prime'), 'LBCAS12A':('TTTV','5prime'),
}


def pam_to_regex(pam: str):
    import re as _re
    return _re.compile('(?=' + ''.join(_IUPAC.get(b, b) for b in pam.upper()) + ')')


def resolve_pam(pam_cli, pam_side_cli, enzyme):
    """PAM と side を決定。優先: --pam/--pam-side > 酵素名(モデル名可)の既定 > NGG/3prime。"""
    pam, side = None, '3prime'
    if enzyme:
        e = enzyme.upper()
        for key, (pp, ss) in ENZYME_PAM.items():
            if key in e:
                pam, side = pp, ss; break
    if pam_cli:      pam = pam_cli.upper()
    if pam_side_cli: side = pam_side_cli
    if not pam:      pam = 'NGG'
    return pam, side


def build_ot_scanner(grnas, pam, side, max_mm, margin):
    by_len = {}
    for g in grnas:
        by_len.setdefault(len(g), []).append(g.upper())
    return {'pam_re': pam_to_regex(pam), 'plen': len(pam), 'side': side,
            'max_mm': int(max_mm), 'margin': int(margin), 'by_len': by_len,
            'maxlen': (max(by_len) if by_len else 20), 'pam': pam.upper()}


def _hamming(a, b):
    return sum(x != y for x, y in zip(a, b))


def ot_scan_site(scanner, genome, chrom, cut_r1, cut_r2):
    """切断部位周辺のゲノム配列を走査し、PAM隣接プロトスペーサーの最小ミスマッチと
    サイト判定(in/near/out/na)を返す。外部 Cas-OFFinder 不要。"""
    gl = scanner['maxlen']; margin = scanner['margin']; side = scanner['side']; plen = scanner['plen']
    lo = min(cut_r1, cut_r2); hi = max(cut_r1, cut_r2)
    inner_lo, inner_hi = lo - gl, hi + gl
    outer_lo = max(0, inner_lo - margin); outer_hi = inner_hi + margin
    try:
        seq = genome.fetch(chrom, outer_lo, outer_hi)
    except Exception:
        return None, 'na'
    if not seq:
        return None, 'na'
    seq = seq.upper()
    pam_re = scanner['pam_re']; by_len = scanner['by_len']
    best_in = best_near = None
    for strand, ss in (('+', seq), ('-', revcomp(seq))):
        for m in pam_re.finditer(ss):
            pos = m.start()
            for L, gg in by_len.items():
                if side == '3prime':
                    ps, pe = pos - L, pos
                else:
                    ps = pos + plen; pe = ps + L
                if ps < 0 or pe > len(ss):
                    continue
                proto = ss[ps:pe]
                mm = min(_hamming(proto, g) for g in gg)
                center = (ps + pe) // 2
                gpos = (outer_lo + center) if strand == '+' else (outer_hi - center)
                if inner_lo <= gpos <= inner_hi:
                    best_in = mm if best_in is None else min(best_in, mm)
                else:
                    best_near = mm if best_near is None else min(best_near, mm)
    cap = scanner['max_mm']
    if best_in is not None and best_in <= cap:
        return best_in, 'in'
    if best_near is not None and best_near <= cap:
        return best_near, 'near'
    cands = [x for x in (best_in, best_near) if x is not None]
    return (min(cands) if cands else None), 'out'


def calc_gc(seq: str) -> float:
    """有効塩基 (ACGT) のうち GC の割合。有効塩基が 10 未満は 0.5 (neutral)。"""
    valid = [b for b in seq.upper() if b in 'ACGT']
    if len(valid) < 10:
        return 0.5
    return sum(b in 'GC' for b in valid) / len(valid)


def chrom_to_number(chrom: str) -> float:
    """
    染色体名を格納用整数に変換 (chr1=1 .. chr22=22, chrX=23, 未知=0)。
    float32 として格納するため float を返す。
    """
    return float(CHROM_NUMBER.get(chrom, 0))


# ─────────────────────────────────────────────────────────────────────────────
# dsODN 自動検出 (GUIDE-seq 用)
# ─────────────────────────────────────────────────────────────────────────────

# プローブ・最終配列の最低エントロピー閾値 (bits)
# CCCCCCCC=0.0, CACACACAC≈1.0, 均一ACGT=2.0
# 1.0 未満は 2 種類以下の塩基が支配的 → 単純繰り返しとみなす
_MIN_PROBE_ENTROPY = 1.0


def _base_entropy(seq: str) -> float:
    """塩基組成の Shannon エントロピーを返す (0〜2 bits)。

    有効塩基 (ACGT) のみを対象とする。有効塩基が 0 の場合は 0.0 を返す。
    """
    counts = {'A': 0, 'C': 0, 'G': 0, 'T': 0}
    for b in seq.upper():
        if b in counts:
            counts[b] += 1
    total = sum(counts.values())
    if total == 0:
        return 0.0
    h = 0.0
    for c in counts.values():
        if c > 0:
            p = c / total
            h -= p * np.log2(p)
    return h


def estimate_dsODN(bam_path: str, **kwargs) -> 'types.SimpleNamespace':
    """BAMファイルをサンプリングして dsODN 配列を自動推定する。

    手順:
      1. ブラックリスト領域を除外しながらリードをサンプリングし、
         長さ probe_size のプローブ頻度を集計する。
      2. 各候補プローブの塩基組成エントロピーを計算し、閾値以上の
         候補のうち最頻のものを選択する (単純繰り返し配列を排除)。
      3. 選択されたプローブで始まるリードで位置ごとの塩基カウントを集計し、
         位置エントロピーが急増する点を dsODN 末端として長さを決定する。
      4. 最頻塩基で配列を再構築し、配列エントロピーを検証する。

    Returns
    -------
    SimpleNamespace with:
        sequence      (str)   : 推定 dsODN 配列
        length        (int)   : 推定長 (bp)
        probe_entropy (float) : プローブ配列の塩基組成エントロピー (bits)
        seq_entropy   (float) : 最終推定配列の塩基組成エントロピー (bits)
        pos_entropy   (list)  : 位置ごとのエントロピー値
    """
    import types as _types

    probe_size = kwargs.get('probe_size', 8)
    test_size  = kwargs.get('limit', 100_000)
    span       = kwargs.get('maxlength', 50)
    logger     = kwargs.get('logger') or logging.getLogger(__name__)
    blacklist: Optional[BlacklistChecker] = kwargs.get('blacklist', None)

    counts = np.zeros((4, span), dtype=np.int32)
    b2n = {'A': 0, 'C': 1, 'G': 2, 'T': 3}

    def _is_bl(read) -> bool:
        if blacklist is None or read.is_unmapped:
            return False
        return blacklist.is_blacklisted(
            read.reference_name, read.reference_start, read.reference_end
        )

    # ── Pass 1: プローブ候補を収集し、塩基組成エントロピーでフィルタ ─────────
    probes: Dict[str, int] = {}
    logger.info(f'dsODN プローブ探索中: {bam_path}')
    with pysam.AlignmentFile(bam_path, 'rb') as bam:
        n = 0
        for read in bam:
            if _is_bl(read):
                continue
            seq = read.query_sequence
            if not seq or len(seq) < probe_size:
                continue
            p = seq[:probe_size].upper()
            probes[p] = probes.get(p, 0) + 1
            n += 1
            if n >= 10_000:
                break
    if not probes:
        raise RuntimeError('dsODN 自動検出に失敗しました: リードが少なすぎます')

    # 頻度順に並べ、エントロピー閾値を満たす最初の候補を採用
    sorted_probes = sorted(probes.items(), key=lambda x: x[1], reverse=True)
    estimated_probe = None
    for probe_seq, cnt in sorted_probes:
        h = _base_entropy(probe_seq)
        if h >= _MIN_PROBE_ENTROPY:
            estimated_probe = probe_seq
            logger.info(
                f'プローブ決定: {probe_seq}  '
                f'(count={cnt}, entropy={h:.2f} bits)'
            )
            break

    if estimated_probe is None:
        # すべての候補が低エントロピー → 最高エントロピーの候補にフォールバック
        estimated_probe = max(probes.keys(), key=_base_entropy)
        h = _base_entropy(estimated_probe)
        logger.warning(
            f'エントロピー閾値 ({_MIN_PROBE_ENTROPY:.1f} bits) を満たすプローブなし。'
            f'最高エントロピー候補を使用: {estimated_probe} (entropy={h:.2f} bits)'
        )
    probe_entropy = _base_entropy(estimated_probe)

    # ── Pass 2: プローブ始まりのリードで位置ごとの塩基カウントを集計 ─────────
    logger.info('dsODN 長推定中...')
    with pysam.AlignmentFile(bam_path, 'rb') as bam:
        n = 0
        for read in bam:
            if _is_bl(read):
                continue
            seq = read.query_sequence
            if not seq:
                continue
            seq = seq.upper()
            if not seq.startswith(estimated_probe):
                continue
            for i in range(probe_size, min(len(seq), span)):
                j = b2n.get(seq[i], -1)
                if j >= 0:
                    counts[j, i] += 1
            n += 1
            if n >= test_size:
                break

    # ── 位置エントロピーを計算 ───────────────────────────────────────────────
    n_nucs = np.sum(counts, axis=0)
    n_nucs[n_nucs == 0] = 1
    ratio    = counts / n_nucs
    pos_entropy = np.zeros(span)
    for i in range(probe_size, span - 1):
        if counts[:, i].min() == 0:
            pos_entropy[i] = 0.0
        else:
            p = ratio[:, i]
            pos_entropy[i] = float(np.sum(-p * np.log2(p)))

    # ── 位置エントロピーの急増点を dsODN 末端と判定 ──────────────────────────
    diff = pos_entropy[1:span] - pos_entropy[:span - 1]
    estimated_length = int(np.argmax(diff)) + 1   # fallback
    dmax = 0.0
    for i in range(probe_size, span - 1):
        if pos_entropy[i + 1] > 0.75 and diff[i] > dmax:
            dmax = diff[i]
            estimated_length = i + 1

    # ── 最頻塩基で配列を再構築し、塩基組成エントロピーを検証 ─────────────────
    sequence = estimated_probe
    for i in range(len(sequence), estimated_length):
        sequence += 'ACGT'[int(np.argmax(counts[:, i]))]

    seq_entropy = _base_entropy(sequence)
    logger.info(
        f'dsODN 推定結果: {sequence}  '
        f'(length={estimated_length}, entropy={seq_entropy:.2f} bits)'
    )
    if seq_entropy < _MIN_PROBE_ENTROPY:
        logger.warning(
            f'推定 dsODN の塩基組成エントロピーが低い ({seq_entropy:.2f} bits)。'
            f'単純繰り返し配列の可能性があります。--dsODN で手動指定を検討してください。'
        )

    return _types.SimpleNamespace(
        sequence=sequence,
        length=int(estimated_length),
        probe_entropy=probe_entropy,
        seq_entropy=seq_entropy,
        pos_entropy=pos_entropy.astype(float).tolist(),
    )


def _group_has_dsODN(reads: list, oligo: str, oligo_r: str) -> bool:
    """グループ内のいずれかのリードが dsODN (または逆相補) を含むか確認する。"""
    for read in reads:
        seq = read.query_sequence or ''
        if oligo in seq or oligo_r in seq:
            return True
    return False


# ─────────────────────────────────────────────────────────────────────────────
# ブラックリスト
# ─────────────────────────────────────────────────────────────────────────────
class BlacklistChecker:
    """
    gzip圧縮（または非圧縮）BED ファイルによるブラックリスト判定。

    複数ファイルを受け付け、染色体ごとに区間リストをソート済みで保持し、
    bisect で高速検索する。
    """

    def __init__(self, filepaths, logger: logging.Logger):
        """
        filepaths : str または str のリスト (BED / BED.gz)
        """
        self._starts: Dict[str, List[int]] = {}
        self._ends:   Dict[str, List[int]] = {}
        if isinstance(filepaths, str):
            filepaths = [filepaths]
        raw: Dict[str, List[Tuple[int, int]]] = {}
        for filepath in filepaths:
            self._load(filepath, logger, raw)
        for chrom, regions in raw.items():
            regions.sort()
            self._starts[chrom] = [r[0] for r in regions]
            self._ends[chrom]   = [r[1] for r in regions]

    def _load(self, filepath: str, logger: logging.Logger,
              raw: Dict[str, List[Tuple[int, int]]]):
        opener = gzip.open if filepath.endswith('.gz') else open
        n = 0
        with opener(filepath, 'rt') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith(('#', 'track', 'browser')):
                    continue
                cols = line.split('\t')
                if len(cols) < 3:
                    continue
                try:
                    raw.setdefault(cols[0], []).append(
                        (int(cols[1]), int(cols[2]))
                    )
                    n += 1
                except ValueError:
                    continue
        logger.info(f'ブラックリスト: {filepath}  {n} 領域')

    def is_blacklisted(self, chrom: str, start: int, end: int) -> bool:
        """区間 [start, end) がブラックリスト領域と重複するか判定。"""
        starts = self._starts.get(chrom)
        if starts is None:
            return False
        ends = self._ends[chrom]
        # bl_start < end を満たす領域の上限インデックスを取得
        hi = bisect.bisect_left(starts, end)
        # 後ろから走査して bl_end > start なら重複
        for i in range(hi - 1, -1, -1):
            if ends[i] > start:
                return True
        return False


# ─────────────────────────────────────────────────────────────────────────────
# ゲノム FASTA ローダー
# ─────────────────────────────────────────────────────────────────────────────
class GenomeLoader:
    """
    ディレクトリ内の FASTA ファイルを自動検出してロードする。
    複数ファイルがある場合は最大サイズを優先する (combined genome)。
    .fai インデックスが存在しない場合は自動生成する。
    """

    def __init__(self, genome_dir: str, logger: logging.Logger):
        self._logger = logger
        self._fasta: Optional[pysam.FastaFile] = None
        self._open(genome_dir)

    def _open(self, genome_dir: str):
        exts = ('.fa', '.fasta', '.fa.gz', '.fasta.gz')
        candidates = sorted(
            [os.path.join(genome_dir, f)
             for f in os.listdir(genome_dir)
             if f.lower().endswith(exts)],
            key=os.path.getsize, reverse=True,
        )
        if not candidates:
            raise FileNotFoundError(f'FASTA ファイルが見つかりません: {genome_dir}')

        for fpath in candidates:
            if not os.path.exists(fpath + '.fai'):
                self._logger.info(f'インデックス作成中: {fpath}')
                pysam.faidx(fpath)
            try:
                fa = pysam.FastaFile(fpath)
                self._logger.info(
                    f'ゲノム読み込み完了: {fpath} '
                    f'({len(fa.references)} sequences)'
                )
                self._fasta = fa
                return
            except Exception as e:
                self._logger.warning(f'開けません {fpath}: {e}')

        raise RuntimeError(f'有効な FASTA が見つかりません: {genome_dir}')

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """
        境界クリッピング付きの安全な配列取得。
        染色体が未登録の場合や範囲外は N を返す。
        """
        start = max(0, start)
        try:
            ref_len = self._fasta.get_reference_length(chrom)
        except (KeyError, ValueError):
            return 'N' * max(0, end - start)
        end = min(end, ref_len)
        if start >= end:
            return ''
        return self._fasta.fetch(chrom, start, end).upper()

    def chrom_length(self, chrom: str) -> int:
        """染色体長を返す。未登録の場合は 0。"""
        try:
            return self._fasta.get_reference_length(chrom)
        except (KeyError, ValueError):
            return 0

    def close(self):
        if self._fasta:
            self._fasta.close()


# ─────────────────────────────────────────────────────────────────────────────
# Cas-offinder ローダー
# ─────────────────────────────────────────────────────────────────────────────
_CHROM_RE = re.compile(r'^chr([0-9]+|[XYM]|MT)$', re.IGNORECASE)


def _detect_cas_offinder_columns(
    cols: List[str],
) -> Optional[Tuple[int, int, int, int]]:
    """
    タブ区切り行から (chrom_idx, pos_idx, strand_idx, mm_idx) を自動検出する。

    染色体名列 (chr1 / chr2 / chrX 等) を探し、その後続列に
    position (int), strand (+/-), mismatches (int) が続くか確認する。

    対応フォーマット例:
      6列: crRNA  OT_seq  chrom  pos  strand  mm
      9列: id  type  crRNA  OT_seq  chrom  pos  strand  mm  score
    """
    for i, col in enumerate(cols):
        if not _CHROM_RE.match(col):
            continue
        if i + 3 >= len(cols):
            continue
        try:
            int(cols[i + 1])   # position
            int(cols[i + 3])   # mismatches
            return i, i + 1, i + 2, i + 3
        except ValueError:
            continue
    return None


def load_cas_offinder(
    filepath: str,
    logger: Optional[logging.Logger] = None,
) -> pd.DataFrame:
    """
    Cas-offinder 出力ファイルを読み込む。

    染色体列 (chr1, chr2, ...) を自動検出することで、列数・列順が異なる
    複数フォーマットに対応する。

      6列形式: crRNA  OT_seq  chrom  pos  strand  mm
      9列形式: id  type  crRNA  OT_seq  chrom  pos  strand  mm  score
    """
    if logger is None:
        logger = logging.getLogger(__name__)

    rows: list = []
    n_skip = 0
    col_layout: Optional[Tuple[int, int, int, int]] = None  # 初回検出後に固定

    with open(filepath) as f:
        for lineno, raw in enumerate(f, 1):
            line = raw.strip()
            if not line or line.startswith('#'):
                continue

            cols = line.split('\t')

            # 先頭 3 行はデバッグ出力（フォーマット確認用）
            if lineno <= 3:
                logger.debug(
                    f'  cas-offinder 行{lineno}: '
                    f'列数={len(cols)}  内容={repr(line[:120])}'
                )

            # 列配置を未検出なら自動検出を試みる
            if col_layout is None:
                col_layout = _detect_cas_offinder_columns(cols)
                if col_layout is not None:
                    ci, pi, si, mi = col_layout
                    logger.debug(
                        f'  列配置を検出: '
                        f'chrom=cols[{ci}], pos=cols[{pi}], '
                        f'strand=cols[{si}], mm=cols[{mi}]'
                    )
                else:
                    n_skip += 1   # ヘッダ行など染色体列のない行
                    continue

            ci, pi, si, mi = col_layout
            try:
                rows.append({
                    'chrom':      cols[ci],
                    'position':   int(cols[pi]),
                    'strand':     cols[si],
                    'mismatches': int(cols[mi]),
                })
            except (ValueError, IndexError):
                n_skip += 1
                continue

    if rows:
        df = pd.DataFrame(rows)
        skip_note = f'  ({n_skip} 行スキップ)' if n_skip else ''
        logger.info(f'Cas-offinder: {len(df)} エントリ読み込み完了{skip_note}')
        return df

    logger.warning(
        f'Cas-offinder: 有効エントリが 0 件でした ({n_skip} 行スキップ)。'
        f' --verbose でフォーマットを確認してください。'
        f' ファイル: {filepath}'
    )
    return pd.DataFrame(columns=['chrom', 'position', 'strand', 'mismatches'])


def annotate_cas_offinder(
    chrom: str,
    cut_r1: int,
    cut_r2: int,
    cas_df: pd.DataFrame,
    margin: int = 50,
    grna_len: int = 20,
) -> tuple:
    """
    Cas-offinder 結果でペアの位置を照合する (メタデータ注釈用)。

    Cas-offinder が報告するのはプロトスペーサー開始座標であり、
    実際のカット座標との距離はストランドに依存して 0〜grna_len bp 離れる。
    そのため 'in' 判定区間を [lo − grna_len, hi + grna_len] に拡張する。
    これにより gap=0（blunt cut）でも 1点判定にならず gRNA 長分のウィンドウが確保される。

    区間の定義:
      lo = min(cut_r1, cut_r2),  hi = max(cut_r1, cut_r2)
      in   : [lo − grna_len,  hi + grna_len]
      near : [lo − (grna_len + margin),  hi + (grna_len + margin)]

    Returns
    -------
    (min_mismatches, flag)
      min_mismatches : int or None
      flag           : 'in'   in 区間に候補あり
                       'near' near 区間に候補あり (in 区間外)
                       'out'  候補なし
                       'na'   Cas-offinder テーブルが空
    """
    if cas_df.empty:
        return None, 'na'

    sub = cas_df[cas_df['chrom'] == chrom]
    if sub.empty:
        return None, 'out'

    lo, hi = min(cut_r1, cut_r2), max(cut_r1, cut_r2)

    mask_in = (
        (sub['position'] >= lo - grna_len) &
        (sub['position'] <= hi + grna_len)
    )
    if mask_in.any():
        return int(sub.loc[mask_in, 'mismatches'].min()), 'in'

    near_ext = grna_len + margin
    mask_near = (
        (sub['position'] >= lo - near_ext) &
        (sub['position'] <= hi + near_ext)
    )
    if mask_near.any():
        return int(sub.loc[mask_near, 'mismatches'].min()), 'near'

    return None, 'out'


# ─────────────────────────────────────────────────────────────────────────────
# リードグループ・ペアリング
# ─────────────────────────────────────────────────────────────────────────────
def iter_read_groups(bam_path: str, read_stats: Optional[Dict] = None):
    """
    Name-sorted BAM をリード名単位でグループ化して返すジェネレータ。
    secondary / supplementary / unmapped は除外する。

    read_stats (mutable dict) が渡された場合、除外リード数を以下のキーで集計する:
      secondary / supplementary / unmapped / no_seq
    """
    if read_stats is None:
        read_stats = {}

    def _inc(key: str) -> None:
        read_stats[key] = read_stats.get(key, 0) + 1

    with pysam.AlignmentFile(bam_path, 'rb') as bam:
        current_name: Optional[str] = None
        group: list = []
        for read in bam:
            if read.is_secondary:
                _inc('secondary'); continue
            if read.is_supplementary:
                _inc('supplementary'); continue
            if read.is_unmapped:
                _inc('unmapped'); continue
            if read.query_sequence is None:
                _inc('no_seq'); continue
            name = read.query_name
            if name != current_name:
                if group:
                    yield current_name, group
                current_name = name
                group = []
            group.append(read)
        if group:
            yield current_name, group


def find_best_pair(
    reads: list,
    min_mapq: int,
    blacklist: Optional['BlacklistChecker'] = None,
    reject_counts: Optional[Dict] = None,
    gap_max: int = GAP_MAX,
) -> Optional[tuple]:
    """
    同一リード名のリード群から CIRCLE-seq / GUIDE-seq 配向の最良ペアを選ぶ。

    有効条件:
      - 同一染色体
      - 逆向きストランド (一方 forward, 一方 reverse)
      - 両方の MAPQ >= min_mapq
      - -gap_max <= gap <= gap_max
      - ブラックリスト領域に重複しない (blacklist 指定時)

    gap の定義と位置関係:
      CIRCLE-seq / GUIDE-seq (本来の配置, gap >= 0):
          5' ...[←rev]...[gap]...[fwd→]... 3'
                        ↑         ↑
                     cut_r2    cut_r1
          rev が左 (低座標), fwd が右 (高座標)
          gap = fwd.reference_start − rev.reference_end >= 0

      異常例 (通常ゲノム断片と同じ配置, gap < 0):
          5' ...[fwd→]...[overlap]...[←rev]... 3'
          fwd が左 (低座標), rev が右 (高座標)
          gap = fwd.reference_start − rev.reference_end < 0

      gap 範囲: −gap_max 〜 +gap_max (デフォルト ±250)
        正値  : R1 上流・R2 下流 (異酵素など)
        負値  : R1 下流・R2 上流 (CIRCLE-seq/GUIDE-seq Cas9 の典型配置)

    複数候補があるときは |gap| が最小のペアを採用する。
    fwd / rev の割り当ては read1/read2 フラグに依存せず、
    ストランド方向のみで決定する。

    reject_counts (mutable dict) が渡された場合、除外ペア数を以下のキーで集計する:
      few_reads   グループ内リード数 < 2
      diff_chrom  異染色体ペア
      excl_chrom  除外染色体 (chrY/chrM)
      same_strand 同一ストランド (fwd/fwd, rev/rev)
      low_mapq    MAPQ 不足
      gap_range   gap 範囲外
      blacklist   ブラックリスト重複
    """
    if reject_counts is None:
        reject_counts = {}

    def _inc(key: str) -> None:
        reject_counts[key] = reject_counts.get(key, 0) + 1

    candidates = []
    n = len(reads)

    if n < 2:
        _inc('few_reads')
        return None

    for i in range(n):
        for j in range(i + 1, n):
            a, b = reads[i], reads[j]

            # 同一染色体
            if a.reference_name != b.reference_name:
                _inc('diff_chrom'); continue
            # chrY / chrM 除外
            if _EXCLUDE_CHROM_RE.match(a.reference_name):
                _inc('excl_chrom'); continue
            # 同一ストランドは除外 (forward/forward, reverse/reverse)
            if a.is_reverse == b.is_reverse:
                _inc('same_strand'); continue
            # MAPQ フィルタ
            if (a.mapping_quality < min_mapq or
                    b.mapping_quality < min_mapq):
                _inc('low_mapq'); continue

            fwd = b if a.is_reverse else a
            rev = a if a.is_reverse else b

            # R1(fwd) と R2(rev) の最も切断位置に近い塩基 (内端) を基準に gap を計算する。
            # 符号規則:
            #   R1(fwd) が上流 (低座標), R2(rev) が下流 (高座標) → gap ≥ 0
            #     (重なりは 0 にクランプ)
            #   R1(fwd) が下流 (高座標), R2(rev) が上流 (低座標) → gap ≤ 0
            #     (CIRCLE-seq / GUIDE-seq Cas9 の典型配置; blunt=0, overhang=負)
            if fwd.reference_start > rev.reference_start:
                # R1 が下流: fwd 右, rev 左
                cut_r1 = fwd.reference_start   # R1 内端 (0-based inclusive)
                cut_r2 = rev.reference_end     # R2 内端 +1 (0-based exclusive)
                raw_gap = cut_r1 - cut_r2      # ≥0 = gap, =0 blunt
                gap = -max(0, raw_gap)         # 負または 0
            else:
                # R1 が上流: fwd 左, rev 右
                cut_r2 = fwd.reference_end     # R1 内端 +1 (0-based exclusive)
                cut_r1 = rev.reference_start   # R2 内端 (0-based inclusive)
                raw_gap = cut_r1 - cut_r2      # ≥0 = gap, <0 = overlap
                gap = max(0, raw_gap)          # 正または 0 (overlap は 0 にクランプ)

            if not (-gap_max <= gap <= gap_max):
                _inc('gap_range'); continue

            # ブラックリストフィルタ: リードペア全体スパンで判定
            if blacklist is not None:
                span_start = min(fwd.reference_start, rev.reference_start)
                span_end   = max(fwd.reference_end,   rev.reference_end)
                if blacklist.is_blacklisted(a.reference_name, span_start, span_end):
                    _inc('blacklist'); continue

            candidates.append((abs(gap), fwd, rev))

    if not candidates:
        return None
    candidates.sort(key=lambda x: x[0])
    _, fwd, rev = candidates[0]
    return fwd, rev


# ─────────────────────────────────────────────────────────────────────────────
# 特徴量抽出
# ─────────────────────────────────────────────────────────────────────────────
def extract_feature_vector(
    fwd: pysam.AlignedSegment,
    rev: pysam.AlignedSegment,
    genome: GenomeLoader,
    grnas,
    protocol_flag: float,
    gap_max: int = GAP_MAX,
) -> tuple:
    """
    1 ペアから 406 次元の特徴ベクトル (生データ格納形式) とメタデータ dict を返す。

    pysam の query_sequence と配向の関係:
      正常配置 (fwd 右, rev 左, fwd.reference_start > rev.reference_start):
        - fwd (+ 鎖): seq[0] = reference_start 側 = 切断位置側 = inner
        - rev (− 鎖): seq[0] = reference_end-1 側 (高座標) = 切断位置側 = inner
      異常配置 (fwd 左, rev 右):
        - fwd (+ 鎖): seq[-1] = reference_end-1 側 (高座標) = 切断位置側 = inner
        - rev (− 鎖): seq[-1] = reference_start 側 (低座標) = 切断位置側 = inner

    Returns
    -------
    (vector: np.ndarray shape=(406,), metadata: dict)
    """
    chrom      = fwd.reference_name
    is_normal  = fwd.reference_start > rev.reference_start

    # ── 切断位置座標 (内端基準) ───────────────────────────────────────────
    # 正常配置 (fwd 右, rev 左):
    #   5' ...[←rev]...[gap]...[fwd→]... 3'
    #                  ↑         ↑
    #               cut_r2    cut_r1
    #   cut_r1 = fwd.reference_start (R1 内端, inclusive)
    #   cut_r2 = rev.reference_end   (R2 内端 +1, exclusive)
    #
    # 異常配置 (fwd 左, rev 右):
    #   5' ...[fwd→]...[gap]...[←rev]... 3'
    #                  ↑         ↑
    #               cut_r2    cut_r1
    #   cut_r2 = fwd.reference_end   (R1 内端 +1, exclusive)
    #   cut_r1 = rev.reference_start (R2 内端, inclusive)
    # 符号規則:
    #   is_normal (R1 下流, R2 上流): Cas9 CIRCLE-seq/GUIDE-seq の典型配置
    #     blunt=0, overhang=負 (R1 が下流なので gap は負に定義)
    #   not is_normal (R1 上流, R2 下流): 異酵素や inward-facing ペア
    #     gap=正, 重なりは 0 にクランプ
    if is_normal:
        cut_r1  = fwd.reference_start   # R1 内端 (0-based inclusive)
        cut_r2  = rev.reference_end     # R2 内端 +1 (0-based exclusive)
        raw_gap = cut_r1 - cut_r2       # ≥0 for actual gap
        gap_len = -max(0, raw_gap)      # 0 or 負
    else:
        cut_r2  = fwd.reference_end     # R1 内端 +1 (0-based exclusive)
        cut_r1  = rev.reference_start   # R2 内端 (0-based inclusive)
        raw_gap = cut_r1 - cut_r2       # ≥0 for actual gap, <0 for overlap
        gap_len = max(0, raw_gap)       # 0 or 正 (overlap は 0 にクランプ)

    midpt   = (cut_r1 + cut_r2) // 2

    # query_alignment_sequence: soft-clip (dsODN を含む) を除いたアライメント済み塩基のみ。
    # GUIDE-seq dsODN 含有リードは 5' 端が soft-clip されており、
    # query_sequence を使うと dsODN 塩基が inner_seq に混入するため、
    # query_alignment_sequence を使って soft-clip 塩基を除外する。
    r1_raw = (fwd.query_alignment_sequence or fwd.query_sequence or '').upper()
    r2_raw = (rev.query_alignment_sequence or rev.query_sequence or '').upper()

    # ── 配列セグメント ────────────────────────────────────────────────────
    # 正常配置:
    #   R1 (fwd, + 鎖): aln_seq[0] = reference_start = 切断位置側 = inner
    #   R2 (rev, − 鎖): aln_seq[0] = reference_end−1 (高座標) = 切断位置側 = inner
    # 異常配置:
    #   R1 (fwd, + 鎖): aln_seq[-1] = reference_end−1 (高座標) = 切断位置側 = inner
    #   R2 (rev, − 鎖): aln_seq[-1] = reference_start (低座標) = 切断位置側 = inner
    if is_normal:
        r1_inner_seq = r1_raw[:INNER_BP]
        r1_outer_seq = r1_raw[-OUTER_BP:] if len(r1_raw) >= OUTER_BP else r1_raw
        r2_inner_seq = r2_raw[:INNER_BP]
        r2_outer_seq = r2_raw[-OUTER_BP:] if len(r2_raw) >= OUTER_BP else r2_raw
    else:
        r1_inner_seq = r1_raw[-INNER_BP:] if len(r1_raw) >= INNER_BP else r1_raw
        r1_outer_seq = r1_raw[:OUTER_BP]
        r2_inner_seq = r2_raw[-INNER_BP:] if len(r2_raw) >= INNER_BP else r2_raw
        r2_outer_seq = r2_raw[:OUTER_BP]

    # inner が読み長不足のとき、切断位置側をリファレンスで補完
    # (通常は発生しないが short-read や soft-clip 多い場合に対処)
    if len(r1_inner_seq) < INNER_BP:
        shortage = INNER_BP - len(r1_inner_seq)
        if is_normal:
            # 正常: R1 内端は左端 → cut_r1 の左側を先頭に付加
            patch = genome.fetch(chrom, cut_r1 - shortage, cut_r1)
            r1_inner_seq = patch + r1_inner_seq
        else:
            # 異常: R1 内端は右端 → fwd の右端の右側を末尾に付加
            patch = genome.fetch(chrom, fwd.reference_end, fwd.reference_end + shortage)
            r1_inner_seq = r1_inner_seq + patch

    if len(r2_inner_seq) < INNER_BP:
        shortage = INNER_BP - len(r2_inner_seq)
        if is_normal:
            # 正常: R2 内端は高座標端 → cut_r2 の右側を RC して先頭に付加
            patch_fwd = genome.fetch(chrom, cut_r2, cut_r2 + shortage)
            patch_rc  = revcomp(patch_fwd)
            r2_inner_seq = patch_rc + r2_inner_seq
        else:
            # 異常: R2 内端は低座標端 → rev の左端の左側を RC して末尾に付加
            patch_fwd = genome.fetch(chrom, rev.reference_start - shortage, rev.reference_start)
            patch_rc  = revcomp(patch_fwd)
            r2_inner_seq = r2_inner_seq + patch_rc

    # ── ギャップ配列 (gRNA mismatch 計算専用) ────────────────────────────
    gap_seq = genome.fetch(chrom, cut_r2, cut_r1) if raw_gap > 0 else ''

    # ── gRNA 最小ミスマッチ ───────────────────────────────────────────────
    # 再構築: R2(RC) + gap + R1 → gRNA と比較
    reconstructed = revcomp(r2_raw) + gap_seq + r1_raw
    mm, _glen = calc_min_mismatch_multi(reconstructed, grnas)
    grna_mm_norm = float(mm) / max(_glen, 1)

    # ── GC 含量 (midpoint ± GC_HALF_WIN bp) ─────────────────────────────
    gc_seq = genome.fetch(chrom, midpt - GC_HALF_WIN, midpt + GC_HALF_WIN)
    gc = calc_gc(gc_seq)

    # ── ギャップ正規化 (−250〜+250 → 0〜1, blunt=0.5) ─────────────────
    gap_norm = float(np.clip(
        (gap_len + gap_max) / (gap_max * 2), 0.0, 1.0
    ))

    # ── 染色体番号 + 生整数位置 ───────────────────────────────────────────
    chrom_num = chrom_to_number(chrom)       # 整数 1-23, 未知=0
    chrom_len = genome.chrom_length(chrom)   # メタデータ用・train時の正規化用

    # position は生整数 (float32) のまま格納する。
    # float32 の仮数部は 23 bit → 2^24 = 16,777,216 より大きい位置では
    # 数 bp の丸め誤差が生じうるが、位置スキャン・逆引きには支障ない。
    # 正確な座標は metadata の midpoint 列 (int) を参照すること。
    raw_pos = float(midpt)

    # ── ベクトル結合 (406 次元: 生データ格納形式) ────────────────────────
    #  [  0:400] DNA one-hot
    #  [400    ] chrom_number  (整数 1-23)
    #  [401    ] gap_norm
    #  [402    ] gc_content
    #  [403    ] grna_mm_norm
    #  [404    ] protocol_flag
    #  [405    ] position      (生整数 bp)
    vector = np.concatenate([
        seq_to_onehot(r1_outer_seq, OUTER_BP),
        seq_to_onehot(r1_inner_seq, INNER_BP),
        seq_to_onehot(r2_inner_seq, INNER_BP),
        seq_to_onehot(r2_outer_seq, OUTER_BP),
        np.array([chrom_num, gap_norm, gc, grna_mm_norm, protocol_flag, raw_pos],
                 dtype=np.float32),
    ]).astype(np.float32)

    assert vector.shape == (FEATURE_DIM,), \
        f'次元数エラー: {vector.shape} != ({FEATURE_DIM},)'

    # R1・R2 それぞれの切断位置に最も近い塩基の座標 (0-based inclusive)
    r1_inner_pos = cut_r1 if is_normal else fwd.reference_end - 1
    r2_inner_pos = (rev.reference_end - 1) if is_normal else cut_r1

    metadata = {
        'read_id':    fwd.query_name,
        'chrom':      chrom,
        'cut_pos_r1': r1_inner_pos,
        'cut_pos_r2': r2_inner_pos,
        'gap_length': gap_len,
        'midpoint':   midpt,
        'grna_mismatch': mm,
        'chrom_length': chrom_len,
        'r1_mapq':    fwd.mapping_quality,
        'r2_mapq':    rev.mapping_quality,
        # Cas-offinder 注釈は後で付与 (入力ベクトルには含めない)
        'cas_mismatches': None,
        'cas_flag':   '',
    }
    return vector, metadata


# ─────────────────────────────────────────────────────────────────────────────
# メイン処理
# ─────────────────────────────────────────────────────────────────────────────
def main():
    args   = parse_args()
    logger = setup_logger(args.verbose)

    grnas         = load_grnas(args.grna)
    if not grnas:
        logger.error(f'gRNA を解釈できません: {args.grna!r} (配列 or 配列を含むファイル)'); sys.exit(1)
    protocol_flag = 0.0 if args.protocol == 'circleseq' else 1.0

    # ── ゲノム FASTA ──────────────────────────────────────────────────────
    genome = GenomeLoader(args.genome_dir, logger)

    # ── ブラックリスト (dsODN 推定より先に構築) ──────────────────────────
    blacklist: Optional[BlacklistChecker] = None
    if args.blacklist:
        blacklist = BlacklistChecker(args.blacklist, logger)

    # ── dsODN 解決 (guideseq 時のみ) ─────────────────────────────────────
    dsodn    = ''
    dsodn_rc = ''
    if args.protocol == 'guideseq':
        raw = args.dsODN.strip()
        if raw == 'auto':
            detected = estimate_dsODN(args.bam, blacklist=blacklist, logger=logger)
            dsodn = detected.sequence
            logger.info(
                f'dsODN 自動検出: {dsodn}  '
                f'(probe_entropy={detected.probe_entropy:.2f} bits, '
                f'seq_entropy={detected.seq_entropy:.2f} bits)'
            )
        else:
            dsodn = raw.upper()
        dsodn_rc = revcomp(dsodn)

    logger.info('=' * 60)
    logger.info(f'BAM      : {args.bam}')
    logger.info(f'genome   : {args.genome_dir}')
    logger.info(f'offinder : {args.cas_offinder}')
    logger.info(f'gRNA     : {len(grnas)}本 {grnas[:3]}{"..." if len(grnas)>3 else ""}')
    logger.info(f'protocol : {args.protocol}  (flag={protocol_flag})')
    if args.protocol == 'guideseq':
        logger.info(f'dsODN    : {dsodn}  ({len(dsodn)} bp)')
    logger.info(f'min MAPQ : {args.min_mapq}')
    logger.info(f'gap_max  : {args.gap_max}')
    logger.info(f'blacklist: {", ".join(args.blacklist) if args.blacklist else "(なし)"}')
    logger.info(f'output   : {args.output}')
    logger.info('=' * 60)

    # ── off-target 注釈方式の決定 ────────────────────────────────────────
    ot_method = args.ot_method
    if ot_method == 'auto':
        ot_method = 'external' if args.cas_offinder else 'builtin'
    cas_df = pd.DataFrame()
    ot_scanner = None
    if ot_method == 'external':
        if args.cas_offinder:
            logger.info(f'off-target注釈=external: {args.cas_offinder}')
            cas_df = load_cas_offinder(args.cas_offinder, logger=logger)
        if cas_df.empty:
            logger.warning('外部 Cas-OFFinder が空 → cas_flag=na。')
    elif ot_method == 'builtin':
        pam, side = resolve_pam(args.pam, args.pam_side, args.enzyme or args.protocol)
        ot_scanner = build_ot_scanner(grnas, pam, side, args.ot_max_mm, args.ot_margin)
        logger.info(f'off-target注釈=builtin: PAM={pam} side={side} '
                    f'max_mm={args.ot_max_mm} margin={args.ot_margin} '
                    f'(外部ファイル不要・ゲノム走査)')
    else:
        logger.info('off-target注釈=none (cas_flag=na)')

    # ── BAM 処理 ─────────────────────────────────────────────────────────
    logger.info(f'BAM 処理開始: {args.bam}')
    all_vectors:  list[np.ndarray] = []
    all_metadata: list[dict]       = []

    n_groups = n_paired = 0
    read_stats: Dict[str, int] = {}   # iter_read_groups 段階での除外リード数
    pair_stats: Dict[str, int] = {}   # find_best_pair 段階での除外ペア候補数
    n_no_candidate = 0                # 有効候補ゼロのグループ数
    n_extract_error = 0               # 特徴量抽出エラーのグループ数
    n_no_dsodn = 0                    # dsODN を含まないため除外したグループ数

    _skip = max(0, int(getattr(args, 'skip_groups', 0) or 0))
    _maxg = max(0, int(getattr(args, 'max_groups', 0) or 0))
    _seen = 0            # イテレータが返した総グループ数
    _reached_eof = True  # max-groups で打ち切った場合 False
    for read_name, reads in iter_read_groups(args.bam, read_stats=read_stats):
        _seen += 1
        if _seen <= _skip:
            continue
        if _maxg and (_seen - _skip) > _maxg:
            _reached_eof = False
            break
        n_groups += 1
        if n_groups % 50_000 == 0:
            logger.info(
                f'  {n_groups:>8,} グループ処理済み  '
                f'ペア={n_paired:,}  '
                f'候補なし={n_no_candidate:,}  '
                f'dsODN なし={n_no_dsodn:,}  '
                f'抽出エラー={n_extract_error:,}'
            )

        # guideseq モード: dsODN を含まないグループを除外
        if dsodn and not _group_has_dsODN(reads, dsodn, dsodn_rc):
            n_no_dsodn += 1
            continue

        group_counts: Dict[str, int] = {}
        result = find_best_pair(reads, min_mapq=args.min_mapq,
                                blacklist=blacklist,
                                reject_counts=group_counts,
                                gap_max=args.gap_max)

        # グループ単位の reject_counts を集計
        for k, v in group_counts.items():
            pair_stats[k] = pair_stats.get(k, 0) + v

        if result is None:
            n_no_candidate += 1
            continue

        fwd, rev = result
        try:
            vector, meta = extract_feature_vector(
                fwd, rev, genome, grnas, protocol_flag,
                gap_max=args.gap_max,
            )
        except Exception as e:
            logger.warning(f'特徴量抽出エラー [{read_name}]: {e}')
            n_extract_error += 1
            continue

        # off-target 注釈 (メタデータのみ; AE 入力には含めない)
        if ot_scanner is not None:
            cas_mm, cas_flag = ot_scan_site(
                ot_scanner, genome, meta['chrom'], meta['cut_pos_r1'], meta['cut_pos_r2'])
        elif not cas_df.empty:
            cas_mm, cas_flag = annotate_cas_offinder(
                meta['chrom'], meta['cut_pos_r1'], meta['cut_pos_r2'],
                cas_df, margin=args.cas_margin, grna_len=max(len(g) for g in grnas),
            )
        else:
            cas_mm, cas_flag = None, 'na'
        meta['cas_mismatches'] = cas_mm
        meta['cas_flag']       = cas_flag

        all_vectors.append(vector)
        all_metadata.append(meta)
        n_paired += 1

    logger.info(
        f'BAM 処理完了: '
        f'グループ={n_groups:,}  有効ペア={n_paired:,}  '
        f'候補なし={n_no_candidate:,}  dsODN なし={n_no_dsodn:,}  '
        f'抽出エラー={n_extract_error:,}'
    )

    # ── 除外統計レポート ──────────────────────────────────────────────────
    logger.info('─' * 60)
    logger.info('[除外統計]')

    _READ_STAT_LABELS = {
        'secondary':     'secondary alignment',
        'supplementary': 'supplementary alignment',
        'unmapped':      'アンマップ',
        'no_seq':        '配列なし (query_sequence=None)',
    }
    if read_stats:
        logger.info('  リード除外:')
        for key, label in _READ_STAT_LABELS.items():
            if read_stats.get(key, 0):
                logger.info(f'    {label:<40s}: {read_stats[key]:>8,}')

    _PAIR_STAT_LABELS = {
        'few_reads':   'リード数不足 (< 2)',
        'diff_chrom':  '異染色体',
        'excl_chrom':  '除外染色体 (chrY/chrM)',
        'same_strand': '同一ストランド (fwd/fwd, rev/rev)',
        'low_mapq':    f'MAPQ 不足 (< {args.min_mapq})',
        'gap_range':   f'gap 範囲外 (< {-args.gap_max} or > {args.gap_max})',
        'blacklist':   'ブラックリスト重複',
    }
    logger.info('  ペア候補除外:')
    for key, label in _PAIR_STAT_LABELS.items():
        n = pair_stats.get(key, 0)
        if n or key == 'few_reads':
            logger.info(f'    {label:<40s}: {n:>8,}')

    if dsodn:
        logger.info(f'  {"dsODN なし (guideseq フィルタ)":<40s}: {n_no_dsodn:>8,}')
    logger.info(f'  {"特徴量抽出エラー":<40s}: {n_extract_error:>8,}')

    if not all_vectors:
        logger.error(
            '有効なペアが見つかりませんでした。'
            'BAMのソート順・ストランド方向・MAPQしきい値を確認してください。'
        )
        sys.exit(1)

    # ── 出力 ─────────────────────────────────────────────────────────────
    os.makedirs(os.path.dirname(args.output) or '.', exist_ok=True)

    # numpy 配列 (N, 406) — 生データ格納形式
    feature_matrix = np.stack(all_vectors)          # shape: (N, 406)
    out_npy = args.output + '_features.npy'
    np.save(out_npy, feature_matrix)

    # メタデータ TSV
    meta_df = pd.DataFrame(all_metadata)
    meta_df.insert(0, 'idx', range(len(meta_df)))   # features.npy の行インデックス
    out_tsv = args.output + '_meta.tsv'
    meta_df.to_csv(out_tsv, sep='\t', index=False)

    # 分割実行用のチャンク情報
    if _skip or _maxg:
        with open(args.output + '.chunkinfo', 'w') as _f:
            _f.write(f'skip={_skip}\nmax={_maxg}\nseen={_seen}\n'
                     f'processed={n_groups}\neof={1 if _reached_eof else 0}\n')

    # ── パラメータ JSON ────────────────────────────────────────────────────
    if args.params_file:
        params_path = args.params_file
    else:
        out_dir = os.path.dirname(args.output) or '.'
        out_base = os.path.basename(args.output)
        params_path = os.path.join(out_dir, out_base + '_params.json')

    params = {
        'bam':          args.bam,
        'genome_dir':   args.genome_dir,
        'cas_offinder': args.cas_offinder,
        'grna':         ','.join(grnas),
        'protocol':     args.protocol,
        'dsodn':        dsodn or None,
        'output':       args.output,
        'min_mapq':     args.min_mapq,
        'gap_max':      args.gap_max,
        'gap_min':      -args.gap_max,
        'blacklist':    args.blacklist,
        'cas_margin':   args.cas_margin,
        'inner_bp':     INNER_BP,
        'outer_bp':     OUTER_BP,
        'gc_half_win':  GC_HALF_WIN,
        'feature_dim':  FEATURE_DIM,
        'n_pairs':      n_paired,
        'params_file':  params_path,
    }
    with open(params_path, 'w', encoding='utf-8') as fj:
        json.dump(params, fj, ensure_ascii=False, indent=2)

    logger.info('─' * 60)
    logger.info(f'特徴量ファイル : {out_npy}  shape={feature_matrix.shape}')
    logger.info(f'メタデータ     : {out_tsv}  ({len(meta_df)} 行)')
    logger.info(f'パラメータ JSON: {params_path}')
    logger.info(
        f'次元数チェック : {feature_matrix.shape[1]} '
        f'(期待値={FEATURE_DIM})'
    )

    # Cas-offinder 照合の概要
    if not meta_df.empty and 'cas_flag' in meta_df.columns:
        flag_counts = meta_df['cas_flag'].value_counts().to_dict()
        logger.info(f'Cas-offinder 照合: {flag_counts}')

    genome.close()
    logger.info('完了')


if __name__ == '__main__':
    main()
