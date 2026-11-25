#!/usr/bin/env python3
"""
bam2matrix.py  -  CIRCLE-seq / GUIDE-seq BAM → ゲノム領域ベクトル化スクリプト

設計方針:
  リードペアごとではなく、ゲノム領域 (スライディングウィンドウ) ごとに
  リードの出現パターンをヒストグラム化し、Autoencoder 入力データを生成する。
  Cas12a 等の sticky-end 切断酵素にも対応 (塩基配列情報を使用しない)。

  BAM の読み込みは subprocess + samtools で行う。pysam は BAM ファイルに
  複数の @HD セクションがある場合に "ValueError: multiple 'HD' lines are not
  permitted" で失敗するため、BAM 操作には一切使用しない。
  (pysam.FastaFile による FASTA 参照読み込みは引き続き使用する)

Config 優先度:
  コード内デフォルト値  <  config.json の値  <  コマンドライン引数

Usage:
  python bam2matrix.py \\
      -i  sorted.bam \\
      -g  /path/to/genome_fasta_dir \\
      --cas-offinder  offinder_results.txt \\
      -o  output/prefix \\
      [--config config.json]

出力:
  {output}_features.npz   : scipy.sparse CSR 形式 (内部 zlib 圧縮, float32)
  {output}_meta.tsv       : ウィンドウ位置・統計情報 (N行)
  {output}_params.json    : 実行パラメータ・次元情報

  dense 変換 (学習時):
    X = load_features('{output}_features.npz')  # → np.ndarray (N, feature_dim)

特徴ベクトル構造 (デフォルト 503次元):
  [  0:501]  distance histogram  (-max_dist〜+max_dist bp, 正規化済み)
             0   : CIRCLE-seq配置で reads が隣接 (rev.end == fwd.start)
             負値: CIRCLE-seq配置 (←rev...A...fwd→) の内側ギャップ (切断部位の隙間)
             正値: Background配置 (fwd→...A...←rev) の reads 間 gap 距離 (最小 1)
  [501    ]  gc_content          (0〜1, ウィンドウ全体の GC 割合)
  [502    ]  cas_score           (0〜1, ウィンドウ内最小ミスマッチ → スコア変換)

  ※ chrom_onehot / scaled_pos はベクトルに含めない。
     同一染色体のウィンドウが潜在空間で過剰に近接する問題を避けるため除外。
     染色体・位置情報はメタデータ (_meta.tsv の chrom / center / scaled_pos 列) で管理する。

Cas-offinder スコア計算:
  col[2] (crRNA) と col[3] (DNA) を直接比較してミスマッチ数を算出。
  crRNA の 'N' はワイルドカード (ミスマッチに数えない)。
    mm == 0              → score = 1.0
    0 < mm <= threshold  → score = 1.0 - mm / threshold  (線形補間)
    mm > threshold       → score = 0.0
  ウィンドウ内の全エントリのうち最高スコア (最小ミスマッチ) を採用する。
"""

import argparse
import bisect
import gzip
import json
import logging
import multiprocessing
import os
import re
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import pysam                   # FASTA (FAI) および BAM バイナリ読み込みに使用
import scipy.sparse as sp      # 疎行列保存・読み込み

# ─────────────────────────────────────────────────────────────────────────────
# デフォルト設定値
# ─────────────────────────────────────────────────────────────────────────────
DEFAULTS: Dict = {
    'wsize':         500,        # ウィンドウサイズ (bp)
    'max_dist':      250,        # ヒストグラムの最大距離 (bp) → 2*max_dist+1 次元
    'min_mapq':      20,         # 最小マッピングクオリティ
    'cas_threshold': 3,          # Cas-offinder ミスマッチ閾値 (超過で score=0)
    'min_reads':     1,          # ウィンドウ内の最小リード数 (未満はスキップ)
    'protocol':      'circleseq',# プロトコル種別 (circleseq | guideseq)
}

# dsODN 自動検出パラメータ (GUIDE-seq 専用)
_DSODN_PROBE_SIZE  = 8        # 先頭プローブ長 (bp)
_DSODN_SAMPLE_SIZE = 100_000  # サンプリングリード数
_DSODN_MAX_LEN     = 60       # 探索最大長 (bp)
_DSODN_MIN_ENTROPY = 1.0      # 塩基組成エントロピー下限 (bits, 単純繰り返し排除)
_DSODN_MIN_LEN     = 10       # この長さ以下は不正データとしてエラー

# 処理対象染色体 (chr1-22 + chrX)
CHROM_LIST   = [f'chr{i}' for i in range(1, 23)] + ['chrX']
CHROM_NUMBER = {c: i + 1 for i, c in enumerate(CHROM_LIST)}  # chr1→1 .. chrX→23
CHROM_DIM    = len(CHROM_LIST)   # = 23

# 除外染色体パターン
_EXCL_RE = re.compile(r'^(chr(Y|M|MT)|M|MT)$', re.IGNORECASE)

# CIGAR 解析用: リファレンス消費オペレーション
_CIGAR_RE = re.compile(r'(\d+)([MIDNSHP=X])')
_CIGAR_REF_OPS = frozenset('MDN=X')

# ウィンドウ検索時に遡る最大リード長の目安 (短リード + soft-clip を考慮)
_MAX_READ_LEN = 1000

# ストリーミングローダーのチャンクサイズ (bp)
_CHUNK_SIZE = 1_000_000


@dataclass
class ReadPair:
    """染色体レベルで事前にペアリングされたリードペア。"""
    fwd:          ReadInfo
    rev:          ReadInfo
    center:       int    # カットサイト/フラグメント中心 (0-based)。ウィンドウ割り当てに使用。
    dist:         int    # _classify_pair が返す distance
    is_circleseq: bool   # True = CIRCLE-seq 配置 (←rev…fwd→)


# ─────────────────────────────────────────────────────────────────────────────
# SAM 行パーサ (pysam 不使用)
# ─────────────────────────────────────────────────────────────────────────────
@dataclass
class ReadInfo:
    """SAM 1行から抽出したリード情報。"""
    query_name:      str
    flag:            int
    reference_name:  str
    reference_start: int   # 0-based inclusive
    reference_end:   int   # 0-based exclusive (reference_start + ref-consuming CIGAR length)
    mapping_quality: int
    has_dsodn:       bool = False  # GUIDE-seq モードで設定 (リード配列が dsODN を含む)

    @property
    def is_reverse(self) -> bool:
        return bool(self.flag & 0x10)

    @property
    def is_secondary(self) -> bool:
        return bool(self.flag & 0x100)

    @property
    def is_supplementary(self) -> bool:
        return bool(self.flag & 0x800)

    @property
    def is_unmapped(self) -> bool:
        return bool(self.flag & 0x4)


def _cigar_ref_len(cigar: str) -> int:
    """CIGAR 文字列からリファレンス消費長を計算する。'*' は 0 を返す。"""
    if cigar == '*':
        return 0
    total = 0
    for length, op in _CIGAR_RE.findall(cigar):
        if op in _CIGAR_REF_OPS:
            total += int(length)
    return total


def _parse_sam_line(
    line:     str,
    dsodn:    str = '',
    dsodn_rc: str = '',
) -> Optional[ReadInfo]:
    """SAM 行 1 本を ReadInfo に変換する。不正行は None を返す。
    dsodn / dsodn_rc を指定すると、リード配列 (col[9]) に dsODN が含まれるか判定する。
    """
    if not line or line.startswith('@'):
        return None
    cols = line.split('\t')
    if len(cols) < 6:
        return None
    try:
        flag  = int(cols[1])
        chrom = cols[2]
        pos   = int(cols[3]) - 1   # SAM は 1-based → 0-based に変換
        mapq  = int(cols[4])
        cigar = cols[5]
        ref_end   = pos + _cigar_ref_len(cigar)
        seq       = cols[9].upper() if len(cols) > 9 and cols[9] != '*' else ''
        has_dsodn = bool(dsodn) and (dsodn in seq or dsodn_rc in seq)
        return ReadInfo(
            query_name      = cols[0],
            flag            = flag,
            reference_name  = chrom,
            reference_start = pos,
            reference_end   = ref_end,
            mapping_quality = mapq,
            has_dsodn       = has_dsodn,
        )
    except (ValueError, IndexError):
        return None


# ─────────────────────────────────────────────────────────────────────────────
# dsODN 自動検出 (GUIDE-seq 専用)
# ─────────────────────────────────────────────────────────────────────────────
def _revcomp(seq: str) -> str:
    """逆相補鎖を返す。"""
    return seq.upper().translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def _base_entropy(seq: str) -> float:
    """塩基組成の Shannon エントロピーを返す (0〜2 bits)。ACGT のみ対象。"""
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


def estimate_dsodn(
    bam_path:    str,
    logger:      logging.Logger,
    sample_size: int = _DSODN_SAMPLE_SIZE,
    probe_size:  int = _DSODN_PROBE_SIZE,
    max_len:     int = _DSODN_MAX_LEN,
) -> str:
    """
    samtools でBAMをサンプリングしてdsODN配列を自動推定する。

    手順:
      1. リード先頭 probe_size bp の頻度を集計し、エントロピー >= 閾値の
         最高頻度プローブを選択する (単純繰り返し配列を排除)。
      2. プローブで始まるリードで位置ごとの塩基カウントを集計する。
      3. 位置エントロピーが急増する点を dsODN 末端と判定する。
      4. 最頻塩基で配列を再構築し、全体エントロピーを検証する。

    Returns
    -------
    推定 dsODN 配列 (str)。推定不能な場合は '' を返す。
    """
    b2n    = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
    counts = np.zeros((4, max_len), dtype=np.int32)

    # ── Pass 1: プローブ候補の頻度を集計 ──────────────────────────────
    probes: Dict[str, int] = {}
    cmd = ['samtools', 'view', bam_path]
    with subprocess.Popen(cmd, stdout=subprocess.PIPE,
                          stderr=subprocess.DEVNULL, text=True) as proc:
        n = 0
        for line in proc.stdout:
            cols = line.split('\t', 10)
            if len(cols) < 10:
                continue
            seq = cols[9].upper()
            if len(seq) < probe_size or seq == '*':
                continue
            p = seq[:probe_size]
            probes[p] = probes.get(p, 0) + 1
            n += 1
            if n >= 10_000:
                break

    if not probes:
        logger.warning('dsODN 自動検出: リードが少なすぎます')
        return ''

    # エントロピー >= 閾値の最高頻度プローブを選択
    probe: Optional[str] = None
    for seq, cnt in sorted(probes.items(), key=lambda x: x[1], reverse=True):
        if _base_entropy(seq) >= _DSODN_MIN_ENTROPY:
            probe = seq
            logger.info(
                f'dsODN プローブ: {seq}  count={cnt}  '
                f'entropy={_base_entropy(seq):.2f} bits'
            )
            break
    if probe is None:
        probe = max(probes.keys(), key=_base_entropy)
        logger.warning(
            f'エントロピー閾値を満たすプローブなし。'
            f'最高エントロピー候補を使用: {probe} '
            f'(entropy={_base_entropy(probe):.2f} bits)'
        )

    # ── Pass 2: プローブ始まりのリードで位置ごとの塩基カウントを集計 ──
    logger.info('dsODN 長推定中...')
    with subprocess.Popen(cmd, stdout=subprocess.PIPE,
                          stderr=subprocess.DEVNULL, text=True) as proc:
        n = 0
        for line in proc.stdout:
            cols = line.split('\t', 10)
            if len(cols) < 10:
                continue
            seq = cols[9].upper()
            if not seq.startswith(probe):
                continue
            for i in range(probe_size, min(len(seq), max_len)):
                j = b2n.get(seq[i], -1)
                if j >= 0:
                    counts[j, i] += 1
            n += 1
            if n >= sample_size:
                break

    # ── 位置エントロピーを計算し急増点を dsODN 末端と判定 ────────────
    n_nucs      = np.maximum(np.sum(counts, axis=0), 1)
    ratio       = counts / n_nucs
    pos_ent     = np.zeros(max_len)
    for i in range(probe_size, max_len - 1):
        p  = ratio[:, i]
        nz = p[p > 0]
        if len(nz) > 0:
            pos_ent[i] = float(-np.sum(nz * np.log2(nz)))

    diff          = pos_ent[1:] - pos_ent[:-1]
    estimated_len = probe_size   # fallback
    dmax          = 0.0
    for i in range(probe_size, max_len - 1):
        if pos_ent[i + 1] > 0.75 and diff[i] > dmax:
            dmax          = diff[i]
            estimated_len = i + 1

    # ── 最頻塩基で配列を再構築 ───────────────────────────────────────
    sequence = probe
    for i in range(len(probe), estimated_len):
        sequence += 'ACGT'[int(np.argmax(counts[:, i]))]

    seq_entropy = _base_entropy(sequence)
    logger.info(
        f'dsODN 推定結果: {sequence}  '
        f'(length={estimated_len}, entropy={seq_entropy:.2f} bits)'
    )
    if seq_entropy < _DSODN_MIN_ENTROPY:
        logger.warning(
            f'推定 dsODN のエントロピーが低い ({seq_entropy:.2f} bits)。'
            '単純繰り返し配列の可能性があります。--oligo で手動指定を推奨します。'
        )
    return sequence


# ─────────────────────────────────────────────────────────────────────────────
# samtools ラッパー
# ─────────────────────────────────────────────────────────────────────────────
def _check_samtools(logger: logging.Logger):
    """samtools が PATH 上にあることを確認する。"""
    try:
        r = subprocess.run(['samtools', '--version'],
                           capture_output=True, text=True, timeout=10)
        ver_line = r.stdout.splitlines()[0] if r.stdout else '(不明)'
        logger.info(f'samtools: {ver_line}')
    except FileNotFoundError:
        logger.error('samtools が見つかりません。PATH を確認してください。')
        sys.exit(1)


def _fix_bam_header(raw: str) -> str:
    """多重@HDを持つBAMヘッダテキストを正規化する。
    @HD は最初の1行だけ残し、@SQ / @RG / @PG / @CO はそのまま保持する。
    @HD が1つも無い場合は最小限の @HD を挿入する。
    """
    hd_seen = False
    lines: List[str] = []
    for line in raw.splitlines():
        if line.startswith('@HD'):
            if not hd_seen:
                lines.append(line)
                hd_seen = True
        elif line.startswith(('@SQ', '@RG', '@PG', '@CO')):
            lines.append(line)
    if not hd_seen:
        lines.insert(0, '@HD\tVN:1.6\tSO:coordinate')
    return '\n'.join(lines) + '\n'


def _open_bam_safe(
    bam_path: str,
    logger:   logging.Logger,
) -> Tuple[str, Optional[str]]:
    """
    BAM ヘッダを検証し、有効な BAM パスを返す。
    多重 @HD など strict でないヘッダの場合は修正済み一時 BAM を作成する。

    Returns
    -------
    (effective_bam_path, tmp_bam_path | None)
      effective_bam_path : ワーカーが pysam.AlignmentFile で開くパス。
                           ヘッダが正常なら bam_path そのもの。
      tmp_bam_path       : 一時 BAM を作成した場合のパス (処理後に呼び出し元が削除)。
                           None → 一時 BAM なし、または pysam 使用不可。
    """
    # ── 通常オープン ────────────────────────────────────────────────────
    try:
        bam = pysam.AlignmentFile(bam_path, 'rb')
        bam.close()
        logger.info(f'pysam: {os.path.basename(bam_path)} を検証しました (高速バイナリモード)')
        return bam_path, None
    except ValueError as exc:
        logger.warning(f'pysam ヘッダエラー: {exc}')

    # ── フォールバック: @HD 修正 → 一時 BAM 作成 ────────────────────────
    logger.info('最小限ヘッダで一時 BAM を作成中 (ヘッダ修正フォールバック)...')
    try:
        raw_header = subprocess.check_output(
            ['samtools', 'view', '-H', bam_path],
            stderr=subprocess.DEVNULL, text=True,
        )
        fixed_header = _fix_bam_header(raw_header)

        with tempfile.NamedTemporaryFile('w', suffix='.sam', delete=False) as hf:
            hf.write(fixed_header)
            tmp_hdr = hf.name

        tmp_fd, tmp_bam = tempfile.mkstemp(suffix='_reheadered.bam')
        os.close(tmp_fd)

        with open(tmp_bam, 'wb') as out_f:
            subprocess.run(
                ['samtools', 'reheader', tmp_hdr, bam_path],
                stdout=out_f, stderr=subprocess.DEVNULL, check=True,
            )
        os.unlink(tmp_hdr)

        logger.info(f'  インデックス作成中: {tmp_bam}')
        pysam.index(tmp_bam)

        bam = pysam.AlignmentFile(tmp_bam, 'rb')
        bam.close()
        logger.info(
            f'pysam: 一時 BAM ({os.path.basename(tmp_bam)}) を検証しました。'
            f'処理後に自動削除します。'
        )
        return tmp_bam, tmp_bam

    except Exception as exc2:
        logger.warning(
            f'一時 BAM 作成も失敗 ({exc2}); subprocess テキストモードにフォールバック。'
            f'\n  永続修正: samtools reheader <fixed_hdr.sam> {bam_path} > fixed.bam'
        )
        return bam_path, None


def get_bam_chroms(bam_path: str, logger: logging.Logger) -> List[Tuple[str, int]]:
    """
    samtools view -H で BAM ヘッダを解析し、@SQ 行から染色体名と長さを返す。
    pysam を使わないため multiple @HD エラーを回避できる。
    """
    cmd = ['samtools', 'view', '-H', bam_path]
    chroms: List[Tuple[str, int]] = []

    with subprocess.Popen(cmd, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            if not line.startswith('@SQ'):
                continue
            fields: Dict[str, str] = {}
            for token in line.strip().split('\t')[1:]:
                if ':' in token:
                    k, v = token.split(':', 1)
                    fields[k] = v
            sn = fields.get('SN', '')
            ln_str = fields.get('LN', '0')
            try:
                ln = int(ln_str)
            except ValueError:
                ln = 0
            if sn and ln > 0:
                chroms.append((sn, ln))
        proc.wait()
        if proc.returncode != 0:
            err = proc.stderr.read()
            logger.warning(f'samtools view -H 終了コード {proc.returncode}: {err.strip()}')

    return chroms


def load_chrom_reads(
    bam_path:  str,
    chrom:     str,
    min_mapq:  int,
    logger:    logging.Logger,
    dsodn:     str = '',
    dsodn_rc:  str = '',
) -> Tuple[List[ReadInfo], List[int]]:
    """
    samtools view で指定染色体のリードを全て読み込む。

    Parameters
    ----------
    dsodn / dsodn_rc : GUIDE-seq モードで dsODN (および逆相補) を指定すると
                       ReadInfo.has_dsodn フラグを設定する。
    Returns
    -------
    (reads, starts)
      reads  : リスト (reference_start 昇順, coordinate-sorted BAM を前提)
      starts : bisect 用の reference_start リスト
    """
    cmd = ['samtools', 'view', bam_path, chrom]
    reads: List[ReadInfo] = []
    n_filtered = 0

    with subprocess.Popen(cmd, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            read = _parse_sam_line(line.rstrip('\n'),
                                   dsodn=dsodn, dsodn_rc=dsodn_rc)
            if read is None:
                continue
            if read.is_secondary or read.is_supplementary or read.is_unmapped:
                n_filtered += 1
                continue
            if read.mapping_quality < min_mapq:
                n_filtered += 1
                continue
            reads.append(read)
        proc.wait()
        if proc.returncode != 0:
            err = proc.stderr.read()
            logger.warning(
                f'samtools view {chrom} 終了コード {proc.returncode}: {err.strip()}'
            )

    starts = [r.reference_start for r in reads]
    logger.debug(
        f'  {chrom}: {len(reads):,} reads 読み込み  '
        f'({n_filtered:,} フィルタ済み)'
    )
    return reads, starts


# ─────────────────────────────────────────────────────────────────────────────
# Config 解決
# ─────────────────────────────────────────────────────────────────────────────
def load_json_config(path: Optional[str]) -> dict:
    if not path:
        return {}
    if not os.path.exists(path):
        logging.getLogger(__name__).warning(
            f'config ファイルが見つかりません: {path}'
        )
        return {}
    with open(path, encoding='utf-8') as f:
        return json.load(f)


def resolve_params(cli_args: argparse.Namespace, json_cfg: dict) -> dict:
    """優先度: DEFAULTS < json_cfg < cli_args (None は「未指定」として無視)"""
    result = dict(DEFAULTS)
    for key, val in json_cfg.items():
        result[key] = val
    for key, val in vars(cli_args).items():
        if val is not None:
            result[key] = val
    return result


# ─────────────────────────────────────────────────────────────────────────────
# Cas-offinder DB
# ─────────────────────────────────────────────────────────────────────────────
def _count_mismatches(crna: str, dna: str) -> int:
    """crRNA と DNA 配列を直接比較してミスマッチ数を返す。
    crRNA の 'N' はワイルドカード (ミスマッチに数えない)。
    大文字・小文字は区別しない。
    """
    crna = crna.upper()
    dna  = dna.upper()
    mm = 0
    for c, d in zip(crna, dna):
        if c == 'N':
            continue
        if c != d:
            mm += 1
    return mm


def _mm_to_score(mm: int, threshold: int) -> float:
    """ミスマッチ数 → cas スコア変換。
    mm == 0              → 1.0
    0 < mm <= threshold  → 線形補間 (1 - mm/threshold)
    mm > threshold       → 0.0
    """
    if mm == 0:
        return 1.0
    if mm > threshold:
        return 0.0
    return 1.0 - mm / threshold


class CasOffinderDB:
    """Cas-offinder 出力を読み込み、ゲノム領域のスコアを返す。

    カラム構成 (Cas-OFFinder 3.x):
      [0] Id  [1] Bulge Type  [2] crRNA  [3] DNA  [4] Chrom  [5] Location
      [6] Direction  [7] Mismatches (使用しない)  [8] Bulge Size

    ミスマッチ数は col[2] (crRNA) と col[3] (DNA) を直接比較して算出する。
    col[7] の Mismatches カラムは計算失敗ケースがあるため参照しない。
    """

    def __init__(self, filepath: str, threshold: int, logger: logging.Logger):
        self._threshold = threshold
        self._data:   Dict[str, List[Tuple[int, float]]] = {}
        self._starts: Dict[str, List[int]]               = {}
        self._load(filepath, logger)

    def _load(self, filepath: str, logger: logging.Logger):
        raw: Dict[str, List[Tuple[int, float]]] = {}
        n_ok = n_skip = 0
        with open(filepath, encoding='utf-8') as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                cols = line.split('\t')
                if len(cols) < 6:
                    n_skip += 1
                    continue
                try:
                    crna  = cols[2]
                    dna   = cols[3]
                    chrom = cols[4]
                    pos   = int(cols[5])
                except (ValueError, IndexError):
                    n_skip += 1
                    continue
                mm    = _count_mismatches(crna, dna)
                score = _mm_to_score(mm, self._threshold)
                raw.setdefault(chrom, []).append((pos, score))
                n_ok += 1

        for chrom, entries in raw.items():
            entries.sort(key=lambda x: x[0])
            self._data[chrom]   = entries
            self._starts[chrom] = [e[0] for e in entries]

        logger.info(
            f'Cas-offinder: {n_ok} エントリ読み込み  '
            f'({n_skip} 行スキップ)  threshold={self._threshold}'
        )

    def max_score_in_window(self, chrom: str, start: int, end: int) -> float:
        """ウィンドウ [start, end) 内の最高スコアを返す。該当なし → 0.0"""
        entries = self._data.get(chrom)
        if not entries:
            return 0.0
        starts = self._starts[chrom]
        lo = bisect.bisect_left(starts, start)
        hi = bisect.bisect_right(starts, end - 1)
        if lo >= hi:
            return 0.0
        return max(entries[i][1] for i in range(lo, hi))


# ─────────────────────────────────────────────────────────────────────────────
# Blacklist チェッカー
# ─────────────────────────────────────────────────────────────────────────────
class BlacklistChecker:
    def __init__(self, filepaths, logger: logging.Logger):
        if isinstance(filepaths, str):
            filepaths = [filepaths]
        raw: Dict[str, List[Tuple[int, int]]] = {}
        for fp in filepaths:
            opener = gzip.open if fp.endswith('.gz') else open
            n = 0
            with opener(fp, 'rt') as f:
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
            logger.info(f'ブラックリスト: {fp}  {n} 領域')

        self._starts: Dict[str, List[int]] = {}
        self._ends:   Dict[str, List[int]] = {}
        for chrom, regions in raw.items():
            regions.sort()
            self._starts[chrom] = [r[0] for r in regions]
            self._ends[chrom]   = [r[1] for r in regions]

    def is_blacklisted(self, chrom: str, start: int, end: int) -> bool:
        starts = self._starts.get(chrom)
        if starts is None:
            return False
        ends = self._ends[chrom]
        hi = bisect.bisect_left(starts, end)
        for i in range(hi - 1, -1, -1):
            if ends[i] > start:
                return True
        return False


# ─────────────────────────────────────────────────────────────────────────────
# Genome FASTA ローダー (GC 計算用, pysam.FastaFile を使用)
# ─────────────────────────────────────────────────────────────────────────────
class GenomeLoader:
    """pysam.FastaFile で FASTA を参照する。BAM は読まないため HD エラーは発生しない。"""

    def __init__(self, genome_dir: str, logger: logging.Logger):
        self._fasta: Optional[pysam.FastaFile] = None
        exts = ('.fa', '.fasta', '.fa.gz', '.fasta.gz')
        candidates = sorted(
            [os.path.join(genome_dir, f)
             for f in os.listdir(genome_dir)
             if f.lower().endswith(exts)],
            key=os.path.getsize, reverse=True,
        )
        if not candidates:
            raise FileNotFoundError(f'FASTA が見つかりません: {genome_dir}')
        for fpath in candidates:
            if not os.path.exists(fpath + '.fai'):
                logger.info(f'FASTA インデックス作成中: {fpath}')
                pysam.faidx(fpath)
            try:
                self._fasta = pysam.FastaFile(fpath)
                logger.info(f'ゲノム読み込み: {fpath}')
                return
            except Exception as e:
                logger.warning(f'開けません {fpath}: {e}')
        raise RuntimeError(f'有効な FASTA が見つかりません: {genome_dir}')

    def fetch(self, chrom: str, start: int, end: int) -> str:
        start = max(0, start)
        try:
            ref_len = self._fasta.get_reference_length(chrom)
        except (KeyError, ValueError):
            return ''
        end = min(end, ref_len)
        if start >= end:
            return ''
        return self._fasta.fetch(chrom, start, end).upper()

    def close(self):
        if self._fasta:
            self._fasta.close()


def calc_gc(seq: str) -> float:
    """有効塩基 (ACGT) に対する GC 割合。有効塩基 < 10 は 0.5 を返す。"""
    valid = [b for b in seq if b in 'ACGT']
    if len(valid) < 10:
        return 0.5
    return sum(b in 'GC' for b in valid) / len(valid)


# ─────────────────────────────────────────────────────────────────────────────
# ウィンドウ内のリードペア処理
# ─────────────────────────────────────────────────────────────────────────────
def _classify_pair(fwd: ReadInfo, rev: ReadInfo) -> Tuple[int, bool]:
    """
    ペアの向きと代表距離を判定する。

    CIRCLE-seq 配置 (←rev...fwd→): rev.reference_start < fwd.reference_start
      rev は低座標側・逆鎖, fwd は高座標側・順鎖 → 外向き = 切断シグナル
      inner_gap = fwd.reference_start - rev.reference_end  (切断部位を挟む内側の隙間)
      distance = -inner_gap  [0 = 隣接; 負値 = 隙間あり; オーバーラップ時は 0 にクランプ]

    Background 配置 (fwd→...←rev): fwd.reference_start <= rev.reference_start
      fwd は低座標側・順鎖, rev は高座標側・逆鎖 → 内向き = 通常断片
      distance = rev.reference_start - fwd.reference_end  [正値; 隣接・オーバーラップは 1 にクランプ]
      (0 は CIRCLE-seq 隣接専用のため Background では最小値を 1 とする)

    Returns
    -------
    (distance, is_circleseq)
    """
    if rev.reference_start < fwd.reference_start:
        # CIRCLE-seq 配置: ←rev ... fwd→
        # inner_gap: rev の 3'(reference_end) から fwd の 5'(reference_start) までの距離
        inner_gap = fwd.reference_start - rev.reference_end
        return min(0, -inner_gap), True
    else:
        # Background 配置: fwd→ ... ←rev
        gap = rev.reference_start - fwd.reference_end
        return max(1, gap), False


def _pair_chrom_reads(
    reads:    List[ReadInfo],
    max_dist: int,
) -> Tuple[List[ReadPair], List[int]]:
    """
    染色体全リードをクエリ名でペアリングし、カットサイト/中心位置でソートする。

    ウィンドウ内の一致を要求する旧方式と異なり、まずペアを確定してから
    center 座標でウィンドウに割り当てるため、mates が異なるウィンドウに
    またがっても正しく検出できる。

    Parameters
    ----------
    max_dist : ヒストグラム半幅 (絶対値がこれを超えるペアは除外)

    Returns
    -------
    (pairs, centers)
      pairs   : ReadPair のリスト (center 昇順)
      centers : bisect 用 center 値のリスト
    """
    groups: Dict[str, List[ReadInfo]] = {}
    for r in reads:
        groups.setdefault(r.query_name, []).append(r)

    pairs: List[ReadPair] = []
    for rlist in groups.values():
        if len(rlist) < 2:
            continue
        fwds = [r for r in rlist if not r.is_reverse]
        revs = [r for r in rlist if r.is_reverse]
        if not fwds or not revs:
            continue

        # |distance| が最小のペアを採用
        best_dist  = None
        best_is_cs = False
        best_fwd   = fwds[0]
        best_rev   = revs[0]
        best_abs   = 10 ** 9

        for fwd in fwds:
            for rev in revs:
                if fwd.reference_name != rev.reference_name:
                    continue
                if _EXCL_RE.match(fwd.reference_name):
                    continue
                dist, is_cs = _classify_pair(fwd, rev)
                if abs(dist) < best_abs:
                    best_abs   = abs(dist)
                    best_dist  = dist
                    best_is_cs = is_cs
                    best_fwd   = fwd
                    best_rev   = rev

        if best_dist is None or abs(best_dist) > max_dist:
            continue

        # ペア中心: CIRCLE-seq は rev.end と fwd.start の間 (= カットサイト周辺)
        #           Background は fwd.end と rev.start の間 (= フラグメント間ギャップ)
        if best_is_cs:
            center = (best_rev.reference_end + best_fwd.reference_start) // 2
        else:
            center = (best_fwd.reference_end + best_rev.reference_start) // 2

        pairs.append(ReadPair(
            fwd=best_fwd, rev=best_rev,
            center=center, dist=best_dist, is_circleseq=best_is_cs,
        ))

    pairs.sort(key=lambda p: p.center)
    centers = [p.center for p in pairs]
    return pairs, centers


def _get_window_pairs(
    pairs:    List[ReadPair],
    centers:  List[int],
    win_start: int,
    win_end:   int,
) -> List[ReadPair]:
    """center が [win_start, win_end) に含まれるペアを返す。"""
    lo = bisect.bisect_left(centers, win_start)
    hi = bisect.bisect_left(centers, win_end)
    return pairs[lo:hi]


def process_window(
    pairs:       List[ReadPair],
    centers:     List[int],
    win_start:   int,
    win_end:     int,
    max_dist:    int,
    blacklist:   Optional[BlacklistChecker],
    chrom:       str,
    is_guideseq: bool = False,
) -> Tuple[np.ndarray, np.ndarray, int, int, int, int, int]:
    """
    1ウィンドウのリード距離ヒストグラムを構築する。

    ペアは染色体レベルで事前確定済み (_pair_chrom_reads)。
    ペアの center (カットサイト) がウィンドウ内に入るペアのみ集計する。
    両リードが同一ウィンドウに重複することは要求しない。

    Returns
    -------
    (hist_odn, hist_noodn, n_pairs,
     n_minus_odn, n_plus_odn, n_minus_noodn, n_plus_noodn)
    """
    hist_size   = 2 * max_dist + 1
    hist_odn    = np.zeros(hist_size, dtype=np.float32)
    hist_noodn  = np.zeros(hist_size, dtype=np.float32)
    n_minus_odn = n_plus_odn = n_minus_noodn = n_plus_noodn = 0

    window_pairs = _get_window_pairs(pairs, centers, win_start, win_end)
    n_pairs = len(window_pairs)

    for pair in window_pairs:
        dist  = pair.dist
        is_cs = pair.is_circleseq

        if not (-max_dist <= dist <= max_dist):
            continue

        if blacklist is not None:
            span_s = min(pair.fwd.reference_start, pair.rev.reference_start)
            span_e = max(pair.fwd.reference_end,   pair.rev.reference_end)
            if blacklist.is_blacklisted(chrom, span_s, span_e):
                continue

        best_odn = pair.fwd.has_dsodn or pair.rev.has_dsodn

        if is_guideseq and not best_odn:
            hist_noodn[dist + max_dist] += 1
            if is_cs:
                n_minus_noodn += 1
            else:
                n_plus_noodn += 1
        else:
            hist_odn[dist + max_dist] += 1
            if is_cs:
                n_minus_odn += 1
            else:
                n_plus_odn += 1

    return hist_odn, hist_noodn, n_pairs, n_minus_odn, n_plus_odn, n_minus_noodn, n_plus_noodn


# ─────────────────────────────────────────────────────────────────────────────
# 特徴ベクトル構築
# ─────────────────────────────────────────────────────────────────────────────
def build_feature_vector(
    hist_odn:   np.ndarray,            # 正規化前ヒストグラム (ODN あり or CIRCLE-seq 全体)
    gc:         float,
    cas_score:  float,
    max_dist:   int,                   # ヒストグラムの半幅 (center index = max_dist)
    hist_noodn: Optional[np.ndarray] = None,  # GUIDE-seq のみ: ODN なしヒストグラム
) -> np.ndarray:
    """
    特徴ベクトルを構築する。ヒストグラムを minus/plus で分割して独立に正規化する。

    正規化方針:
      minus 側 (distance ≤ 0, index 0..max_dist):
          各ビンを minus 側最大値で除算 → CIRCLE-seq シグナルのスケールを保持
      plus  側 (distance > 0, index max_dist+1..end):
          各ビンを plus  側最大値で除算 → Background のスケールを保持
      両側がゼロ → 全 0 のまま

    全体最大値で正規化すると background (plus) が多い領域で CIRCLE-seq シグナル
    (minus) が圧縮されるため、この分割正規化が必要。

    CIRCLE-seq (hist_noodn=None):
      [hist_odn | gc | cas]  → 503次元 (デフォルト max_dist=250)

    GUIDE-seq (hist_noodn 指定):
      [hist_odn | hist_noodn | gc | cas]  → 1004次元

    chrom_onehot / scaled_pos はベクトルに含めない。
    同一染色体のウィンドウが潜在空間で過剰に近接する問題を避けるため除外。
    """
    def _norm_split(h: np.ndarray) -> np.ndarray:
        """minus 側と plus 側を独立に最大値正規化して結合する。"""
        minus = h[:max_dist + 1].astype(np.float32)   # distance ≤ 0
        plus  = h[max_dist + 1:].astype(np.float32)   # distance > 0
        m_minus = minus.max()
        m_plus  = plus.max()
        if m_minus > 0:
            minus = minus / m_minus
        if m_plus > 0:
            plus = plus / m_plus
        return np.concatenate([minus, plus])

    scalars = np.array([gc, cas_score], dtype=np.float32)

    if hist_noodn is None:
        # CIRCLE-seq: [hist_odn | gc | cas]
        return np.concatenate([_norm_split(hist_odn), scalars])
    else:
        # GUIDE-seq:  [hist_odn | hist_noodn | gc | cas]
        return np.concatenate([_norm_split(hist_odn), _norm_split(hist_noodn), scalars])


# ─────────────────────────────────────────────────────────────────────────────
# 疎行列 I/O ユーティリティ
# ─────────────────────────────────────────────────────────────────────────────
def load_features(npz_path: str) -> np.ndarray:
    """
    sparse npz を読み込み、dense float32 配列に変換して返す。

    学習スクリプト (train_ae.py 等) から呼び出す想定。

    Parameters
    ----------
    npz_path : str
        bam2matrix.py が出力した _features.npz のパス

    Returns
    -------
    np.ndarray, shape (N, feature_dim), dtype float32
    """
    mat = sp.load_npz(npz_path)
    return mat.toarray().astype(np.float32)


def sparse_info(npz_path: str) -> dict:
    """
    npz の形状・疎性・ファイルサイズを返す (データロードせずに確認する用途)。
    """
    mat = sp.load_npz(npz_path)
    nnz = mat.nnz
    total = mat.shape[0] * mat.shape[1]
    return {
        'shape':    mat.shape,
        'nnz':      nnz,
        'density':  nnz / total if total > 0 else 0.0,
        'file_mb':  os.path.getsize(npz_path) / 1e6,
        'dense_mb': total * 4 / 1e6,   # float32 換算
    }


# ─────────────────────────────────────────────────────────────────────────────
# 引数パーサ
# ─────────────────────────────────────────────────────────────────────────────
def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description='CIRCLE-seq/GUIDE-seq BAM → ゲノム領域ベクトル化 (samtools使用)',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    # 必須
    p.add_argument('-i', '--bam',    required=True,
                   help='座標ソート済み BAM ファイル (BAI インデックス必須)')
    p.add_argument('-o', '--output', required=True,
                   help='出力プレフィックス (_features.npy / _meta.tsv を生成)')

    # オプション入力
    p.add_argument('-g', '--genome-dir',
                   help='ゲノム FASTA ディレクトリ (GC 計算用; 省略時 gc=0.5 固定)')
    p.add_argument('--cas-offinder',
                   help='Cas-offinder 出力ファイル (省略時 cas_score=0.0 固定)')
    p.add_argument('--config',
                   help='JSON 設定ファイル (デフォルト値を上書き)')
    p.add_argument('--blacklist', nargs='+', metavar='BED',
                   help='ブラックリスト BED ファイル (複数可, .gz 対応)')
    p.add_argument('--chroms', nargs='+', metavar='CHR',
                   help='処理する染色体を限定 (例: chr1 chrX)')
    p.add_argument('--protocol', choices=['circleseq', 'guideseq'], default=None,
                   help=f'プロトコル種別  [default: {DEFAULTS["protocol"]}]')
    p.add_argument('--oligo', default=None, metavar='SEQ',
                   help='GUIDE-seq dsODN 配列 (省略時は自動検出)。'
                        'circleseq では無視される。')

    # 数値パラメータ (None = 未指定 → config.json またはデフォルト値を使用)
    p.add_argument('--wsize',         type=int, default=None,
                   help=f'ウィンドウサイズ (bp)  [default: {DEFAULTS["wsize"]}]')
    p.add_argument('--max-dist',      type=int, default=None,
                   help=f'ヒストグラム最大距離 (bp)  [default: {DEFAULTS["max_dist"]}]')
    p.add_argument('--min-mapq',      type=int, default=None,
                   help=f'最小 MAPQ  [default: {DEFAULTS["min_mapq"]}]')
    p.add_argument('--cas-threshold', type=int, default=None,
                   help=f'Cas-offinder ミスマッチ閾値  [default: {DEFAULTS["cas_threshold"]}]')
    p.add_argument('--min-reads',     type=int, default=None,
                   help=f'ウィンドウ内の最小リード数  [default: {DEFAULTS["min_reads"]}]')

    p.add_argument('--workers',       type=int, default=None,
                   help='染色体並列ワーカー数  [default: cpu_count]')
    p.add_argument('--pysam-threads', type=int, default=2,
                   help='各ワーカーの pysam BGZF デコンプレッションスレッド数  [default: 2]')

    p.add_argument('--verbose', action='store_true', default=None,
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
# ストリーミングペア形成・ウィンドウ処理
# ─────────────────────────────────────────────────────────────────────────────
def _try_make_pair(r1: ReadInfo, r2: ReadInfo, max_dist: int) -> Optional[ReadPair]:
    """2 リードから ReadPair を生成する。
    同方向・異染色体・距離超過の場合は None を返す。
    """
    if r1.reference_name != r2.reference_name:
        return None
    if _EXCL_RE.match(r1.reference_name):
        return None
    if r1.is_reverse == r2.is_reverse:
        return None
    rev = r1 if r1.is_reverse else r2
    fwd = r2 if r1.is_reverse else r1
    dist, is_cs = _classify_pair(fwd, rev)
    if abs(dist) > max_dist:
        return None
    center = ((rev.reference_end + fwd.reference_start) // 2 if is_cs
              else (fwd.reference_end + rev.reference_start) // 2)
    return ReadPair(fwd=fwd, rev=rev, center=center, dist=dist, is_circleseq=is_cs)


def _merge_sorted(a: List[ReadPair], b: List[ReadPair]) -> List[ReadPair]:
    """center でソート済みの 2 リストを O(n) でマージする。"""
    out: List[ReadPair] = []
    i = j = 0
    while i < len(a) and j < len(b):
        if a[i].center <= b[j].center:
            out.append(a[i]); i += 1
        else:
            out.append(b[j]); j += 1
    out.extend(a[i:])
    out.extend(b[j:])
    return out


def _process_chrom_streaming(
    bam_path:    str,
    chrom:       str,
    chrom_len:   int,
    min_mapq:    int,
    max_dist:    int,
    wsize:       int,
    step:        int,
    min_reads:   int,
    feature_dim: int,
    blacklist:   Optional[BlacklistChecker],
    is_guideseq: bool,
    dsodn:       str,
    dsodn_rc:    str,
    genome:      Optional[GenomeLoader],
    casdb:       Optional[CasOffinderDB],
    all_vectors:  List[np.ndarray],
    all_metadata: List[dict],
    logger:      logging.Logger,
    bam:         Optional[pysam.AlignmentFile] = None,
) -> Tuple[int, int]:
    """
    1 染色体を _CHUNK_SIZE bp 単位でストリーミングしながら、
    ペア形成とウィンドウ処理をパイプライン化する。

    bam が指定された場合は pysam バイナリ読み込みを使用する (5-15x 高速)。
    None の場合は subprocess + テキストパースにフォールバックする。

    設計:
      - pending dict にリードを 1 本ずつ追加し、同 query_name のリードが
        揃った時点でペアを確定する。染色体全体を一括ロードしないため
        メモリ使用量を大幅に削減できる。
      - pair_buf は center 昇順で管理。chunk 読み込みのたびに
        safe_up_to = chunk_end - max_pair_span 未満の center を持つ
        ウィンドウを即時処理・廃棄する (真のパイプライン動作)。

    Returns
    -------
    (n_total_windows, n_used_windows)
    """
    max_pair_span = _MAX_READ_LEN + max_dist   # ペア両端の最大ゲノム距離
    hist_size     = 2 * max_dist + 1

    pending:  Dict[str, ReadInfo] = {}           # query_name → 未ペアリード
    # ── pair_buf を numpy 平行配列で管理 ────────────────────────────────
    # pair_centers : int32  - カットサイト/フラグメント中心座標 (ウィンドウ割当用)
    # pair_dists   : int16  - ヒストグラム距離 ([-max_dist, max_dist] に収まる)
    # pair_flags   : uint8  - bit0=is_circleseq, bit1=has_dsodn
    # pair_span_s  : int32  - min(fwd.start, rev.start) (ブラックリスト判定用)
    # pair_span_e  : int32  - max(fwd.end,   rev.end)   (ブラックリスト判定用)
    pair_centers = np.empty(0, dtype=np.int32)
    pair_dists   = np.empty(0, dtype=np.int16)
    pair_flags   = np.empty(0, dtype=np.uint8)
    pair_span_s  = np.empty(0, dtype=np.int32)
    pair_span_e  = np.empty(0, dtype=np.int32)

    win_cur:  Dict[int, int] = {0: 0, step: step}  # 各 shift の次ウィンドウ先頭
    n_total = n_used = 0

    def _flush_windows(safe_up_to: int) -> None:
        """center < safe_up_to のペアに対してウィンドウを処理し、
        処理済みペアを numpy 配列から除去する。"""
        nonlocal n_total, n_used
        nonlocal pair_centers, pair_dists, pair_flags, pair_span_s, pair_span_e

        for shift in (0, step):
            pos = win_cur[shift]
            while pos + wsize <= safe_up_to and pos < chrom_len:
                win_start = pos
                win_end   = min(pos + wsize, chrom_len)
                center_w  = (win_start + win_end) // 2
                pos      += wsize
                n_total  += 1

                lo = int(np.searchsorted(pair_centers, win_start))
                hi = int(np.searchsorted(pair_centers, win_end))
                n_win_pairs = hi - lo
                if n_win_pairs < min_reads:
                    continue

                sl_dists = pair_dists[lo:hi]   # ビュー (コピーなし)
                sl_flags = pair_flags[lo:hi]

                # ブラックリストフィルタ
                if blacklist is not None:
                    valid = np.array([
                        not blacklist.is_blacklisted(
                            chrom, int(pair_span_s[lo + i]), int(pair_span_e[lo + i]))
                        for i in range(n_win_pairs)
                    ], dtype=bool)
                else:
                    valid = np.ones(n_win_pairs, dtype=bool)

                is_cs   = (sl_flags & 1).astype(bool)
                has_odn = (sl_flags & 2).astype(bool)

                if is_guideseq:
                    odn_mask   = valid & has_odn
                    noodn_mask = valid & ~has_odn
                    hist_odn   = np.bincount(
                        sl_dists[odn_mask].astype(np.int32)   + max_dist,
                        minlength=hist_size).astype(np.float32)
                    hist_noodn = np.bincount(
                        sl_dists[noodn_mask].astype(np.int32) + max_dist,
                        minlength=hist_size).astype(np.float32)
                    n_minus_odn   = int(np.sum(odn_mask   & is_cs))
                    n_plus_odn    = int(np.sum(odn_mask   & ~is_cs))
                    n_minus_noodn = int(np.sum(noodn_mask & is_cs))
                    n_plus_noodn  = int(np.sum(noodn_mask & ~is_cs))
                    n_p = n_minus_odn + n_plus_odn + n_minus_noodn + n_plus_noodn
                else:
                    valid_idx  = sl_dists[valid].astype(np.int32) + max_dist
                    hist_odn   = np.bincount(valid_idx, minlength=hist_size).astype(np.float32)
                    hist_noodn = np.zeros(hist_size, dtype=np.float32)
                    is_cs_v    = is_cs[valid]
                    n_minus_odn   = int(np.sum(is_cs_v))
                    n_plus_odn    = int(np.sum(~is_cs_v))
                    n_minus_noodn = n_plus_noodn = 0
                    n_p = n_minus_odn + n_plus_odn

                if n_p == 0:
                    continue

                gc = 0.5
                if genome:
                    gc = calc_gc(genome.fetch(chrom, win_start, win_end))
                cas_score = 0.0
                if casdb:
                    cas_score = casdb.max_score_in_window(chrom, win_start, win_end)
                scaled_pos = center_w / chrom_len if chrom_len > 0 else 0.0

                vec = build_feature_vector(
                    hist_odn, gc, cas_score, max_dist,
                    hist_noodn=hist_noodn if is_guideseq else None,
                )
                assert vec.shape == (feature_dim,), \
                    f'次元エラー: {vec.shape} != ({feature_dim},)'

                # ヒストグラム最大値を保存 → query_window.py で逆正規化して生カウント復元
                hist_max_minus = int(hist_odn[:max_dist + 1].max())   # CIRCLE-seq 側
                hist_max_plus  = int(hist_odn[max_dist + 1:].max())   # Background 側

                meta: dict = {
                    'idx':            len(all_metadata),
                    'id':             f'{chrom}:{center_w}',
                    'chrom':          chrom,
                    'win_start':      win_start,
                    'win_end':        win_end,
                    'center':         center_w,
                    'shift':          shift,
                    'n_reads':        n_win_pairs,
                    'n_pairs_minus':  n_minus_odn + n_minus_noodn,
                    'n_pairs_plus':   n_plus_odn  + n_plus_noodn,
                    'hist_max_minus': hist_max_minus,
                    'hist_max_plus':  hist_max_plus,
                    'gc_content':     round(gc, 4),
                    'cas_score':      round(cas_score, 4),
                    'scaled_pos':     round(scaled_pos, 6),
                }
                if is_guideseq:
                    meta['n_minus_odn']        = n_minus_odn
                    meta['n_plus_odn']         = n_plus_odn
                    meta['n_minus_noodn']      = n_minus_noodn
                    meta['n_plus_noodn']       = n_plus_noodn
                    meta['hist_max_noodn_minus'] = int(hist_noodn[:max_dist + 1].max())
                    meta['hist_max_noodn_plus']  = int(hist_noodn[max_dist + 1:].max())

                all_vectors.append(vec)
                all_metadata.append(meta)
                n_used += 1

            win_cur[shift] = pos

        # 処理済みペアを廃棄 (numpy スライス代入で参照を前進)
        discard = int(np.searchsorted(pair_centers, safe_up_to))
        if discard > 0:
            pair_centers = pair_centers[discard:]
            pair_dists   = pair_dists[discard:]
            pair_flags   = pair_flags[discard:]
            pair_span_s  = pair_span_s[discard:]
            pair_span_e  = pair_span_e[discard:]

    # ── チャンク単位ストリーミング ────────────────────────────────────────
    for chunk_start in range(0, chrom_len, _CHUNK_SIZE):
        chunk_end = min(chunk_start + _CHUNK_SIZE, chrom_len)
        new_pairs: List[ReadPair] = []

        if bam is not None:
            # ── pysam バイナリモード (高速) ─────────────────────────────
            # pysam の reference_start は 0-based (SAM の 1-based を変換済み)
            # reference_end は CIGAR から算出済み (0-based exclusive)
            try:
                for seg in bam.fetch(chrom, chunk_start, chunk_end):
                    if seg.is_secondary or seg.is_supplementary or seg.is_unmapped:
                        continue
                    if seg.mapping_quality < min_mapq:
                        continue
                    # fetch はオーバーラップするリードも返すため start でチャンク帰属を確定
                    if not (chunk_start <= seg.reference_start < chunk_end):
                        continue
                    seq = (seg.query_sequence or '').upper()
                    r = ReadInfo(
                        query_name      = seg.query_name,
                        flag            = seg.flag,
                        reference_name  = seg.reference_name,
                        reference_start = seg.reference_start,
                        reference_end   = seg.reference_end,
                        mapping_quality = seg.mapping_quality,
                        has_dsodn       = bool(dsodn) and (
                            dsodn in seq or dsodn_rc in seq),
                    )
                    qname = r.query_name
                    if qname in pending:
                        other = pending.pop(qname)
                        pair  = _try_make_pair(r, other, max_dist)
                        if pair is not None:
                            new_pairs.append(pair)
                    else:
                        pending[qname] = r
            except (ValueError, KeyError) as exc:
                logger.debug(f'  pysam fetch error on {chrom}:{chunk_start}-{chunk_end}: {exc}')

        else:
            # ── subprocess テキストモード (フォールバック) ──────────────
            # samtools は 1-based; 左端 +1, 右端はそのまま (inclusive)
            region = f'{chrom}:{chunk_start + 1}-{chunk_end}'
            cmd = ['samtools', 'view', bam_path, region]
            with subprocess.Popen(cmd, stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL, text=True) as proc:
                for line in proc.stdout:
                    r = _parse_sam_line(line.rstrip('\n'), dsodn=dsodn, dsodn_rc=dsodn_rc)
                    if r is None or r.is_secondary or r.is_supplementary or r.is_unmapped:
                        continue
                    if r.mapping_quality < min_mapq:
                        continue
                    if not (chunk_start <= r.reference_start < chunk_end):
                        continue
                    qname = r.query_name
                    if qname in pending:
                        other = pending.pop(qname)
                        pair  = _try_make_pair(r, other, max_dist)
                        if pair is not None:
                            new_pairs.append(pair)
                    else:
                        pending[qname] = r

        # max_pair_span より前の pending を削除 (mate が来ることはない)
        stale_threshold = chunk_end - max_pair_span
        for q in [k for k, rv in pending.items()
                  if rv.reference_start < stale_threshold]:
            del pending[q]

        # 新ペアを numpy 配列に変換して center 昇順でマージ
        if new_pairs:
            nc = len(new_pairs)
            nc_arr = np.empty(nc, dtype=np.int32)
            nd_arr = np.empty(nc, dtype=np.int16)
            nf_arr = np.empty(nc, dtype=np.uint8)
            ns_arr = np.empty(nc, dtype=np.int32)
            ne_arr = np.empty(nc, dtype=np.int32)
            for i, p in enumerate(new_pairs):
                nc_arr[i] = p.center
                nd_arr[i] = p.dist
                nf_arr[i] = (1 if p.is_circleseq else 0) | (
                             2 if (p.fwd.has_dsodn or p.rev.has_dsodn) else 0)
                ns_arr[i] = min(p.fwd.reference_start, p.rev.reference_start)
                ne_arr[i] = max(p.fwd.reference_end,   p.rev.reference_end)

            # chunk 内はほぼ座標順 → argsort (timsort) が高速
            idx = np.argsort(nc_arr, kind='stable')
            nc_arr, nd_arr, nf_arr, ns_arr, ne_arr = (
                nc_arr[idx], nd_arr[idx], nf_arr[idx], ns_arr[idx], ne_arr[idx])

            # 既存配列 (ソート済み) と concat → 全体を再ソート
            # 2つのソート済み配列の concat → timsort が O(n) に近い動作
            pair_centers = np.concatenate([pair_centers, nc_arr])
            pair_dists   = np.concatenate([pair_dists,   nd_arr])
            pair_flags   = np.concatenate([pair_flags,   nf_arr])
            pair_span_s  = np.concatenate([pair_span_s,  ns_arr])
            pair_span_e  = np.concatenate([pair_span_e,  ne_arr])

            idx = np.argsort(pair_centers, kind='stable')
            pair_centers = pair_centers[idx]
            pair_dists   = pair_dists[idx]
            pair_flags   = pair_flags[idx]
            pair_span_s  = pair_span_s[idx]
            pair_span_e  = pair_span_e[idx]

        # 確定済みウィンドウを処理
        # center < safe_up_to のペアは全て確定 (mate は必ず chunk_end 以内に存在)
        safe_up_to = max(0, chunk_end - max_pair_span)
        if safe_up_to > 0:
            _flush_windows(safe_up_to)

        logger.debug(
            f'  {chrom}: chunk {chunk_start // _CHUNK_SIZE}'
            f' [{chunk_start // 1_000_000}-{chunk_end // 1_000_000} Mb]  '
            f'pair_buf={len(pair_centers):,}  pending={len(pending):,}'
        )

    # 最終フラッシュ: 残り全ウィンドウ
    _flush_windows(chrom_len + 1)
    return n_total, n_used


# ─────────────────────────────────────────────────────────────────────────────
# 染色体単位ワーカー (multiprocessing.Pool 用トップレベル関数)
# ─────────────────────────────────────────────────────────────────────────────
def _chrom_worker(task: dict) -> dict:
    """
    1 染色体を処理して (chrom, n_total, n_used, vectors, metadata) を返す。
    Pool ワーカーとして呼ばれるため、必要なリソースをすべて自前で構築する。
    pysam.AlignmentFile は各ワーカーが独立してオープンする。
    """
    logging.basicConfig(
        level=logging.INFO,
        format='%(asctime)s [%(levelname)s] %(message)s',
        datefmt='%H:%M:%S',
    )
    logger = logging.getLogger('bam2matrix')

    chrom     = task['chrom']
    bam_path  = task['bam_path']    # subprocess フォールバック用 (元の BAM)
    eff_path  = task['eff_path']    # pysam で開く BAM (修正済みの場合は tmp)

    bam: Optional[pysam.AlignmentFile] = None
    try:
        bam = pysam.AlignmentFile(eff_path, 'rb', threads=task.get('pysam_threads', 2))
    except Exception:
        bam = None  # subprocess フォールバック

    genome: Optional[GenomeLoader] = None
    if task.get('genome_dir'):
        genome = GenomeLoader(task['genome_dir'], logger)

    blacklist: Optional[BlacklistChecker] = None
    if task.get('blacklist_paths'):
        blacklist = BlacklistChecker(task['blacklist_paths'], logger)

    casdb: Optional[CasOffinderDB] = None
    if task.get('cas_offinder_path'):
        casdb = CasOffinderDB(task['cas_offinder_path'], task['cas_threshold'], logger)

    vectors:  List[np.ndarray] = []
    metadata: List[dict]       = []

    try:
        n_total, n_used = _process_chrom_streaming(
            bam_path    = bam_path,
            chrom       = chrom,
            chrom_len   = task['chrom_len'],
            min_mapq    = task['min_mapq'],
            max_dist    = task['max_dist'],
            wsize       = task['wsize'],
            step        = task['step'],
            min_reads   = task['min_reads'],
            feature_dim = task['feature_dim'],
            blacklist   = blacklist,
            is_guideseq = task['is_guideseq'],
            dsodn       = task['dsodn'],
            dsodn_rc    = task['dsodn_rc'],
            genome      = genome,
            casdb       = casdb,
            all_vectors  = vectors,
            all_metadata = metadata,
            logger      = logger,
            bam         = bam,
        )
    finally:
        if bam is not None:
            bam.close()

    return {
        'chrom':    chrom,
        'n_total':  n_total,
        'n_used':   n_used,
        'vectors':  vectors,
        'metadata': metadata,
    }


# ─────────────────────────────────────────────────────────────────────────────
# メイン処理
# ─────────────────────────────────────────────────────────────────────────────
def main():
    cli_args = parse_args()
    json_cfg = load_json_config(cli_args.config)
    params   = resolve_params(cli_args, json_cfg)

    logger = setup_logger(bool(params.get('verbose', False)))
    _check_samtools(logger)

    wsize         = int(params['wsize'])
    max_dist      = int(params['max_dist'])
    min_mapq      = int(params['min_mapq'])
    cas_threshold = int(params['cas_threshold'])
    min_reads     = int(params['min_reads'])
    protocol      = str(params.get('protocol', 'circleseq')).lower()
    step          = wsize // 2
    is_guideseq   = (protocol == 'guideseq')

    hist_size = 2 * max_dist + 1
    # CIRCLE-seq: [hist_odn | gc | cas | chrom_oh | pos]
    # GUIDE-seq:  [hist_odn | hist_noodn | gc | cas | chrom_oh | pos]
    n_hist      = 2 if is_guideseq else 1
    feature_dim = hist_size * n_hist + 2   # hist + gc + cas (chrom_onehot/scaled_pos は除外)

    logger.info('=' * 60)
    logger.info(f'BAM          : {cli_args.bam}')
    logger.info(f'protocol     : {protocol}')
    logger.info(f'genome_dir   : {params.get("genome_dir") or "(未指定 → gc=0.5)"}')
    logger.info(f'cas-offinder : {params.get("cas_offinder") or "(未指定 → score=0.0)"}')
    logger.info(f'config       : {cli_args.config or "(なし)"}')
    logger.info(f'output       : {cli_args.output}')
    logger.info(f'wsize={wsize}  step={step}  max_dist={max_dist}  '
                f'hist_size={hist_size}  feature_dim={feature_dim}')
    logger.info(f'min_mapq={min_mapq}  cas_threshold={cas_threshold}  '
                f'min_reads={min_reads}')
    logger.info('=' * 60)

    # ── GUIDE-seq: dsODN 解決 ─────────────────────────────────────────────
    dsodn    = ''
    dsodn_rc = ''
    if is_guideseq:
        raw_oligo = (params.get('oligo') or '').strip().upper()
        if raw_oligo:
            dsodn = raw_oligo
            logger.info(f'dsODN (手動指定): {dsodn}  ({len(dsodn)} bp)')
        else:
            logger.info('dsODN 自動検出中...')
            dsodn = estimate_dsodn(cli_args.bam, logger)

        if not dsodn:
            logger.error('dsODN を検出できませんでした。--oligo で手動指定してください。')
            sys.exit(1)
        if len(dsodn) <= _DSODN_MIN_LEN:
            logger.error(
                f'検出された dsODN が短すぎます: "{dsodn}" ({len(dsodn)} bp)。'
                f'{_DSODN_MIN_LEN} bp 以下はデータ不正とみなします。'
                '正しい BAM ファイルか --oligo 指定を確認してください。'
            )
            sys.exit(1)
        dsodn_rc = _revcomp(dsodn)
        logger.info(f'dsODN: {dsodn}  RC: {dsodn_rc}  ({len(dsodn)} bp)')

    # ── 外部リソースの準備 ────────────────────────────────────────────────
    genome: Optional[GenomeLoader] = None
    if params.get('genome_dir'):
        genome = GenomeLoader(params['genome_dir'], logger)

    blacklist: Optional[BlacklistChecker] = None
    if params.get('blacklist'):
        blacklist = BlacklistChecker(params['blacklist'], logger)

    casdb: Optional[CasOffinderDB] = None
    if params.get('cas_offinder'):
        casdb = CasOffinderDB(params['cas_offinder'], cas_threshold, logger)

    # ── BAM ヘッダから染色体一覧を取得 (samtools 使用) ───────────────────
    logger.info('BAM ヘッダ解析中 (samtools view -H)...')
    all_chroms: List[Tuple[str, int]] = [
        (sn, ln) for sn, ln in get_bam_chroms(cli_args.bam, logger)
        if sn in CHROM_NUMBER and not _EXCL_RE.match(sn)
    ]

    if params.get('chroms'):
        limit = set(params['chroms'])
        all_chroms = [(c, l) for c, l in all_chroms if c in limit]

    if not all_chroms:
        logger.error('処理対象の染色体がありません。BAM ヘッダを確認してください。')
        sys.exit(1)

    logger.info(f'処理対象染色体 ({len(all_chroms)}本): '
                f'{[c for c, _ in all_chroms]}')

    # ── pysam ヘッダ検証 (必要なら一時 BAM 作成) ────────────────────────
    eff_bam_path, tmp_bam_path = _open_bam_safe(cli_args.bam, logger)
    if tmp_bam_path:
        logger.info(f'ヘッダ修正済み一時 BAM を使用: {tmp_bam_path}')

    # ── 染色体タスクを構築してマルチプロセス走査 ────────────────────────
    n_workers = min(
        len(all_chroms),
        cli_args.workers if cli_args.workers else (os.cpu_count() or 1),
    )
    pysam_threads = cli_args.pysam_threads
    logger.info(
        f'並列ワーカー数: {n_workers}  '
        f'pysam_threads/worker: {pysam_threads}  '
        f'(染色体数: {len(all_chroms)})'
    )

    tasks = [
        dict(
            bam_path        = cli_args.bam,
            eff_path        = eff_bam_path,
            chrom           = chrom,
            chrom_len       = chrom_len,
            min_mapq        = min_mapq,
            max_dist        = max_dist,
            wsize           = wsize,
            step            = step,
            min_reads       = min_reads,
            feature_dim     = feature_dim,
            is_guideseq     = is_guideseq,
            dsodn           = dsodn,
            dsodn_rc        = dsodn_rc,
            genome_dir        = params.get('genome_dir'),
            blacklist_paths   = params.get('blacklist'),
            cas_offinder_path = params.get('cas_offinder'),
            cas_threshold     = cas_threshold,
            pysam_threads     = pysam_threads,
        )
        for chrom, chrom_len in all_chroms
    ]

    chrom_order = {c: i for i, (c, _) in enumerate(all_chroms)}
    all_vectors:  List[np.ndarray] = []
    all_metadata: List[dict]       = []
    n_total = n_used = 0

    try:
        if n_workers == 1:
            results = [_chrom_worker(t) for t in tasks]
        else:
            with multiprocessing.Pool(n_workers) as pool:
                results = pool.map(_chrom_worker, tasks)
    finally:
        if tmp_bam_path:
            for p in [tmp_bam_path, tmp_bam_path + '.bai']:
                try:
                    os.unlink(p)
                except OSError:
                    pass

    # 染色体順にソートして集約 (並列完了順は不定)
    results.sort(key=lambda r: chrom_order[r['chrom']])
    for r in results:
        logger.info(f"  {r['chrom']}: 有効ウィンドウ {r['n_used']}")
        n_total += r['n_total']
        n_used  += r['n_used']
        for meta in r['metadata']:
            meta['idx'] = len(all_metadata)  # 行インデックスを再付番
            all_metadata.append(meta)
        all_vectors.extend(r['vectors'])

    logger.info(
        f'走査完了: 総ウィンドウ={n_total:,}  '
        f'有効ウィンドウ={n_used:,}  '
        f'スキップ={n_total - n_used:,}'
    )

    if not all_vectors:
        logger.error(
            '有効ウィンドウが 0 件でした。'
            'BAI インデックスの有無・染色体名・MAPQ 閾値を確認してください。'
        )
        sys.exit(1)

    # ── 出力 ─────────────────────────────────────────────────────────────
    out_dir = os.path.dirname(cli_args.output) or '.'
    os.makedirs(out_dir, exist_ok=True)

    # dense → sparse CSR 変換して npz 保存 (内部 zlib 圧縮)
    feature_matrix = np.stack(all_vectors)
    sparse_matrix  = sp.csr_matrix(feature_matrix)
    out_npz = cli_args.output + '_features.npz'
    sp.save_npz(out_npz, sparse_matrix)

    density        = feature_matrix.astype(bool).sum() / feature_matrix.size
    size_dense_mb  = feature_matrix.nbytes / 1e6
    size_sparse_mb = os.path.getsize(out_npz) / 1e6

    meta_df = pd.DataFrame(all_metadata)
    out_tsv = cli_args.output + '_meta.tsv'
    meta_df.to_csv(out_tsv, sep='\t', index=False)

    # パラメータ JSON (次元情報・実行条件・ファイル形式を記録)
    out_base    = os.path.basename(cli_args.output)
    params_path = os.path.join(out_dir, out_base + '_params.json')

    # feature_layout: プロトコルに応じたインデックスを記録
    if is_guideseq:
        fl = {
            'hist_odn':   f'[0:{hist_size}]  distance -max_dist〜+max_dist (dsODN あり)',
            'hist_noodn': f'[{hist_size}:{hist_size*2}]  distance -max_dist〜+max_dist (dsODN なし)',
            'gc_content': f'[{hist_size*2}]',
            'cas_score':  f'[{hist_size*2 + 1}]',
        }
        meta_cols = {
            'n_reads':       'ウィンドウ内の全リード数',
            'n_pairs_minus': 'CIRCLE-seq配置ペア数 (合計, 負距離)',
            'n_pairs_plus':  'Background配置ペア数 (合計, 正距離)',
            'n_minus_odn':   'CIRCLE-seq配置ペア数 (dsODN あり)',
            'n_plus_odn':    'Background配置ペア数 (dsODN あり)',
            'n_minus_noodn': 'CIRCLE-seq配置ペア数 (dsODN なし)',
            'n_plus_noodn':  'Background配置ペア数 (dsODN なし)',
        }
    else:
        fl = {
            'histogram':  f'[0:{hist_size}]  distance -max_dist〜+max_dist',
            'gc_content': f'[{hist_size}]',
            'cas_score':  f'[{hist_size + 1}]',
        }
        meta_cols = {
            'n_reads':       'ウィンドウ内の全リード数',
            'n_pairs_minus': 'CIRCLE-seq配置ペア数 (負距離, ←rev…fwd→)',
            'n_pairs_plus':  'Background配置ペア数 (正距離, fwd→…←rev)',
        }

    save_params: dict = {
        'bam':             cli_args.bam,
        'protocol':        protocol,
        'genome_dir':      params.get('genome_dir'),
        'cas_offinder':    params.get('cas_offinder'),
        'blacklist':       params.get('blacklist'),
        'output':          cli_args.output,
        'features_file':   out_npz,
        'features_format': 'scipy_sparse_csr_npz',
        'wsize':           wsize,
        'step':            step,
        'max_dist':        max_dist,
        'min_mapq':        min_mapq,
        'cas_threshold':   cas_threshold,
        'min_reads':       min_reads,
        'hist_size':       hist_size,
        'feature_dim':     feature_dim,
        'n_windows':       n_used,
        'density':         round(float(density), 4),
        'chroms':          [c for c, _ in all_chroms],
        'feature_layout':  fl,
        'meta_columns':    meta_cols,
    }
    if is_guideseq:
        save_params['dsodn_sequence'] = dsodn
        save_params['dsodn_length']   = len(dsodn)

    with open(params_path, 'w', encoding='utf-8') as f:
        json.dump(save_params, f, ensure_ascii=False, indent=2)

    logger.info('─' * 60)
    logger.info(f'特徴量 (sparse): {out_npz}  shape={feature_matrix.shape}  '
                f'density={density:.3f}')
    logger.info(f'  dense 換算  : {size_dense_mb:.1f} MB → sparse: {size_sparse_mb:.1f} MB  '
                f'({size_dense_mb / size_sparse_mb:.1f}x 圧縮)')
    logger.info(f'  読み込み    : X = load_features("{out_npz}")')
    logger.info(f'メタデータ     : {out_tsv}  ({len(meta_df)} 行)')
    logger.info(f'パラメータ JSON: {params_path}')
    logger.info(f'特徴次元数     : {feature_dim}  '
                f'({"hist×2" if is_guideseq else "hist"}={hist_size * n_hist}, '
                f'gc=1, cas=1)')
    if is_guideseq:
        logger.info(f'dsODN          : {dsodn}  ({len(dsodn)} bp)')
    logger.info('完了')

    if genome:
        genome.close()


if __name__ == '__main__':
    main()
