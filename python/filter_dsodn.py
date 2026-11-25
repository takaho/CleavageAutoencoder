#!/usr/bin/env python3
"""
filter_dsodn.py  -  dsODN を含むリードペアのみを抽出する BAM フィルタスクリプト

dsODN 配列は BAM から自動検出する (--dsODN auto)。手動指定も可能。
入力 BAM はリード名順 (name-sorted) であること。
BAM の読み書きは samtools view 経由で行うため、pysam に依存しない。

Usage:
    python filter_dsodn.py sample1.bam sample2.bam [-o OUTPUT_DIR]
    python filter_dsodn.py *.bam --format bed
    python filter_dsodn.py *.bam --format bw -w 10
    python filter_dsodn.py *.bam --dsODN TTAATTGAGTTGTCATATGTTAATAACGGT

出力 (--format bam, デフォルト):
    {OUTPUT_DIR}/{basename}.bam   : dsODN を含むリードのみの BAM (name-sorted)

出力 (--format bed):
    {OUTPUT_DIR}/{stem}.bed       : dsODN を含むペアのスパン (BED6)

出力 (--format bw):
    {OUTPUT_DIR}/{stem}.bw        : dsODN を含むペアのミッドポイント密度 (bigWig)
                                    ウィンドウサイズは -w で指定 (デフォルト 10 bp)

共通出力:
    {OUTPUT_DIR}/stats.tsv        : dsODN 配列・ペア数統計
"""

import argparse
import logging
import os
import re
import subprocess
import sys
from typing import Dict, Optional

import numpy as np


# ─────────────────────────────────────────────────────────────────────────────
# 定数
# ─────────────────────────────────────────────────────────────────────────────
_MIN_PROBE_ENTROPY = 1.0   # make_ae_input.py と同値
_DEFAULT_WINDOW    = 10    # bigWig デフォルトウィンドウサイズ (bp)

# CIGAR 解析: リファレンスを消費する演算子
_CIGAR_REF_OPS = frozenset('MDN=X')
_CIGAR_PAT     = re.compile(r'(\d+)([MIDNSHP=X])')


# ─────────────────────────────────────────────────────────────────────────────
# SAM レコード
# ─────────────────────────────────────────────────────────────────────────────
class SamRecord:
    """samtools view の 1 行 (SAM フォーマット) から生成する最小レコード。"""

    __slots__ = (
        'query_name', 'flag', 'reference_name',
        'reference_start', 'reference_end',
        'mapping_quality', 'query_sequence',
        'is_reverse', 'is_unmapped', 'is_secondary', 'is_supplementary',
        '_raw',
    )

    def __init__(self, line: str) -> None:
        self._raw = line                          # 元の SAM 行 (改行込み)
        f = line.split('\t', 10)
        flag = int(f[1])
        rname = f[2]
        cigar = f[5]
        seq   = f[9]

        self.query_name       = f[0]
        self.flag             = flag
        self.reference_name   = rname if rname != '*' else None
        self.mapping_quality  = int(f[4])
        self.query_sequence   = seq   if seq   != '*' else None
        self.is_reverse       = bool(flag & 16)
        self.is_unmapped      = bool(flag & 4)
        self.is_secondary     = bool(flag & 256)
        self.is_supplementary = bool(flag & 2048)

        if self.is_unmapped or rname == '*':
            self.reference_start = 0
            self.reference_end   = 0
        else:
            pos = int(f[3]) - 1          # SAM は 1-based → 0-based に変換
            ref_len = sum(
                int(n) for n, op in _CIGAR_PAT.findall(cigar)
                if op in _CIGAR_REF_OPS
            )
            self.reference_start = pos
            self.reference_end   = pos + ref_len


# ─────────────────────────────────────────────────────────────────────────────
# samtools ヘルパー
# ─────────────────────────────────────────────────────────────────────────────
def _get_header_text(bam_path: str) -> str:
    """samtools view -H で BAM ヘッダーを文字列として取得する。"""
    result = subprocess.run(
        ['samtools', 'view', '-H', bam_path],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f'samtools view -H が失敗しました: {result.stderr.strip()}'
        )
    return result.stdout


def _dedup_hd(header_text: str) -> str:
    """@HD 行が複数ある場合、最初の 1 行のみ残して返す。"""
    lines: list = []
    seen_hd = False
    for line in header_text.splitlines():
        if line.startswith('@HD'):
            if seen_hd:
                continue
            seen_hd = True
        lines.append(line)
    return '\n'.join(lines) + '\n' if lines else ''


def _chrom_sizes_from_header(header_text: str) -> Dict[str, int]:
    """ヘッダーテキストの @SQ 行から染色体名→長さの辞書を返す (出現順を保持)。"""
    sizes: Dict[str, int] = {}
    for line in header_text.splitlines():
        if not line.startswith('@SQ'):
            continue
        fields: Dict[str, str] = {}
        for token in line.split('\t')[1:]:
            if ':' in token:
                k, v = token.split(':', 1)
                fields[k] = v
        if 'SN' in fields and 'LN' in fields:
            sizes[fields['SN']] = int(fields['LN'])
    return sizes


def _open_reader(bam_path: str) -> subprocess.Popen:
    """samtools view でリードを SAM テキストとして読み出す Popen を返す。"""
    return subprocess.Popen(
        ['samtools', 'view', bam_path],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        text=True,
    )


# ─────────────────────────────────────────────────────────────────────────────
# 配列ユーティリティ
# ─────────────────────────────────────────────────────────────────────────────
def revcomp(seq: str) -> str:
    return seq.upper().translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def _base_entropy(seq: str) -> float:
    """塩基組成の Shannon エントロピー (0〜2 bits)。有効塩基 (ACGT) のみ対象。"""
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


# ─────────────────────────────────────────────────────────────────────────────
# dsODN 自動検出 (make_ae_input.py の estimate_dsODN と同一ロジック)
# ─────────────────────────────────────────────────────────────────────────────
def estimate_dsODN(bam_path: str, **kwargs):
    """BAM をサンプリングして dsODN 配列を自動推定する。

    Returns SimpleNamespace with:
        sequence      (str)   : 推定 dsODN 配列
        length        (int)   : 推定長 (bp)
        probe_entropy (float) : プローブ配列の塩基組成エントロピー (bits)
        seq_entropy   (float) : 最終推定配列の塩基組成エントロピー (bits)
    """
    import types as _types

    probe_size = kwargs.get('probe_size', 8)
    test_size  = kwargs.get('limit', 100_000)
    span       = kwargs.get('maxlength', 50)
    logger     = kwargs.get('logger') or logging.getLogger(__name__)

    counts = np.zeros((4, span), dtype=np.int32)
    b2n = {'A': 0, 'C': 1, 'G': 2, 'T': 3}

    # ── Pass 1: プローブ候補収集 ──────────────────────────────────────────────
    probes: Dict[str, int] = {}
    logger.info(f'dsODN プローブ探索中: {bam_path}')
    proc = _open_reader(bam_path)
    try:
        n = 0
        for line in proc.stdout:
            seq = SamRecord(line).query_sequence
            if not seq or len(seq) < probe_size:
                continue
            p = seq[:probe_size].upper()
            probes[p] = probes.get(p, 0) + 1
            n += 1
            if n >= 10_000:
                break
    finally:
        proc.stdout.close()
        proc.terminate()
        proc.wait()

    if not probes:
        raise RuntimeError('dsODN 自動検出に失敗: リードが少なすぎます')

    sorted_probes = sorted(probes.items(), key=lambda x: x[1], reverse=True)
    estimated_probe = None
    for probe_seq, cnt in sorted_probes:
        h = _base_entropy(probe_seq)
        if h >= _MIN_PROBE_ENTROPY:
            estimated_probe = probe_seq
            logger.info(f'プローブ決定: {probe_seq}  (count={cnt}, entropy={h:.2f} bits)')
            break

    if estimated_probe is None:
        estimated_probe = max(probes.keys(), key=_base_entropy)
        h = _base_entropy(estimated_probe)
        logger.warning(
            f'エントロピー閾値 ({_MIN_PROBE_ENTROPY:.1f} bits) を満たすプローブなし。'
            f'最高エントロピー候補を使用: {estimated_probe} (entropy={h:.2f} bits)'
        )
    probe_entropy = _base_entropy(estimated_probe)

    # ── Pass 2: 位置ごとの塩基カウント集計 ───────────────────────────────────
    logger.info('dsODN 長推定中...')
    proc = _open_reader(bam_path)
    try:
        n = 0
        for line in proc.stdout:
            seq = SamRecord(line).query_sequence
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
    finally:
        proc.stdout.close()
        proc.terminate()
        proc.wait()

    # ── 位置エントロピーを計算 ────────────────────────────────────────────────
    n_nucs = np.sum(counts, axis=0)
    n_nucs[n_nucs == 0] = 1
    ratio = counts / n_nucs
    pos_entropy = np.zeros(span)
    for i in range(probe_size, span - 1):
        if counts[:, i].min() == 0:
            pos_entropy[i] = 0.0
        else:
            p = ratio[:, i]
            pos_entropy[i] = float(np.sum(-p * np.log2(p)))

    # ── 位置エントロピーの急増点を dsODN 末端と判定 ──────────────────────────
    diff = pos_entropy[1:span] - pos_entropy[:span - 1]
    estimated_length = int(np.argmax(diff)) + 1
    dmax = 0.0
    for i in range(probe_size, span - 1):
        if pos_entropy[i + 1] > 0.75 and diff[i] > dmax:
            dmax = diff[i]
            estimated_length = i + 1

    # ── 最頻塩基で配列再構築 ──────────────────────────────────────────────────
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
            f'単純繰り返し配列の可能性。--dsODN で手動指定を検討してください。'
        )

    return _types.SimpleNamespace(
        sequence=sequence,
        length=int(estimated_length),
        probe_entropy=probe_entropy,
        seq_entropy=seq_entropy,
    )


# ─────────────────────────────────────────────────────────────────────────────
# dsODN チェック
# ─────────────────────────────────────────────────────────────────────────────
def _group_has_dsODN(reads: list, oligo: str, oligo_r: str) -> bool:
    """グループ内のいずれかのリードが dsODN (または逆相補) を含むか確認する。"""
    for read in reads:
        seq = read.query_sequence or ''
        if oligo in seq or oligo_r in seq:
            return True
    return False


# ─────────────────────────────────────────────────────────────────────────────
# BAM フォーマット出力 (ストリーミング処理)
# ─────────────────────────────────────────────────────────────────────────────
def filter_to_bam(
    bam_path: str,
    out_path: str,
    dsodn: str,
    logger: logging.Logger,
) -> Dict[str, int]:
    """
    name-sorted BAM をストリーミング処理し、dsODN を含むグループのリードのみを
    出力 BAM に書き込む。

    読み書きともに samtools view を使用するため pysam に依存しない。
    入力 BAM ヘッダーの @HD 重複行は除去してから出力 BAM に書き込む。

    Returns: {'n_with_dsodn', 'n_without_dsodn', 'n_reads_written'}
    """
    dsodn_rc = revcomp(dsodn)

    # ヘッダー取得・@HD 重複除去
    header_text  = _get_header_text(bam_path)
    clean_header = _dedup_hd(header_text)

    n_with = n_without = n_reads = n_groups = 0

    with open(out_path, 'wb') as out_file:
        writer = subprocess.Popen(
            ['samtools', 'view', '-b', '-'],
            stdin=subprocess.PIPE,
            stdout=out_file,
            stderr=subprocess.DEVNULL,
            text=True,
        )
        try:
            writer.stdin.write(clean_header)

            reader = _open_reader(bam_path)
            try:
                current_name: Optional[str] = None
                group: list = []

                def flush_group() -> None:
                    nonlocal n_with, n_without, n_reads, n_groups
                    if not group:
                        return
                    n_groups += 1
                    if n_groups % 100_000 == 0:
                        logger.info(
                            f'  {n_groups:>8,} グループ処理済み  '
                            f'dsODN あり={n_with:,}  なし={n_without:,}'
                        )
                    if _group_has_dsODN(group, dsodn, dsodn_rc):
                        for r in group:
                            writer.stdin.write(r._raw)
                        n_with += 1
                        n_reads += len(group)
                    else:
                        n_without += 1

                for line in reader.stdout:
                    rec = SamRecord(line)
                    if rec.query_name != current_name:
                        flush_group()
                        current_name = rec.query_name
                        group = []
                    group.append(rec)
                flush_group()
            finally:
                reader.stdout.close()
                reader.wait()
        finally:
            writer.stdin.close()
            writer.wait()

    return {
        'n_with_dsodn':    n_with,
        'n_without_dsodn': n_without,
        'n_reads_written': n_reads,
    }


# ─────────────────────────────────────────────────────────────────────────────
# BED フォーマット出力 (ストリーミング処理)
# ─────────────────────────────────────────────────────────────────────────────
def filter_to_bed(
    bam_path: str,
    out_path: str,
    dsodn: str,
    logger: logging.Logger,
) -> Dict[str, int]:
    """
    name-sorted BAM をストリーミング処理し、dsODN を含むグループのスパンを
    BED6 形式で即座に書き出す。全ペアをメモリに保持しない。

    座標は primary かつ mapped なリードの min(start) / max(end) で決定する。
    primary reads が複数染色体にマップするグループはスキップする。

    Returns: {'n_with_dsodn', 'n_without_dsodn', 'n_skipped_multichrom'}
    """
    dsodn_rc = revcomp(dsodn)
    n_with = n_without = n_skip_mc = n_groups = n_entries = 0

    with open(out_path, 'w') as bed_out:
        reader = _open_reader(bam_path)
        try:
            current_name: Optional[str] = None
            group: list = []

            def flush_group() -> None:
                nonlocal n_with, n_without, n_skip_mc, n_groups, n_entries
                if not group:
                    return
                n_groups += 1
                if n_groups % 100_000 == 0:
                    logger.info(
                        f'  {n_groups:>8,} グループ処理済み  '
                        f'dsODN あり={n_with:,}  なし={n_without:,}'
                    )
                if not _group_has_dsODN(group, dsodn, dsodn_rc):
                    n_without += 1
                    return

                primary = [
                    r for r in group
                    if not r.is_secondary and not r.is_supplementary and not r.is_unmapped
                ]
                if not primary:
                    n_with += 1
                    return

                chroms = {r.reference_name for r in primary}
                if len(chroms) > 1:
                    n_skip_mc += 1
                    n_with += 1
                    return

                chrom = next(iter(chroms))
                start = min(r.reference_start for r in primary)
                end   = max(r.reference_end   for r in primary)
                bed_out.write(f'{chrom}\t{start}\t{end}\t{group[0].query_name}\t0\t.\n')
                n_with += 1
                n_entries += 1

            for line in reader.stdout:
                rec = SamRecord(line)
                if rec.query_name != current_name:
                    flush_group()
                    current_name = rec.query_name
                    group = []
                group.append(rec)
            flush_group()
        finally:
            reader.stdout.close()
            reader.wait()

    logger.info(f'BED 書き込み完了: {out_path}  ({n_entries:,} エントリ)')
    return {
        'n_with_dsodn':         n_with,
        'n_without_dsodn':      n_without,
        'n_skipped_multichrom': n_skip_mc,
    }


# ─────────────────────────────────────────────────────────────────────────────
# bigWig フォーマット出力 (染色体ごとバッファ処理)
# ─────────────────────────────────────────────────────────────────────────────
def filter_to_bigwig(
    bam_path: str,
    out_path: str,
    dsodn: str,
    window_size: int,
    logger: logging.Logger,
) -> Dict[str, int]:
    """
    name-sorted BAM をストリーミング処理し、dsODN を含むペアのミッドポイントを
    染色体ごとのウィンドウカウント配列に蓄積してから bigWig を書き出す。

    各ウィンドウの値はそのウィンドウ内にミッドポイントが含まれるペア数 (float)。
    ゼロカウントのウィンドウは省略する。
    pyBigWig ライブラリが必要 (pip install pyBigWig)。

    Returns: {'n_with_dsodn', 'n_without_dsodn', 'n_skipped_multichrom'}
    """
    try:
        import pyBigWig
    except ImportError:
        raise RuntimeError(
            'bigWig 出力には pyBigWig が必要です。\n'
            '  pip install pyBigWig'
        )

    # BAM ヘッダーから染色体サイズを取得し、染色体ごとのカウント配列を確保
    header_text = _get_header_text(bam_path)
    chrom_sizes = _chrom_sizes_from_header(header_text)
    chrom_buf: Dict[str, np.ndarray] = {
        chrom: np.zeros((size + window_size - 1) // window_size, dtype=np.int32)
        for chrom, size in chrom_sizes.items()
    }

    dsodn_rc = revcomp(dsodn)
    n_with = n_without = n_skip_mc = n_groups = 0

    reader = _open_reader(bam_path)
    try:
        current_name: Optional[str] = None
        group: list = []

        def flush_group() -> None:
            nonlocal n_with, n_without, n_skip_mc, n_groups
            if not group:
                return
            n_groups += 1
            if n_groups % 100_000 == 0:
                logger.info(
                    f'  {n_groups:>8,} グループ処理済み  '
                    f'dsODN あり={n_with:,}  なし={n_without:,}'
                )
            if not _group_has_dsODN(group, dsodn, dsodn_rc):
                n_without += 1
                return

            primary = [
                r for r in group
                if not r.is_secondary and not r.is_supplementary and not r.is_unmapped
            ]
            if not primary:
                n_with += 1
                return

            chroms = {r.reference_name for r in primary}
            if len(chroms) > 1:
                n_skip_mc += 1
                n_with += 1
                return

            chrom = next(iter(chroms))
            buf = chrom_buf.get(chrom)
            if buf is not None:
                start   = min(r.reference_start for r in primary)
                end     = max(r.reference_end   for r in primary)
                win_idx = (start + end) // 2 // window_size
                if win_idx < len(buf):
                    buf[win_idx] += 1
            n_with += 1

        for line in reader.stdout:
            rec = SamRecord(line)
            if rec.query_name != current_name:
                flush_group()
                current_name = rec.query_name
                group = []
            group.append(rec)
        flush_group()
    finally:
        reader.stdout.close()
        reader.wait()

    # カウントが 1 件以上ある染色体のみ bigWig ヘッダーに含める (BAM ヘッダー順を維持)
    bw_header = [
        (chrom, size)
        for chrom, size in chrom_sizes.items()
        if chrom_buf[chrom].any()
    ]
    if not bw_header:
        logger.warning('書き込むエントリがありません (bigWig をスキップ)')
        return {
            'n_with_dsodn':         n_with,
            'n_without_dsodn':      n_without,
            'n_skipped_multichrom': n_skip_mc,
        }

    total_wins = 0
    bw = pyBigWig.open(out_path, 'w')
    try:
        bw.addHeader(bw_header)
        for chrom, chrom_len in bw_header:
            buf = chrom_buf[chrom]
            for win_idx, count in enumerate(buf):
                if count == 0:
                    continue
                start = win_idx * window_size
                end   = min(start + window_size, chrom_len)
                bw.addEntries([chrom], [start], ends=[end], values=[float(count)])
                total_wins += 1
    finally:
        bw.close()

    logger.info(
        f'bigWig 書き込み完了: {out_path}  '
        f'(window={window_size} bp, {total_wins:,} ウィンドウ)'
    )
    return {
        'n_with_dsodn':         n_with,
        'n_without_dsodn':      n_without,
        'n_skipped_multichrom': n_skip_mc,
    }


# ─────────────────────────────────────────────────────────────────────────────
# 引数パーサ
# ─────────────────────────────────────────────────────────────────────────────
def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description='dsODN を含むリードペアのみを抽出する BAM フィルタ',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument('bams', nargs='+', metavar='BAM',
                   help='入力 BAM ファイル (name-sorted)。複数指定可。')
    p.add_argument('-o', '--output-dir', default='wo_dsodn',
                   help='出力ディレクトリ')
    p.add_argument('--format', dest='fmt', default='bam',
                   choices=['bam', 'bed', 'bw'],
                   help='出力フォーマット (bam: フィルタ済み BAM / bed: BED6 / bw: bigWig)')
    p.add_argument('-w', '--window-size', type=int, default=_DEFAULT_WINDOW,
                   metavar='BP',
                   help='bigWig ウィンドウサイズ (bp)。--format bw のときのみ有効。')
    p.add_argument('--dsODN', '--odn', default='auto', metavar='SEQ',
                   help='dsODN 配列。"auto" で BAM から自動検出。'
                        '複数 BAM 共通の配列を手動指定する場合に使用。')
    p.add_argument('--verbose', action='store_true',
                   help='デバッグログを表示')
    return p.parse_args()


def setup_logger(verbose: bool) -> logging.Logger:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format='%(asctime)s %(levelname)s  %(message)s',
        datefmt='%H:%M:%S',
    )
    return logging.getLogger(__name__)


# ─────────────────────────────────────────────────────────────────────────────
# メイン
# ─────────────────────────────────────────────────────────────────────────────
def main() -> None:
    args   = parse_args()
    logger = setup_logger(args.verbose)

    if args.fmt == 'bw' and args.window_size <= 0:
        logger.error(f'ウィンドウサイズは正の整数である必要があります: {args.window_size}')
        sys.exit(1)

    os.makedirs(args.output_dir, exist_ok=True)

    _EXT = {'bam': '.bam', 'bed': '.bed', 'bw': '.bw'}

    stats_rows: list = []
    n_success = n_error = 0

    for bam_path in args.bams:
        if not os.path.isfile(bam_path):
            logger.error(f'ファイルが見つかりません: {bam_path}')
            n_error += 1
            continue

        logger.info('=' * 60)
        logger.info(f'入力 BAM : {bam_path}')
        logger.info(f'フォーマット: {args.fmt}' +
                    (f'  (window={args.window_size} bp)' if args.fmt == 'bw' else ''))

        # ── dsODN 解決 ──────────────────────────────────────────────────────
        if args.dsODN == 'auto':
            try:
                detected = estimate_dsODN(bam_path, logger=logger)
                dsodn = detected.sequence
                logger.info(
                    f'dsODN 自動検出: {dsodn}  '
                    f'(probe_entropy={detected.probe_entropy:.2f} bits, '
                    f'seq_entropy={detected.seq_entropy:.2f} bits)'
                )
            except Exception as e:
                logger.error(f'dsODN 自動検出に失敗しました: {e}')
                n_error += 1
                continue
        else:
            dsodn = args.dsODN.upper()
            logger.info(f'dsODN (手動指定): {dsodn}')

        # ── 出力ファイルパス ─────────────────────────────────────────────────
        stem     = os.path.splitext(os.path.basename(bam_path))[0]
        out_path = os.path.join(args.output_dir, stem + _EXT[args.fmt])
        logger.info(f'出力ファイル: {out_path}')

        # ── フォーマット別処理 ───────────────────────────────────────────────
        try:
            if args.fmt == 'bam':
                stat = filter_to_bam(bam_path, out_path, dsodn, logger)
                n_reads_written = stat.pop('n_reads_written')
            elif args.fmt == 'bed':
                stat = filter_to_bed(bam_path, out_path, dsodn, logger)
                n_reads_written = None
            else:  # bw
                stat = filter_to_bigwig(bam_path, out_path, dsodn, args.window_size, logger)
                n_reads_written = None

            n_skip_mc = stat.pop('n_skipped_multichrom', 0)
            if n_skip_mc:
                logger.warning(
                    f'異染色体ペア {n_skip_mc:,} グループをスキップ'
                    f' (primary reads が複数染色体にマップ)'
                )

        except Exception as e:
            logger.error(f'処理エラー [{bam_path}]: {e}')
            n_error += 1
            continue

        total = stat['n_with_dsodn'] + stat['n_without_dsodn']
        pct   = 100.0 * stat['n_with_dsodn'] / total if total > 0 else 0.0
        logger.info(
            f'結果: dsODN あり={stat["n_with_dsodn"]:,}  '
            f'なし={stat["n_without_dsodn"]:,}  ({pct:.1f}% を保持)'
            + (f'  書き込みリード数={n_reads_written:,}' if n_reads_written is not None else '')
        )

        row = {
            'bam_file':        bam_path,
            'output_file':     out_path,
            'format':          args.fmt,
            'dsodn':           dsodn,
            'n_with_dsodn':    stat['n_with_dsodn'],
            'n_without_dsodn': stat['n_without_dsodn'],
        }
        if args.fmt == 'bam':
            row['n_reads_written'] = n_reads_written
        if args.fmt == 'bw':
            row['window_size'] = args.window_size
        stats_rows.append(row)
        n_success += 1

    # ── 統計 TSV 出力 ─────────────────────────────────────────────────────────
    if stats_rows:
        stats_path = os.path.join(args.output_dir, 'stats.tsv')
        fixed_cols = ['bam_file', 'output_file', 'format', 'dsodn',
                      'n_with_dsodn', 'n_without_dsodn']
        extra_cols = sorted({k for row in stats_rows for k in row if k not in fixed_cols})
        all_cols   = fixed_cols + extra_cols

        with open(stats_path, 'w', encoding='utf-8') as f:
            f.write('\t'.join(all_cols) + '\n')
            for row in stats_rows:
                f.write('\t'.join(str(row.get(c, '')) for c in all_cols) + '\n')

        logger.info('=' * 60)
        logger.info(f'処理完了: 成功={n_success}  エラー={n_error}')
        logger.info(f'統計 TSV: {stats_path}')

    if n_error > 0:
        sys.exit(1)


if __name__ == '__main__':
    main()
