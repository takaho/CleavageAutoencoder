#!/usr/bin/env python3
"""
annotate_bed.py
GTFから遺伝子位置を読み込み、BED-likeファイルの各行に
重複する遺伝子アノテーション(gene_id:gene_name:feature[:exon_number])を付加する。

複数BEDファイル時は --operator で AND/OR/MAJOR 合成した座標範囲にアノテーションする。
GTFは初回読み込み後に GTFと同じディレクトリの .gtfcache.db にキャッシュする。

使い方:
  python annotate_bed.py --gtf hg38.gtf input.bed --outdir out/
  python annotate_bed.py --gtf hg38.gtf --operator OR exp1.bed exp2.bed exp3.bed
  python annotate_bed.py --gtf hg38.gtf --force input.bed   # キャッシュ再構築
"""

import argparse
import os
import re
import sqlite3
import sys
import time
from bisect import bisect_right
from collections import defaultdict
from typing import List, NamedTuple, Optional, Tuple

# ---------------------------------------------------------------------------
# GTF interval types
# ---------------------------------------------------------------------------

class Interval(NamedTuple):
    start: int   # 1-based (GTF native)
    end:   int   # 1-based inclusive
    annot: str   # "gene_id:gene_name:feature[:exon_number]:strand"


# ---------------------------------------------------------------------------
# GTF parser
# ---------------------------------------------------------------------------

def _parse_attributes(attr_str: str) -> dict:
    attrs = {}
    for m in re.finditer(r'(\w+)\s+"([^"]*)"', attr_str):
        attrs[m.group(1)] = m.group(2)
    for m in re.finditer(r"(\w+)\s+(\d+)", attr_str):
        if m.group(1) not in attrs:
            attrs[m.group(1)] = m.group(2)
    return attrs


def _build_index(raw: dict) -> dict:
    """染色体ごとの区間構造（bisect 用補助配列付き）を構築する。"""
    index: dict = {}
    for chrom, ivs in raw.items():
        ivs.sort(key=lambda iv: iv.start)
        starts = [iv.start for iv in ivs]
        pmx, cur_max = [], 0
        for iv in ivs:
            cur_max = max(cur_max, iv.end)
            pmx.append(cur_max)
        index[chrom] = {"ivs": ivs, "starts": starts, "prefix_max_end": pmx}
    return index


def load_gtf(gtf_path: str, features: Optional[set] = None) -> dict:
    """GTFを直接読み込み、染色体ごとの区間構造を返す。"""
    raw: dict = defaultdict(list)

    opener = open
    if gtf_path.endswith(".gz"):
        import gzip
        opener = gzip.open

    with opener(gtf_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _, feature = parts[0], parts[1], parts[2]
            if features and feature not in features:
                continue
            try:
                start, end = int(parts[3]), int(parts[4])
            except ValueError:
                continue
            strand = parts[6]
            attrs = _parse_attributes(parts[8])
            gene_id   = attrs.get("gene_id",   ".")
            gene_name = attrs.get("gene_name",  attrs.get("gene", "."))
            exon_num  = attrs.get("exon_number", ".")
            if exon_num != ".":
                annot = f"{gene_id}:{gene_name}:{feature}:{exon_num}:{strand}"
            else:
                annot = f"{gene_id}:{gene_name}:{feature}:{strand}"
            raw[chrom].append(Interval(start, end, annot))

    index = _build_index(raw)
    n_feat = sum(len(v["ivs"]) for v in index.values())
    print(f"  [GTF] {n_feat} フィーチャーをロード ({len(index)} 染色体)", file=sys.stderr)
    return index


# ---------------------------------------------------------------------------
# SQLite3 GTF cache
# ---------------------------------------------------------------------------

def _cache_path(gtf_path: str) -> str:
    gtf_dir = os.path.dirname(os.path.abspath(gtf_path))
    return os.path.join(gtf_dir, ".gtfcache.db")


def _features_key(features: Optional[set]) -> str:
    return "__all__" if features is None else ",".join(sorted(features))


def _cache_valid(cache_path: str, gtf_path: str, features: Optional[set]) -> bool:
    if not os.path.exists(cache_path):
        return False
    try:
        gtf_size = os.path.getsize(gtf_path)
        fkey = _features_key(features)
        with sqlite3.connect(cache_path) as con:
            row = con.execute(
                "SELECT gtf_size, features FROM meta WHERE gtf_path=?",
                (os.path.abspath(gtf_path),),
            ).fetchone()
        return row is not None and row[0] == gtf_size and row[1] == fkey
    except Exception:
        return False


def _load_from_cache(cache_path: str) -> dict:
    """SQLite3 キャッシュから区間インデックスを構築する。"""
    raw: dict = defaultdict(list)
    with sqlite3.connect(cache_path) as con:
        for chrom, start, end, annot in con.execute(
            "SELECT chrom, start, end, annot FROM intervals ORDER BY chrom, start"
        ):
            raw[chrom].append(Interval(start, end, annot))

    index = _build_index(raw)
    n_feat = sum(len(v["ivs"]) for v in index.values())
    print(
        f"  [キャッシュ] {n_feat} フィーチャーを読み込み ({len(index)} 染色体): {cache_path}",
        file=sys.stderr,
    )
    return index


def _save_to_cache(
    cache_path: str, gtf_path: str, features: Optional[set], index: dict
) -> None:
    """区間インデックスを SQLite3 キャッシュに保存する。"""
    gtf_size = os.path.getsize(gtf_path)
    fkey = _features_key(features)
    try:
        with sqlite3.connect(cache_path) as con:
            con.executescript(
                """
                DROP TABLE IF EXISTS meta;
                DROP TABLE IF EXISTS intervals;
                CREATE TABLE meta (
                    gtf_path  TEXT,
                    gtf_size  INTEGER,
                    features  TEXT,
                    created_at REAL
                );
                CREATE TABLE intervals (
                    chrom TEXT,
                    start INTEGER,
                    end   INTEGER,
                    annot TEXT
                );
                """
            )
            con.execute(
                "INSERT INTO meta VALUES (?,?,?,?)",
                (os.path.abspath(gtf_path), gtf_size, fkey, time.time()),
            )
            rows = [
                (chrom, iv.start, iv.end, iv.annot)
                for chrom, entry in index.items()
                for iv in entry["ivs"]
            ]
            con.executemany("INSERT INTO intervals VALUES (?,?,?,?)", rows)
            con.execute("CREATE INDEX idx_iv ON intervals(chrom, start)")
            con.commit()
        print(f"  [キャッシュ] 保存完了: {cache_path}", file=sys.stderr)
    except OSError as exc:
        print(f"  [キャッシュ] 書き込み失敗 (スキップ): {exc}", file=sys.stderr)


def load_gtf_cached(
    gtf_path: str, features: Optional[set] = None, force: bool = False
) -> dict:
    """
    GTFを読み込む。キャッシュが有効なら SQLite3 から返す。
    force=True またはキャッシュ無効時は GTF を直接読んでキャッシュを再構築する。
    """
    cache = _cache_path(gtf_path)

    if not force and _cache_valid(cache, gtf_path, features):
        return _load_from_cache(cache)

    reason = "--force 指定" if force else "キャッシュなし/期限切れ"
    print(f"GTFを読み込み中 ({reason}): {gtf_path}", file=sys.stderr)
    index = load_gtf(gtf_path, features)
    _save_to_cache(cache, gtf_path, features, index)
    return index


# ---------------------------------------------------------------------------
# Overlap query  O(log n + k)
# ---------------------------------------------------------------------------

def find_overlaps(index: dict, chrom: str, start: int, end: int) -> List[str]:
    """
    BED座標 [start, end)（0-based half-open）に重なるアノテーション一覧を返す。
    GTF座標は1-based inclusive:
      BED [s, e)  ↔  GTF [s+1, e]
      overlap条件: iv.start <= end  AND  iv.end >= start+1
    """
    if chrom not in index:
        return []

    entry  = index[chrom]
    ivs    = entry["ivs"]
    starts = entry["starts"]
    pmx    = entry["prefix_max_end"]

    q_start = start + 1   # BED 0-based → GTF 1-based
    q_end   = end

    right = bisect_right(starts, q_end) - 1
    if right < 0:
        return []

    lo, hi = 0, right
    while lo < hi:
        mid = (lo + hi) // 2
        if pmx[mid] < q_start:
            lo = mid + 1
        else:
            hi = mid

    results = []
    for i in range(lo, right + 1):
        iv = ivs[i]
        if iv.end >= q_start:
            results.append(iv.annot)
    return results


# ---------------------------------------------------------------------------
# Column resolver
# ---------------------------------------------------------------------------

def resolve_col(header: List[str], spec: str) -> int:
    if spec.lstrip("-").isdigit():
        idx = int(spec)
        return len(header) + idx if idx < 0 else idx
    lower_header = [h.lower() for h in header]
    key = spec.lower()
    if key in lower_header:
        return lower_header.index(key)
    raise ValueError(f"列 '{spec}' がヘッダに見つかりません: {header}")


def auto_detect_cols(header: List[str]) -> Tuple[int, int, Optional[int]]:
    lower = [h.lower() for h in header]
    chrom_cands = ["chrom", "chr", "chromosome", "seqname", "seqid"]
    start_cands = ["start", "chromstart", "pos", "cut_pos_r1", "begin", "from"]
    end_cands   = ["end",   "chromend",   "cut_pos_r2", "stop",  "to"]

    def first_match(cands):
        for c in cands:
            if c in lower:
                return lower.index(c)
        return None

    ci = first_match(chrom_cands) or 0
    si = first_match(start_cands) or 1
    ei = first_match(end_cands)
    return ci, si, ei


# ---------------------------------------------------------------------------
# BED interval reader (coordinates only)
# ---------------------------------------------------------------------------

def read_bed_intervals(
    path: str,
    chrom_spec: Optional[str],
    start_spec: Optional[str],
    end_spec:   Optional[str],
    sep:        str,
    no_header:  bool,
    one_based:  bool,
) -> List[Tuple[str, int, int]]:
    """BEDファイルから (chrom, start, end) リストを返す（0-based half-open）。"""
    intervals = []
    with open(path, encoding="utf-8") as fh:
        lines = fh.readlines()
    if not lines:
        return intervals

    if no_header:
        ncols  = len(lines[0].rstrip("\n").split(sep))
        header = [str(i) for i in range(ncols)]
        data   = lines
    else:
        header = lines[0].rstrip("\n").split(sep)
        data   = lines[1:]

    auto_ci, auto_si, auto_ei = auto_detect_cols(header)
    ci = resolve_col(header, chrom_spec) if chrom_spec else auto_ci
    si = resolve_col(header, start_spec) if start_spec else auto_si
    ei = resolve_col(header, end_spec)   if end_spec   else auto_ei

    for line in data:
        line = line.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        cols = line.split(sep)
        try:
            chrom = cols[ci]
            s = int(cols[si])
            e = int(cols[ei]) if (ei is not None and ei < len(cols)) else s + 1
        except (IndexError, ValueError):
            continue
        if one_based:
            s -= 1          # → 0-based
        intervals.append((chrom, s, e))

    return intervals


# ---------------------------------------------------------------------------
# Interval set operations
# ---------------------------------------------------------------------------

def _merge_overlapping(ivs: List[Tuple]) -> List[Tuple]:
    """重なり・隣接する同一染色体区間をマージして返す。"""
    if not ivs:
        return []
    merged = []
    for chrom, s, e in sorted(ivs):
        if merged and merged[-1][0] == chrom and s <= merged[-1][2]:
            merged[-1] = (chrom, merged[-1][1], max(merged[-1][2], e))
        else:
            merged.append([chrom, s, e])
    return [(c, s, e) for c, s, e in merged]


def _pairwise_intersect(
    a: List[Tuple], b: List[Tuple]
) -> List[Tuple]:
    """ソート済みマージ済みの2区間リストの積集合を返す。"""
    a_by_c: dict = defaultdict(list)
    b_by_c: dict = defaultdict(list)
    for chrom, s, e in a:
        a_by_c[chrom].append((s, e))
    for chrom, s, e in b:
        b_by_c[chrom].append((s, e))

    result = []
    for chrom in sorted(set(a_by_c) & set(b_by_c)):
        aivs, bivs = a_by_c[chrom], b_by_c[chrom]
        ai = bi = 0
        while ai < len(aivs) and bi < len(bivs):
            lo = max(aivs[ai][0], bivs[bi][0])
            hi = min(aivs[ai][1], bivs[bi][1])
            if lo < hi:
                result.append((chrom, lo, hi))
            if aivs[ai][1] < bivs[bi][1]:
                ai += 1
            elif aivs[ai][1] > bivs[bi][1]:
                bi += 1
            else:
                ai += 1
                bi += 1
    return result


def combine_bed_intervals(
    all_beds: List[List[Tuple]], operator: str
) -> List[Tuple]:
    """
    operator に従って複数BEDの区間を合成する。

    AND   : 全ファイルに共通する領域（積集合）
    OR    : いずれかのファイルに存在する領域（和集合）
    MAJOR : n_files/2 以上のファイルに存在する領域（多数決）
    """
    # 各ファイルの区間をまずマージ
    merged_beds = [_merge_overlapping(bed) for bed in all_beds]
    n = len(merged_beds)

    if operator == "OR":
        pooled = [iv for bed in merged_beds for iv in bed]
        return _merge_overlapping(pooled)

    if operator == "AND":
        result = merged_beds[0]
        for other in merged_beds[1:]:
            result = _pairwise_intersect(result, other)
            if not result:
                break
        return result

    if operator == "MAJOR":
        # スイープライン: count * 2 >= n_files の領域
        events_by_c: dict = defaultdict(list)
        for bed in merged_beds:
            for chrom, s, e in bed:
                events_by_c[chrom].append((s, +1))
                events_by_c[chrom].append((e, -1))

        result = []
        for chrom in sorted(events_by_c):
            # 同座標では +1 を先に処理（隣接区間の連続性を保つ）
            events = sorted(events_by_c[chrom], key=lambda x: (x[0], -x[1]))
            count = 0
            seg_start = None
            for pos, delta in events:
                was_maj = count * 2 >= n
                count  += delta
                is_maj  = count * 2 >= n
                if not was_maj and is_maj:
                    seg_start = pos
                elif was_maj and not is_maj and seg_start is not None:
                    result.append((chrom, seg_start, pos))
                    seg_start = None
            if seg_start is not None and count > 0:
                result.append((chrom, seg_start, events[-1][0]))
        return result

    raise ValueError(f"不明な operator: {operator}  (AND / OR / MAJOR を指定してください)")


# ---------------------------------------------------------------------------
# Annotate a single BED-like file (row-by-row, original behavior)
# ---------------------------------------------------------------------------

def annotate_file(
    input_path:  str,
    output_path: str,
    index:       dict,
    chrom_spec:  Optional[str],
    start_spec:  Optional[str],
    end_spec:    Optional[str],
    sep:         str,
    no_header:   bool,
    missing:     str,
    one_based:   bool,
    margin:      int,
) -> None:
    with (
        open(input_path,  "r", encoding="utf-8") as fin,
        open(output_path, "w", encoding="utf-8") as fout,
    ):
        lines = fin.readlines()
        if not lines:
            return

        if no_header:
            ncols  = len(lines[0].rstrip("\n").split(sep))
            header = [str(i) for i in range(ncols)]
            data   = lines
        else:
            header = lines[0].rstrip("\n").split(sep)
            data   = lines[1:]
            fout.write(sep.join(header) + sep + "annotation\n")

        auto_ci, auto_si, auto_ei = auto_detect_cols(header)
        ci = resolve_col(header, chrom_spec) if chrom_spec else auto_ci
        si = resolve_col(header, start_spec) if start_spec else auto_si
        ei = resolve_col(header, end_spec)   if end_spec   else auto_ei

        ei_label = header[ei] if ei is not None else "なし(ポイント)"
        print(
            f"  列: chrom={header[ci]}({ci})  start={header[si]}({si})"
            f"  end={ei_label}",
            file=sys.stderr,
        )

        n_hit = n_miss = 0
        for line in data:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                fout.write(line + "\n")
                continue
            cols = line.split(sep)
            try:
                chrom = cols[ci]
                s = int(cols[si])
                e = int(cols[ei]) if (ei is not None and ei < len(cols)) else s + 1
            except (IndexError, ValueError):
                fout.write(line + sep + missing + "\n")
                n_miss += 1
                continue

            if one_based:
                s -= 1

            overlaps = find_overlaps(index, chrom, s - margin, e + margin)
            annot    = ",".join(overlaps) if overlaps else missing
            (n_hit if overlaps else n_miss).__class__  # dummy to avoid UnboundLocalError
            if overlaps:
                n_hit  += 1
            else:
                n_miss += 1
            fout.write(line + sep + annot + "\n")

    print(f"  ヒット: {n_hit}行 / 非ヒット: {n_miss}行", file=sys.stderr)


# ---------------------------------------------------------------------------
# Annotate combined intervals (multi-BED mode)
# ---------------------------------------------------------------------------

def annotate_combined(
    combined:    List[Tuple],
    output_path: str,
    index:       dict,
    missing:     str,
    margin:      int,
    operator:    str,
    n_files:     int,
) -> None:
    n_hit = n_miss = 0
    with open(output_path, "w", encoding="utf-8") as fout:
        fout.write(f"# operator={operator}  n_files={n_files}\n")
        fout.write("chrom\tstart\tend\tannotation\n")
        for chrom, s, e in combined:
            overlaps = find_overlaps(index, chrom, s - margin, e + margin)
            annot    = ",".join(overlaps) if overlaps else missing
            if overlaps:
                n_hit  += 1
            else:
                n_miss += 1
            fout.write(f"{chrom}\t{s}\t{e}\t{annot}\n")
    print(
        f"  合成区間: {len(combined)} 件  "
        f"ヒット: {n_hit} / 非ヒット: {n_miss}",
        file=sys.stderr,
    )


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "GTFから遺伝子位置を読み込み、BED-likeファイルにアノテーションを付加する。\n"
            "複数BEDファイル指定時は --operator で座標範囲を合成してから注釈する。"
        ),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("inputs", nargs="+", metavar="BED",
                        help="入力BED-likeファイル（複数可）")
    parser.add_argument("--gtf", required=True,
                        help="GTFファイル（.gtf または .gtf.gz）")
    parser.add_argument("--feature", default="gene",
                        help="GTFフィーチャー種別（カンマ区切り複数可）例: gene,exon")
    parser.add_argument("--force", action="store_true",
                        help="GTFキャッシュを無視して再構築する")
    parser.add_argument("--operator", choices=["AND", "OR", "MAJOR"], default="AND",
                        help="複数BED合成方法: AND=積集合 OR=和集合 MAJOR=過半数 "
                             "（BEDが1ファイルの場合は無視）")
    parser.add_argument("--chrom", default=None,
                        help="染色体列の名前または0始まりインデックス（省略時自動検出）")
    parser.add_argument("--start", default=None,
                        help="開始座標列の名前またはインデックス（省略時自動検出）")
    parser.add_argument("--end",   default=None,
                        help="終了座標列の名前またはインデックス（省略時自動検出）")
    parser.add_argument("-o", "--output", default=None, metavar="FILE",
                        help="出力ファイルパス（省略時は入力ファイル名 + .gtfann.tsv）")
    parser.add_argument("--sep", default="\t",
                        help="区切り文字")
    parser.add_argument("--no-header", action="store_true",
                        help="入力ファイルにヘッダ行がない場合に指定")
    parser.add_argument("--missing", default=".",
                        help="重複なし時のアノテーション値")
    parser.add_argument("--one-based", action="store_true",
                        help="入力座標が1-basedの場合に指定")
    parser.add_argument("--margin", type=int, default=0,
                        help="座標にマージン(bp)を加えてオーバーラップを検索")

    args = parser.parse_args()

    features = set(f.strip() for f in args.feature.split(",")) if args.feature else None
    margin   = args.margin

    # GTF 読み込み（キャッシュ利用）
    index = load_gtf_cached(args.gtf, features, force=args.force)

    inputs = [p for p in args.inputs if os.path.isfile(p)]
    for p in args.inputs:
        if not os.path.isfile(p):
            print(f"[WARN] 見つかりません: {p}", file=sys.stderr)

    if not inputs:
        print("[ERROR] 有効な入力ファイルがありません", file=sys.stderr)
        sys.exit(1)

    # ── 単一BED: 従来通りの行単位アノテーション ──────────────────────────
    if len(inputs) == 1:
        path = inputs[0]
        if args.output:
            out_path = args.output
            os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
        else:
            out_path = os.path.abspath(path) + ".gtfann.tsv"
        print(f"\n{path}\n  -> {out_path}", file=sys.stderr)
        annotate_file(
            input_path  = path,
            output_path = out_path,
            index       = index,
            chrom_spec  = args.chrom,
            start_spec  = args.start,
            end_spec    = args.end,
            sep         = args.sep,
            no_header   = args.no_header,
            missing     = args.missing,
            one_based   = args.one_based,
            margin      = margin,
        )
        return

    # ── 複数BED: operator で合成してからアノテーション ──────────────────
    print(
        f"\n{len(inputs)} ファイルを operator={args.operator} で合成します",
        file=sys.stderr,
    )

    all_beds: List[List[Tuple]] = []
    for path in inputs:
        ivs = read_bed_intervals(
            path       = path,
            chrom_spec = args.chrom,
            start_spec = args.start,
            end_spec   = args.end,
            sep        = args.sep,
            no_header  = args.no_header,
            one_based  = args.one_based,
        )
        print(f"  {path}: {len(ivs)} 区間", file=sys.stderr)
        all_beds.append(ivs)

    combined = combine_bed_intervals(all_beds, args.operator)
    print(f"  合成後: {len(combined)} 区間", file=sys.stderr)

    if args.output:
        out_path = args.output
        os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    else:
        first_base = os.path.splitext(os.path.basename(inputs[0]))[0]
        out_path   = f"{first_base}.{args.operator.lower()}.gtfann.tsv"
    print(f"  -> {out_path}", file=sys.stderr)

    annotate_combined(
        combined    = combined,
        output_path = out_path,
        index       = index,
        missing     = args.missing,
        margin      = margin,
        operator    = args.operator,
        n_files     = len(inputs),
    )


if __name__ == "__main__":
    main()
