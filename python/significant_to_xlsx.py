#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
significant_to_xlsx.py
parapeak の各 <run>.significant.bed(統計付きBED)をまとめて 1 つの Excel にする。
入力は「on-target クラスターのリードのみ」から呼んだ parapeak の結果なので、
全ピークは "特徴空間上 on-target と同じクラスター" に由来する有意濃縮位置である。
site 列で on-target 領域と重なるもの(on-target)と off-target 候補を区別する。

出力シート:
  summary  … run ごとの件数(有意ピーク数 / on-target / off-target / 最小q / 最大fold)
  all      … 全 run のピークを sample 列付きで縦結合(q昇順, on-target行を淡赤)
  <run>    … run ごとの明細(on-target 行は淡赤)
"""
import sys, os, glob, re, argparse

_NUMRE = re.compile(r'^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$')  # 下線入り名を誤変換しない


def to_num(x):
    if x is None or x == "":
        return x
    if isinstance(x, str) and not _NUMRE.match(x):
        return x
    try:
        f = float(x)
        return int(f) if f.is_integer() else f
    except Exception:
        return x


def read_bed(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().lstrip("#").rstrip("\n").split("\t")
        for line in fh:
            if line.strip():
                rows.append(line.rstrip("\n").split("\t"))
    return header, rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--parapeak-dir", required=True, help="out/parapeak/<model>")
    ap.add_argument("--out", required=True, help="出力 .xlsx")
    ap.add_argument("--model", default="")
    a = ap.parse_args()

    try:
        import openpyxl
        from openpyxl.styles import Font, PatternFill
        from openpyxl.utils import get_column_letter
    except Exception:
        sys.stderr.write("openpyxl が必要です: conda install -c conda-forge openpyxl\n")
        sys.exit(2)

    beds = sorted(glob.glob(os.path.join(a.parapeak_dir, "*", "*.significant.bed"))) \
        or sorted(glob.glob(os.path.join(a.parapeak_dir, "*.significant.bed")))
    if not beds:
        sys.stderr.write(f"significant.bed が見つかりません: {a.parapeak_dir}\n"); sys.exit(3)

    wb = openpyxl.Workbook()
    ws_sum = wb.active; ws_sum.title = "summary"
    bold = Font(bold=True)
    on_fill = PatternFill("solid", fgColor="FFF2CCCC")
    ws_sum.append(["run", "significant_peaks", "on_target", "off_target", "min_q", "max_fold"])
    for c in ws_sum[1]:
        c.font = bold

    all_rows = []
    common_header = None
    for bed in beds:
        run = os.path.basename(bed).replace(".significant.bed", "")
        header, rows = read_bed(bed)
        common_header = header
        si = header.index("site") if "site" in header else len(header) - 1
        qi = header.index("q_min") if "q_min" in header else None
        fi = header.index("fold_enrichment") if "fold_enrichment" in header else None
        non = sum(1 for r in rows if si < len(r) and r[si] == "on-target")
        qs = [float(r[qi]) for r in rows if qi is not None and qi < len(r) and _NUMRE.match(r[qi] or "")]
        fs = [float(r[fi]) for r in rows if fi is not None and fi < len(r) and _NUMRE.match(r[fi] or "")]
        ws_sum.append([run, len(rows), non, len(rows) - non,
                       (min(qs) if qs else ""), (max(fs) if fs else "")])
        ws = wb.create_sheet(title=run[:31])
        ws.append(header)
        for c in ws[1]:
            c.font = bold
        for r in rows:
            ws.append([to_num(x) for x in r])
            if si < len(r) and r[si] == "on-target":
                for c in ws[ws.max_row]:
                    c.fill = on_fill
        ws.freeze_panes = "A2"
        for i in range(1, len(header) + 1):
            ws.column_dimensions[get_column_letter(i)].width = 13
        for r in rows:
            all_rows.append([run] + r)

    ws_all = wb.create_sheet(title="all")
    ah = ["sample"] + (common_header or [])
    ws_all.append(ah)
    for c in ws_all[1]:
        c.font = bold
    qidx = ah.index("q_min") if "q_min" in ah else None
    sidx = ah.index("site") if "site" in ah else len(ah) - 1

    def qkey(r):
        try:
            return float(r[qidx])
        except Exception:
            return 9e9
    ordered = sorted(all_rows, key=qkey) if qidx is not None else all_rows
    for r in ordered:
        ws_all.append([to_num(x) for x in r])
        if sidx < len(r) and r[sidx] == "on-target":
            for c in ws_all[ws_all.max_row]:
                c.fill = on_fill
    ws_all.freeze_panes = "A2"
    for i in range(1, len(ah) + 1):
        ws_all.column_dimensions[get_column_letter(i)].width = 13

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    wb.save(a.out)
    print(f"[xlsx] {len(beds)} run, {len(all_rows)} peaks -> {a.out}")


if __name__ == "__main__":
    main()
