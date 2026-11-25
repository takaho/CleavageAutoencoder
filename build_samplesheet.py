#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_samplesheet.py

download_data.sh が取得した各データセットの Run 一覧 TSV
(data/<dataset>/<dataset>_<accession>_runs.tsv) を読み、
sample_title / sample_alias / library_name から
「酵素(enzyme)」と「種/アセンブリ(species/assembly)」を自動判定して
手修正用の samplesheet TSV を生成する。

判定できなかった項目は空欄にする（後で手修正）。
model 列 = <enzyme>_<assembly> （どちらか空なら空欄）。

使い方:
  ./build_samplesheet.py                       # data/ を走査し data/samplesheet.tsv を生成
  ./build_samplesheet.py --data-dir data --out data/samplesheet.tsv
  ./build_samplesheet.py --datasets guideseq circleseq
"""
import argparse, csv, glob, os, re, sys

# ---- 自動判定ルール（必要に応じて追記可） ----------------------------------
def _norm(text):
    return re.sub(r"[_\-/]+", " ", text)

# 種 / アセンブリ
SPECIES_RULES = [
    # (assembly, species, 正規表現)
    ("hg38", "human", re.compile(r"\b(hg38|grch38|homo\s*sapiens|human)\b", re.I)),
    ("hg19", "human", re.compile(r"\b(hg19|grch37)\b", re.I)),
    ("mm10", "mouse", re.compile(r"\b(mm10|grcm38|mus\s*musculus|mouse|murine)\b", re.I)),
    ("mm9",  "mouse", re.compile(r"\b(mm9)\b", re.I)),
]
# ヒト細胞株 → human とみなす手がかり（アセンブリは既定 hg38 に寄せる）
HUMAN_HINTS = re.compile(r"\b(u2os|hek\s*293|hek293|k562|hela|jurkat|hct116|"
                         r"emx1|vegfa|fancf|rnf2|hbb|ccr5|dnmt1|grin2b|ctla|zscan)\b", re.I)
MOUSE_HINTS = re.compile(r"\b(neuro-?2a|n2a|c57|mesc|mefs?)\b", re.I)

# 酵素（判定は separators を空白へ正規化した文字列に対して行う）
ENZYME_RULES = [
    ("SaCas9",   re.compile(r"\bsa ?cas9\b", re.I)),
    ("Cas12a",   re.compile(r"\b(cas12a|cpf1|as ?cpf1|lb ?cpf1|as ?cas12a|lb ?cas12a)\b", re.I)),
    ("eSpCas9",  re.compile(r"\b(espcas9|esp ?cas9|e cas9)\b", re.I)),
    ("HiFiCas9", re.compile(r"\b(hifi|hf1|spcas9 ?hf1)\b", re.I)),
    ("SpCas9",   re.compile(r"\b(spcas9|sp ?cas9|cas9|wt ?cas9|nuclease)\b", re.I)),
]
# Control（酵素なし陰性対照）
CONTROL_RX = re.compile(r"\b(control|ctrl|untreated|no ?nuclease|mock)\b", re.I)
# メタデータに酵素名が無いデータセットの既定酵素（要確認フラグを付ける）
DATASET_DEFAULT_ENZYME = {"guideseq": "SpCas9"}

def detect_species(text):
    t = _norm(text)
    for asm, sp, rx in SPECIES_RULES:
        if rx.search(t):
            return sp, asm
    if HUMAN_HINTS.search(t):
        return "human", "hg38"
    if MOUSE_HINTS.search(t):
        return "mouse", "mm10"
    return "", ""

def detect_enzyme(text, dataset=""):
    """(enzyme, source) を返す。source: title|control|dataset-default|"" """
    t = _norm(text)
    for name, rx in ENZYME_RULES:
        if rx.search(t):
            return name, "title"
    if CONTROL_RX.search(t):
        return "Control", "control"
    if dataset in DATASET_DEFAULT_ENZYME:
        return DATASET_DEFAULT_ENZYME[dataset], "dataset-default"
    return "", ""

_R1 = re.compile(r"_1\.(fastq|fq)\.gz$", re.I)
_R2 = re.compile(r"_2\.(fastq|fq)\.gz$", re.I)

def find_fastqs(fastq_dir, run, row):
    """(fq1, fq2, layout) を返す。
    メタデータの fastq_ftp（無ければ submitted_ftp）からファイル名を導出する。
    ダウンロード前でもパスが決まる。実ファイルがあってもパスは同一（相対）。"""
    # 1) ディスク上の実ファイルを最優先（再取得したPE _1/_2 を正しく検出する）
    g1 = sorted(glob.glob(os.path.join(fastq_dir, f"{run}_1.fastq.gz")))
    g2 = sorted(glob.glob(os.path.join(fastq_dir, f"{run}_2.fastq.gz")))
    if g1 and g2:
        return g1[0], g2[0], "PE"
    # 2) メタデータ(fastq_ftp / submitted_ftp)から導出
    ftp = (row.get("fastq_ftp") or "").strip() or (row.get("submitted_ftp") or "").strip()
    names = [u.split("/")[-1] for u in ftp.split(";") if u.strip()]
    names = [n for n in names if re.search(r"\.(fastq|fq)\.gz$", n, re.I)]
    paths = [os.path.join(fastq_dir, n) for n in names]
    r1 = [p for p in paths if _R1.search(p)]
    r2 = [p for p in paths if _R2.search(p)]
    if r1 and r2:
        return r1[0], r2[0], "PE"
    # 3) ディスクの単一ファイル(SE) / メタの単一
    gse = sorted(glob.glob(os.path.join(fastq_dir, f"{run}.fastq.gz")))
    if g1:  return g1[0], "", "SE"
    if r1:  return r1[0], "", "SE"
    if gse: return gse[0], "", "SE"
    if paths: return paths[0], "", "SE"
    return "", "", ""   # 未ダウンロード

def method_of(dataset):
    return {"guideseq": "GUIDE-seq", "circleseq": "CIRCLE-seq"}.get(dataset, dataset)

def proto_tag(dataset):
    # model名/出力ディレクトリ用のプロトコル接頭辞（ハイフン無し）
    return {"guideseq": "GUIDEseq", "circleseq": "CIRCLEseq"}.get(dataset, dataset)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data")
    ap.add_argument("--out", default=None)
    ap.add_argument("--datasets", nargs="+", default=["guideseq", "circleseq"])
    args = ap.parse_args()
    out = args.out or os.path.join(args.data_dir, "samplesheet.tsv")

    cols = ["run_accession","dataset","method","species","assembly","enzyme",
            "model","flag","layout","fastq_1","fastq_2","sample_title","source_text"]
    rows, n_blank = [], 0

    for ds in args.datasets:
        metas = glob.glob(os.path.join(args.data_dir, ds, f"{ds}_*_runs.tsv"))
        if not metas:
            print(f"[warn] {ds}: Run一覧TSVが見つかりません（download_data.sh --dry-run を先に実行）", file=sys.stderr)
            continue
        fastq_dir = os.path.join(args.data_dir, ds, "fastq")
        for meta in metas:
            with open(meta, newline="") as fh:
                rd = csv.DictReader(fh, delimiter="\t")
                for r in rd:
                    run = r.get("run_accession","").strip()
                    if not run:
                        continue
                    text = " ".join(filter(None, [
                        r.get("sample_title",""), r.get("sample_alias",""),
                        r.get("library_name",""), r.get("sample_accession","")]))
                    sp, asm = detect_species(text)
                    enz, esrc = detect_enzyme(text, ds)
                    model = f"{proto_tag(ds)}_{enz}_{asm}" if (enz and asm) else ""
                    fq1, fq2, layout = find_fastqs(fastq_dir, run, r)
                    # flag: ok(title由来で確定) / review(既定値・未判定・空欄あり)
                    if sp and asm and enz and esrc == "title":
                        flag = "ok"
                    elif not (sp and asm and enz):
                        flag = "review"; n_blank += 1
                    else:
                        flag = "review:" + esrc  # dataset-default / control 等は要確認
                    rows.append({
                        "run_accession":run, "dataset":ds, "method":method_of(ds),
                        "species":sp, "assembly":asm, "enzyme":enz, "model":model,
                        "flag":flag, "layout":layout, "fastq_1":fq1, "fastq_2":fq2,
                        "sample_title":r.get("sample_title",""), "source_text":text[:200]})

    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader(); w.writerows(rows)

    print(f"samplesheet 生成: {out}  ({len(rows)} runs)")
    if n_blank:
        print(f"[要手修正] species/assembly/enzyme が未判定の行: {n_blank} 件 "
              f"→ 空欄を埋めてください（assembly は hg38 か mm10）。")
    # モデル別サマリ
    from collections import Counter
    c = Counter(r["model"] or "(未分類)" for r in rows)
    print("モデル別 Run 数:")
    for m, n in sorted(c.items()):
        print(f"  {m}: {n}")

if __name__ == "__main__":
    main()
