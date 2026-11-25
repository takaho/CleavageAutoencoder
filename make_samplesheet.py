#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
make_samplesheet.py  -  最小サンプルシート生成（別ファイルセット向け）
fastq フォルダを走査し、run_pipeline/train_models が必要とする最小列だけを出力する:
    run_accession, model, layout, fastq_1, fastq_2

ペア判定: <name>_1.fastq.gz + <name>_2.fastq.gz → PE、単独 <name>.fastq.gz → SE。
拡張子は .fastq.gz / .fq.gz の両方に対応。

使い方:
    python3 make_samplesheet.py --fastq-dir data/mydata/fastq --model MyEnzyme_hg38 > data/samplesheet.tsv
    # model を run ごとに変えたい場合は出力後に該当行だけ手で編集。
    # Illumina命名 (HEK293-NTC_S5_L001_R1_001.fastq.gz / _R2_001) も自動でPE判定。
    #   run名はR1/R2トークンより前（例 HEK293-NTC_S5_L001）。レーンは別runとして出力。
    # assembly は model 末尾(_hg38 / _mm10)から run_pipeline が自動導出するので列不要。
"""
import os, sys, argparse, glob, re

import re as _re
# R1/R2 トークンからステム(run名)と read番号(1/2)を取り出す。
# 対応: Illumina (xxx_S5_L001_R1_001.fastq.gz / _R2_001), xxx_R1.fastq.gz, xxx_1.fastq.gz, 単独SE
_PAIR_PATTERNS = [
    _re.compile(r'^(.*)_R([12])_\d+\.(?:fastq|fq)\.gz$', _re.I),   # _R1_001
    _re.compile(r'^(.*)_R([12])\.(?:fastq|fq)\.gz$', _re.I),        # _R1
    _re.compile(r'^(.*)_([12])\.(?:fastq|fq)\.gz$'),                # _1
]
_SINGLE = _re.compile(r'^(.*)\.(?:fastq|fq)\.gz$', _re.I)

def parse_fastq_name(fn):
    """戻り値: (stem, read)  read=1 or 2。SEは (stem, 1)。非対象は (None, None)。"""
    for pat in _PAIR_PATTERNS:
        m = pat.match(fn)
        if m:
            return m.group(1), int(m.group(2))
    m = _SINGLE.match(fn)
    if m:
        return m.group(1), 1
    return None, None

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fastq-dir", required=True)
    ap.add_argument("--model", default="", help="全runに付与する model 名(<proto>_<enzyme>_<assembly>)")
    ap.add_argument("--abs", action="store_true", help="絶対パスで出力(既定は相対)")
    args = ap.parse_args()

    d = args.fastq_dir
    files = sorted(glob.glob(os.path.join(d, "*.f*q.gz")))
    # run 名でまとめる
    runs = {}
    for f in files:
        bn = os.path.basename(f)
        name, read = parse_fastq_name(bn)
        if name is None:
            continue
        path = os.path.abspath(f) if args.abs else os.path.relpath(f)
        r = runs.setdefault(name, {"fastq_1":"", "fastq_2":""})
        if read == 2:
            r["fastq_2"] = path
        else:
            r["fastq_1"] = path

    cols = ["run_accession","model","layout","fastq_1","fastq_2"]
    print("\t".join(cols))
    n=0
    for name in sorted(runs):
        r = runs[name]
        if not r["fastq_1"]:
            r["fastq_1"] = r["fastq_2"]; r["fastq_2"]=""
        layout = "PE" if r["fastq_2"] else "SE"
        print("\t".join([name, args.model, layout, r["fastq_1"], r["fastq_2"]]))
        n+=1
    sys.stderr.write(f"[make_samplesheet] {n} run を出力（model='{args.model or '(未設定・要手入力)'}'）\n")

if __name__ == "__main__":
    main()
