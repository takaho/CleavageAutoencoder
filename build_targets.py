#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
build_targets.py
data/samplesheet.tsv を読み、学習に必要な per-run 情報の手入力テンプレ
data/targets.tsv を生成する。

自動で埋まる列: run_accession, model, protocol, sample_title, sample_alias,
                target_guess, pam(既定NGG), dsODN(guideseqはauto)
手入力する列  : grna, on_target, cas_offinder
                (grna=20nt PAMなし / on_target=chr:start-end / cas_offinder=出力ファイルpath)

既存 data/targets.tsv があれば手入力済みの値を保持してマージ（新規Runのみ追加）。
"""
import csv, io, os, re, sys

SS = "data/samplesheet.tsv"
OUT = "data/targets.tsv"
COLS = ["run_accession","model","protocol","sample_title","sample_alias",
        "target_guess","grna","pam","on_target","cas_offinder","dsODN","notes"]

# 代表的な標的遺伝子（title/source_textからの推定用。手入力の補助）
GENES = ["VEGFA","EMX1","FANCF","RNF2","HBB","DNMT1","GRIN2B","CCR5","ZSCAN2",
         "ATP","TRAC","CD34","HEK293_site_1","HEK293_site_2","HEK293_site_3","HEK293_site_4"]
SITE_RX = re.compile(r"(site[_ ]?\d+)", re.I)

def read_tsv(path):
    if not os.path.exists(path): return [], []
    raw = open(path, newline="").read()
    rows = list(csv.reader(io.StringIO(raw), delimiter="\t"))
    if not rows: return [], []
    hdr = [c.strip("\r") for c in rows[0]]
    out = []
    for r in rows[1:]:
        if not r: continue
        r = [c.rstrip("\r") for c in r]
        out.append({hdr[i]: (r[i] if i < len(r) else "") for i in range(len(hdr))})
    return hdr, out

def guess_target(title, source):
    text = f"{title} {source}"
    gene = ""
    for g in GENES:
        if re.search(r"\b"+re.escape(g).replace("_"," ").replace(r"\ ",r"[_ ]")+r"\b", text.replace("_"," "), re.I):
            gene = g.split("_")[0]; break
    m = SITE_RX.search(text)
    site = m.group(1).replace(" ","_") if m else ""
    return "_".join([x for x in (gene, site) if x])

def guess_alias(source):
    # source_text 先頭は title、続いて alias 等。GUIDE_Seq_xxxx / CIRCLE-seq_xxx / *_Seq_xxx を拾う
    m = re.search(r"((?:GUIDE_Seq|CIRCLE-seq|Targeted_Tag_Seq)[_-]?\w+)", source, re.I)
    return m.group(1) if m else ""

def main():
    if not os.path.exists(SS):
        sys.exit(f"{SS} が見つかりません")
    _, ss = read_tsv(SS)
    # 既存targetsの手入力を保持
    _, prev = read_tsv(OUT)
    prevmap = {r["run_accession"]: r for r in prev} if prev else {}

    out_rows = []
    for r in ss:
        run = r.get("run_accession","")
        if not run: continue
        model = r.get("model","")
        proto = "guideseq" if model.startswith("GUIDEseq") else ("circleseq" if model.startswith("CIRCLEseq") else "")
        title = r.get("sample_title",""); source = r.get("source_text","")
        p = prevmap.get(run, {})
        out_rows.append({
            "run_accession": run,
            "model": model,
            "protocol": proto,
            "sample_title": title,
            "sample_alias": p.get("sample_alias") or guess_alias(source),
            "target_guess": p.get("target_guess") or guess_target(title, source),
            "grna": p.get("grna",""),                # 手入力
            "pam": p.get("pam") or "NGG",
            "on_target": p.get("on_target",""),      # 手入力 chr:start-end
            "cas_offinder": p.get("cas_offinder",""),# 手入力 path
            "dsODN": p.get("dsODN") or ("auto" if proto=="guideseq" else ""),
            "notes": p.get("notes",""),
        })
    with open(OUT,"w",newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS, delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(out_rows)

    n_need = sum(1 for r in out_rows if not r["grna"] or not r["cas_offinder"])
    print(f"生成: {OUT}  ({len(out_rows)} runs)")
    print(f"[要手入力] grna または cas_offinder が未設定: {n_need} 件")
    # モデル別件数
    from collections import Counter
    for m,n in sorted(Counter(r["model"] for r in out_rows).items()):
        print(f"  {m}: {n}")

if __name__ == "__main__":
    main()
