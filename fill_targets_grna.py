#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
fill_targets_grna.py
data/grna_sequences.tsv（target→spacer,pam）を参照し、
data/targets.tsv の各行の標的を sample_title から判定して grna/pam を補完する。
・control 行 (model に _Control_) は対象外
・既に grna 記入済みの行は上書きしない
・配列未取得(need_supplementary)の標的は空欄のまま（status を notes に記録）
"""
import csv, io, os, re

SEQ="data/grna_sequences.tsv"; TGT="data/targets.tsv"

def read(path):
    raw=open(path,newline="").read()
    rows=list(csv.reader(io.StringIO(raw),delimiter="\t"))
    hdr=[c.strip("\r") for c in rows[0]]
    out=[{hdr[i]:(r[i] if i<len(r) else "") for i in range(len(hdr))} for r in rows[1:] if r]
    return hdr,out

# 標的辞書
_,seqrows=read(SEQ)
seqmap={r["target"]:r for r in seqrows}

# sample_title から標的キーを判定
TARGET_KEYS=["VEGFA_site_1","VEGFA_site_2","VEGFA_site_3",
             "HEK293_site_1","HEK293_site_2","HEK293_site_3","HEK293_site_4",
             "K562_site_1","K562_site_2","K562_site_3",
             "EMX1","RNF2","FANCF","HBB"]
def norm(t): return re.sub(r"\s+","_",t).replace("site","site_").replace("site__","site_")
def detect_target(title):
    t=norm(title)
    t=re.sub(r"site(\d)",r"site_\1",t)  # site1 -> site_1
    for k in TARGET_KEYS:
        # VEGFA_site_1 等はそのまま、EMX1等は単体一致
        if re.search(r"(?<![A-Za-z0-9])"+re.escape(k)+r"(?![0-9])", t, re.I):
            return k
    return ""

hdr,trows=read(TGT)
n_fill=0; n_need=0
for r in trows:
    if "_Control_" in r.get("model",""):  # control はgRNA不要
        continue
    if r.get("grna","").strip():           # 既記入は保持
        continue
    tgt=detect_target(r.get("sample_title","")) or detect_target(r.get("target_guess",""))
    if not tgt:
        continue
    r["target_guess"]=r.get("target_guess") or tgt
    s=seqmap.get(tgt)
    if s and s.get("grna_spacer","").strip():
        r["grna"]=s["grna_spacer"]; r["pam"]=r.get("pam") or s.get("pam","NGG")
        r["notes"]=(r.get("notes","")+f" grna<-{s.get('source','')}").strip()
        n_fill+=1
    else:
        r["notes"]=(r.get("notes","")+f" target={tgt}(配列未取得)").strip()
        n_need+=1

with open(TGT,"w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=hdr,delimiter="\t",lineterminator="\n")
    w.writeheader(); w.writerows(trows)
print(f"grna補完: {n_fill} 行 / 配列未取得のためtarget注記のみ: {n_need} 行")
