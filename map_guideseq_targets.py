#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
map_guideseq_targets.py
GUIDE-seq(SRP050338) の各 SRR run を experiment_title から標的に対応づけ、
data/grna_sequences.tsv の配列を data/targets.tsv の GUIDE-seq 行へ反映する。

experiment_title 例:
  "GUIDE-Seq, Cas9 nuclease + oligo, EMX1"        -> EMX1
  "AMP, Cas9 nuclease, VEGFA site 3, tru-gRNA"    -> truncated_VEGFA_site_3
  "GUIDE-Seq, Cas9 nuclease + oligo, HEK293 gRNA4"-> HEK293_site_4
  "AMP, cells only control" / "oligo only control"-> control(標的なし→grna空・スキップ)

対応表(run->title)の入手:
  1) --map data/guideseq_srr_title.tsv (run_accession<TAB>experiment_title) を読む
  2) 無ければ ENA から取得を試みる（サーバ等ENAが通る環境）:
     curl "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=SRP050338
           &result=read_run&fields=run_accession,experiment_title&format=tsv"
使い方:
  ./map_guideseq_targets.py                 # ENA取得 or data/guideseq_srr_title.tsv
  ./map_guideseq_targets.py --map file.tsv
  ./map_guideseq_targets.py --selftest      # パーサの自己テストのみ
"""
import argparse, csv, io, os, re, subprocess, sys

STUDY="SRP050338"
SEQ="data/grna_sequences.tsv"; TGT="data/targets.tsv"
MAP_DEFAULT="data/guideseq_srr_title.tsv"

def parse_title(title):
    """(target_key, is_control, note) を返す。target_key は grna_sequences.tsv のキー。"""
    t = title.strip()
    low = t.lower()
    if "control" in low or "cells only" in low or "oligo only" in low:
        return "", True, "GUIDE-seq control ("+t+")"
    trunc = ("tru-grna" in low) or ("tru-gna" in low) or ("truncated" in low)
    base = ""
    if re.search(r"\bemx1\b", low):                     base = "EMX1"
    elif re.search(r"vegfa\s*site\s*1", low):           base = "VEGFA_site_1"
    elif re.search(r"vegfa\s*site\s*2", low):           base = "VEGFA_site_2"
    elif re.search(r"vegfa\s*site\s*3", low):           base = "VEGFA_site_3"
    elif re.search(r"\bfancf\b", low):                  base = "FANCF"
    elif re.search(r"\brnf2\b", low):                   base = "RNF2"
    else:
        m = re.search(r"hek293\s*grna\s*([1-4])", low)
        if m: base = "HEK293_site_"+m.group(1)
    if not base:
        return "", False, "標的判定不可 ("+t+")"
    if trunc:
        # truncated 版が定義されているのは EMX1 / VEGFA_site_1 / VEGFA_site_3
        tkey = "truncated_"+base
        return tkey, False, "tru-gRNA ("+t+")"
    return base, False, "("+t+")"

def read_tsv(path):
    raw=open(path,newline="").read()
    rows=list(csv.reader(io.StringIO(raw),delimiter="\t"))
    hdr=[c.strip("\r") for c in rows[0]]
    out=[{hdr[i]:(r[i] if i<len(r) else "") for i in range(len(hdr))} for r in rows[1:] if r]
    return hdr,out

def load_map(path):
    """run_accession -> experiment_title"""
    m={}
    with open(path,newline="") as f:
        rd=csv.reader(f,delimiter="\t")
        hdr=[c.strip("\r") for c in next(rd)]
        ri=hdr.index("run_accession"); ti=hdr.index("experiment_title")
        for r in rd:
            if len(r)>max(ri,ti): m[r[ri]]=r[ti].rstrip("\r")
    return m

def fetch_ena():
    url=("https://www.ebi.ac.uk/ena/portal/api/filereport?accession=%s"
         "&result=read_run&fields=run_accession,experiment_title&format=tsv"%STUDY)
    out=subprocess.run(["curl","-sSL","--fail",url],capture_output=True,text=True)
    if out.returncode!=0 or not out.stdout.strip():
        raise RuntimeError("ENA取得失敗: "+(out.stderr[:200] if out.stderr else "empty"))
    m={}
    rd=csv.reader(io.StringIO(out.stdout),delimiter="\t")
    hdr=next(rd); ri=hdr.index("run_accession"); ti=hdr.index("experiment_title")
    for r in rd:
        if len(r)>max(ri,ti): m[r[ri]]=r[ti]
    return m

SELFTESTS=[
 ("GUIDE-Seq, Cas9 nuclease + oligo, EMX1","EMX1",False),
 ("AMP, Cas9 nuclease, VEGFA site 3, tru-gRNA","truncated_VEGFA_site_3",False),
 ("AMP, Cas9 nuclease, VEGFA site 1, tru-gRNA","truncated_VEGFA_site_1",False),
 ("GUIDE-Seq, Cas9 nuclease + oligo, HEK293 gRNA4","HEK293_site_4",False),
 ("GUIDE-Seq, Cas9 nuclease + oligo, HEK293 gRNA1","HEK293_site_1",False),
 ("AMP, Cas9 nuclease + oligo, FANCF","FANCF",False),
 ("GUIDE-Seq, Cas9 nuclease + oligo, RNF2","RNF2",False),
 ("AMP, Cas9 nuclease, VEGFA site 2","VEGFA_site_2",False),
 ("AMP, cells only control","",True),
 ("GUIDE-Seq, oligo only control","",True),
 ("GUIDE-Seq, Cas9 nuclease + oligo, EMX1, tru-gRNA","truncated_EMX1",False),
]
def selftest():
    ok=True
    for title,exp,exc in SELFTESTS:
        k,c,_=parse_title(title)
        got=k; res=(got==exp and c==exc)
        ok=ok and res
        print(("OK " if res else "NG ")+f"{title!r} -> {got!r} (control={c})")
    print("SELFTEST:", "PASS" if ok else "FAIL"); return ok

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--map",default=None); ap.add_argument("--selftest",action="store_true")
    a=ap.parse_args()
    if a.selftest:
        sys.exit(0 if selftest() else 1)
    # run->title 取得
    if a.map and os.path.exists(a.map):           m=load_map(a.map)
    elif os.path.exists(MAP_DEFAULT):             m=load_map(MAP_DEFAULT)
    else:                                         m=fetch_ena()
    # grna 辞書
    _,seqrows=read_tsv(SEQ); seqmap={r["target"]:r for r in seqrows}
    # targets 更新
    hdr,trows=read_tsv(TGT); n_fill=n_ctrl=n_bad=0
    for r in trows:
        # targets.tsv は 'protocol' 列（guideseq/circleseq）。GUIDE-seq行のみ対象。
        is_guide = (r.get("protocol")=="guideseq") or r.get("model","").startswith("GUIDEseq")
        if not is_guide: continue
        run=r["run_accession"]; title=m.get(run,"")
        if not title:
            r["notes"]=(r.get("notes","")+" experiment_title不明").strip(); n_bad+=1; continue
        tkey,is_ctrl,note=parse_title(title)
        r["target_guess"]=tkey or ("control" if is_ctrl else "")
        r["notes"]=(r.get("notes","")+" "+note).strip()
        if is_ctrl: n_ctrl+=1; continue
        s=seqmap.get(tkey)
        if s and s.get("grna_spacer","").strip():
            r["grna"]=s["grna_spacer"]; r["pam"]=r.get("pam") or s.get("pam","NGG")
            r["notes"]=(r["notes"]+" grna<-"+tkey).strip(); n_fill+=1
        else:
            r["notes"]=(r["notes"]+f" grna未取得(target={tkey})").strip(); n_bad+=1
    with open(TGT,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=hdr,delimiter="\t",lineterminator="\n"); w.writeheader(); w.writerows(trows)
    print(f"GUIDE-seq 反映: grna補完={n_fill}, control={n_ctrl}, 未解決={n_bad}")

if __name__=="__main__":
    main()
