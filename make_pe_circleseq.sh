#!/usr/bin/env bash
#
# make_pe_circleseq.sh
# 標準CIRCLE-seq(SE検出)の実体は R1+R2連結(302bp=2x151) の単一リード。
# fasterq-dump で単一リードを取得し、中央分割して正しい PE(_1/_2 各151bp)に戻す。
# 旧 single fastq / 連結中間 / 旧SE BAM / 旧中間work を掃除する。
#
# 使い方: ./make_pe_circleseq.sh [--threads N] [--rc-r2] [--dry-run]
#   --rc-r2 : R2を逆相補（bwaで正しくペアにならない場合に試す。既定はなし）
#
set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
SS="data/samplesheet.tsv"; FQ="data/circleseq/fastq"; ALN="results/alignments"; WORK="work"
PYSPLIT="python/split_concat_pe.py"
# 既定で --rc-r2 ON: SRA連結は R1+revcomp(R2) 形式で、後半の逆相補が必要
# （検証: rc無しは同鎖98%/有効ペア~0%、rc有りはFR 98.5%・gap中央値226bp）
THREADS="${THREADS:-16}"; RC="--rc-r2"; DRY=0
while [ $# -gt 0 ]; do case "$1" in
  --threads) THREADS="$2";shift;; --rc-r2) RC="--rc-r2";; --no-rc-r2) RC="";; --dry-run) DRY=1;; *) echo "不明引数 $1">&2;exit 2;; esac; shift; done
command -v fasterq-dump >/dev/null || { echo "fasterq-dump が必要" >&2; exit 1; }
command -v prefetch >/dev/null 2>&1 && HAVE_PF=1 || HAVE_PF=0

runs=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{gsub(/\r/,"");
  if($(h["model"])~/^CIRCLEseq/ && $(h["layout"])=="SE") print $(h["run_accession"])}' "$SS")
echo "対象(SE CIRCLE-seq): $(echo "$runs"|grep -c .) 件  rc-r2=${RC:-none}"
[ "$DRY" -eq 1 ] && { echo "$runs"; exit 0; }

n=0; skip=0; fail=0
for run in $runs; do
  f1="$FQ/${run}_1.fastq.gz"; f2="$FQ/${run}_2.fastq.gz"
  # 既に分割PE(各~151bp)なら skip。ただし gzip 完全性を検証（途中終了の壊れPEは再取得）
  if [ -s "$f1" ] && [ -s "$f2" ]; then
    if gzip -t "$f1" 2>/dev/null && gzip -t "$f2" 2>/dev/null; then
      L=$(zcat "$f1" 2>/dev/null | head -2 | tail -1 | tr -d '\n' | wc -c)
      if [ "$L" -gt 0 ] && [ "$L" -lt 200 ]; then echo "[done] $run 分割PE既存(len=$L)"; skip=$((skip+1)); continue; fi
    else
      echo "[redo] $run 既存PEが破損（途中終了?）— 再取得"; rm -f "$f1" "$f2"
    fi
  fi
  echo "==== $run 連結取得→分割 ===="
  tmp="$FQ/.cc_$run"; rm -rf "$tmp"; mkdir -p "$tmp"
  # (0) 既存の単一fastq（前回の取得失敗の残骸など）が連結長(>=200bp)なら再取得せず流用
  src=""
  for cand in "$FQ/${run}.fastq.gz" "$FQ/${run}.fastq"; do
    if [ -s "$cand" ]; then
      rl=$( { zcat "$cand" 2>/dev/null || cat "$cand"; } | head -2 | tail -1 | tr -d '\n' | wc -c )
      if [ "$rl" -ge 200 ]; then src="$cand"; echo "  既存単一fastq流用(len=$rl, 連結リードとみなす・再取得スキップ): $(basename "$cand")"; break
      else echo "  既存単一fastq(len=$rl)は連結ではない→通常取得へ"; fi
    fi
  done
  if [ -z "$src" ]; then
    [ "$HAVE_PF" -eq 1 ] && { echo "  prefetch..."; prefetch -O "$tmp" "$run" >/dev/null 2>&1 || prefetch "$run" >/dev/null 2>&1 || true; }
    echo "  fasterq-dump..."
    if ! fasterq-dump --split-files --progress -e "$THREADS" -O "$tmp" "$run"; then
      echo "  [fail] $run fasterq-dump"; rm -rf "$tmp"; fail=$((fail+1)); continue
    fi
    src=$(ls "$tmp/${run}"*.fastq 2>/dev/null | head -1)
    if [ -z "$src" ] || [ ! -s "$src" ]; then echo "  [fail] $run 取得物なし"; rm -rf "$tmp"; fail=$((fail+1)); continue; fi
  fi
  echo "  連結分割: $(basename "$src")"
  if ! python3 "$PYSPLIT" "$src" "$tmp/out" $RC; then echo "  [fail] $run 分割失敗"; rm -rf "$tmp"; fail=$((fail+1)); continue; fi
  # 完全性確認後に本配置（アトミック=レジューム安全）
  if ! gzip -t "$tmp/out_1.fastq.gz" 2>/dev/null || ! gzip -t "$tmp/out_2.fastq.gz" 2>/dev/null; then
    echo "  [fail] $run 分割出力が不完全"; rm -rf "$tmp"; fail=$((fail+1)); continue
  fi
  mv -f "$tmp/out_1.fastq.gz" "$f1"; mv -f "$tmp/out_2.fastq.gz" "$f2"
  rm -rf "$tmp"
  # 旧ゴミ掃除（連結の生 _1.fastq や ENA単一、旧SE BAM / 旧work）
  rm -f "$FQ/${run}.fastq.gz" "$FQ/${run}.fastq" "$FQ/${run}_1.fastq" "$FQ/${run}_2.fastq"
  for m in CIRCLEseq_SpCas9_hg38 CIRCLEseq_Control_hg38; do
    rm -f "$ALN/$m/${run}.sorted.bam" "$ALN/$m/${run}.sorted.bam.bai" "$ALN/$m/${run}.sorted.flagstat.txt"
    rm -rf "$WORK/$m/${run}" "$WORK/$m/${run}_features.npy" "$WORK/$m/${run}_meta.tsv"
  done
  L1=$(zcat "$f1"|head -2|tail -1|tr -d '\n'|wc -c)
  echo "  [ok] $run PE化 (_1/_2 各 ~${L1}bp)"; n=$((n+1))
done
echo
echo "完了。PE化=$n 既存=$skip 失敗=$fail"
echo "次: ./build_samplesheet.py && ./run_pipeline.sh && ./train_models.sh --model CIRCLEseq_SpCas9_hg38 --force-learn"
