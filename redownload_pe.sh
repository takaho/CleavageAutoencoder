#!/usr/bin/env bash
#
# redownload_pe.sh
# SE検出された CIRCLE-seq run を PE(_1/_2) で取得し直す。
# 取得順: fasterq-dump --split-files → fastq-dump --split-files --gzip → ENA直URL。
# 取得成功した run は 旧single fastq / 旧SE BAM / 旧中間(work) を削除し、PE再整列対象にする。
#
# 使い方: ./redownload_pe.sh [--dry-run]
#
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; cd "$SCRIPT_DIR"
SS="data/samplesheet.tsv"
META="data/circleseq/circleseq_SRP103697_runs.tsv"
FQDIR="data/circleseq/fastq"; ALN="results/alignments"; WORK="work"
THREADS="${THREADS:-6}"
DRY=0; [ "${1:-}" = "--dry-run" ] && DRY=1
command -v curl >/dev/null || true
HAVE_FQD=0; command -v fasterq-dump >/dev/null 2>&1 && HAVE_FQD=1
HAVE_FD=0;  command -v fastq-dump   >/dev/null 2>&1 && HAVE_FD=1
HAVE_PF=0;  command -v prefetch     >/dev/null 2>&1 && HAVE_PF=1
mkdir -p "$FQDIR"
[ -f "$SS" ] || { echo "samplesheet がありません" >&2; exit 1; }

ftp_of(){ awk -F'\t' -v r="$1" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i}{gsub(/\r/,"")} $1==r{print $(h["fastq_ftp"]);exit}' "$META" 2>/dev/null; }

runs=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{gsub(/\r/,"");
        if($(h["model"])~/^CIRCLEseq/ && $(h["layout"])=="SE") print $(h["run_accession"])}' "$SS")
echo "対象(SE CIRCLE-seq): $(echo "$runs"|grep -c .) 件  (fasterq-dump:$([ $HAVE_FQD = 1 ]&&echo 有||echo 無) fastq-dump:$([ $HAVE_FD = 1 ]&&echo 有||echo 無))"
[ "$DRY" -eq 1 ] && { echo "(dry-run)"; echo "$runs"; exit 0; }

n=0; skip=0; fail=0
for run in $runs; do
  f1="$FQDIR/${run}_1.fastq.gz"; f2="$FQDIR/${run}_2.fastq.gz"
  if [ -s "$f1" ] && [ -s "$f2" ]; then echo "[done] $run PE既存"; skip=$((skip+1)); continue; fi
  echo "==== $run PE取得 ===="
  got=0; tmp="$FQDIR/.tmp_$run"; rm -rf "$tmp"; mkdir -p "$tmp"
  # 1) prefetch(.sra完全DL) → fasterq-dump
  if [ "$got" -eq 0 ] && [ "$HAVE_FQD" -eq 1 ]; then
    if [ "$HAVE_PF" -eq 1 ]; then
      echo "  prefetch 実行中（.sra完全DLでクラウドtimeout回避）..."
      prefetch -O "$tmp" "$run" >/dev/null 2>&1 || prefetch "$run" >/dev/null 2>&1 || true
    fi
    echo "  fasterq-dump 実行中（進捗表示）..."
    if fasterq-dump --split-files --progress -e "$THREADS" -O "$tmp" "$run" \
       && [ -s "$tmp/${run}_1.fastq" ] && [ -s "$tmp/${run}_2.fastq" ]; then
      gzip -c "$tmp/${run}_1.fastq" > "$f1"; gzip -c "$tmp/${run}_2.fastq" > "$f2"; got=1
      echo "  fasterq-dump 成功"
    fi
  fi
  # 2) fastq-dump
  if [ "$got" -eq 0 ] && [ "$HAVE_FD" -eq 1 ]; then
    if fastq-dump --split-files --gzip -O "$tmp" "$run" >/dev/null 2>&1 \
       && [ -s "$tmp/${run}_1.fastq.gz" ] && [ -s "$tmp/${run}_2.fastq.gz" ]; then
      mv -f "$tmp/${run}_1.fastq.gz" "$f1"; mv -f "$tmp/${run}_2.fastq.gz" "$f2"; got=1
      echo "  fastq-dump 成功"
    fi
  fi
  # 3) ENA直URL
  if [ "$got" -eq 0 ]; then
    single="$(ftp_of "$run" | cut -d';' -f1)"
    if [ -n "$single" ]; then
      [ "${single#http}" = "$single" ] && single="https://${single}"
      dir="$(dirname "$single")"; u1="$dir/${run}_1.fastq.gz"; u2="$dir/${run}_2.fastq.gz"
      if curl -sfI "$u1" >/dev/null 2>&1 && curl -sfI "$u2" >/dev/null 2>&1 \
         && curl -fL -o "$f1" "$u1" && curl -fL -o "$f2" "$u2" && [ -s "$f1" ] && [ -s "$f2" ]; then
        got=1; echo "  ENA直URL 成功"
      else rm -f "$f1" "$f2"; fi
    fi
  fi
  rm -rf "$tmp"

  if [ "$got" -eq 1 ]; then
    # 旧 single fastq / 旧SE BAM / 旧中間 を掃除（PE再整列を強制）
    rm -f "$FQDIR/${run}.fastq.gz"
    for m in CIRCLEseq_SpCas9_hg38 CIRCLEseq_Control_hg38; do
      rm -f "$ALN/$m/${run}.sorted.bam" "$ALN/$m/${run}.sorted.bam.bai" "$ALN/$m/${run}.sorted.flagstat.txt"
      rm -rf "$WORK/$m/${run}" "$WORK/$m/${run}_"*.npy "$WORK/$m/${run}_meta.tsv" 2>/dev/null
    done
    echo "  [ok] $run PE化・旧SE掃除"; n=$((n+1))
  else
    echo "  [fail] $run PE取得失敗（ツール出力を確認）"; fail=$((fail+1))
  fi
done
echo
echo "完了。PE化=$n 既存=$skip 失敗=$fail"
