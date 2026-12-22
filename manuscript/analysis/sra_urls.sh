#!/usr/bin/env bash
# sra_urls.sh — アクセッションから FASTQ の直リンクを引く(ENA Portal API)。
# Claude の実行環境からは ENA に到達できないので、ユーザーのターミナルで実行する。
#
#   bash sra_urls.sh SRR27922569 SRR27922570 ...   # run を直接
#   bash sra_urls.sh SRS22584167                   # sample/study から配下の run を展開
#   bash sra_urls.sh --wget SRR30589043            # wget 用の URL だけを出力
#   bash sra_urls.sh --aspera SRR30589043          # Aspera (fasp) パスを出力
#
# 出力: run_accession / fastq_ftp / fastq_bytes / fastq_md5 のタブ区切り
set -uo pipefail
API="https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS="run_accession,experiment_accession,sample_accession,study_accession,library_strategy,instrument_platform,read_count,fastq_ftp,fastq_bytes,fastq_md5"
MODE=table
ACCS=()
while [ $# -gt 0 ]; do case "$1" in
  --wget) MODE=wget;; --aspera) MODE=aspera; FIELDS="${FIELDS/fastq_ftp/fastq_aspera}";;
  --md5) MODE=md5;;
  -h|--help) sed -n '2,12p' "$0"; exit 0;;
  *) ACCS+=("$1");;
esac; shift; done
[ ${#ACCS[@]} -gt 0 ] || { echo "アクセッションを指定してください" >&2; exit 2; }

for a in "${ACCS[@]}"; do
  url="$API?accession=$a&result=read_run&fields=$FIELDS&format=tsv&download=false&limit=0"
  out="$(curl -sS --fail --retry 3 "$url" 2>/dev/null)" || { echo "[fail] $a" >&2; continue; }
  case "$MODE" in
    table) [ -n "$out" ] && { echo "$out" | sed -n "1p"; echo "$out" | sed -n '2,$p'; } ;;
    wget)  echo "$out" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}
             {n=split($(h["fastq_ftp"]),a,";"); for(i=1;i<=n;i++) if(a[i]!="") print "https://"a[i]}' ;;
    aspera) echo "$out" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}
             {n=split($(h["fastq_aspera"]),a,";"); for(i=1;i<=n;i++) if(a[i]!="") print "era-fasp@"a[i]}' ;;
    md5)   echo "$out" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}
             {nf=split($(h["fastq_ftp"]),f,";"); nm=split($(h["fastq_md5"]),m,";");
              for(i=1;i<=nf;i++) if(f[i]!="") {split(f[i],p,"/"); print m[i]"  "p[length(p)]}}' ;;
  esac
done
