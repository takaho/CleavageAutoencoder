#!/usr/bin/env bash
# fetch_sra.sh — 公共データ(SRA)を取得する。
# このスクリプトは Claude の実行環境では動きません(NCBI/ENA への接続が
# 遮断されているため)。ユーザーご自身の macOS ターミナルで実行してください。
#
#   bash fetch_sra.sh --out ./Fastq            # 既定の SRR 一覧を取得
#   bash fetch_sra.sh --out ./Fastq SRR123 ... # 任意の SRR を指定
set -uo pipefail
OUT="./Fastq"; THREADS="$( (command -v nproc >/dev/null && nproc) || sysctl -n hw.ncpu 2>/dev/null || echo 8)"
RUNS=()
while [ $# -gt 0 ]; do case "$1" in
  --out) OUT="$2"; shift 2;;
  --threads) THREADS="$2"; shift 2;;
  -h|--help) sed -n '2,10p' "$0"; exit 0;;
  *) RUNS+=("$1"); shift;;
esac; done

# 既定: 会話で挙がった GUIDE-seq / 追加データセット
if [ ${#RUNS[@]} -eq 0 ]; then
  RUNS=(SRR30589043 SRR27922569 SRR27922570 SRR27922571 SRR27922572)
fi

command -v fasterq-dump >/dev/null 2>&1 || {
  echo "[error] sra-tools がありません。先に導入してください:" >&2
  echo "        conda install -c bioconda sra-tools   # または brew install sratoolkit" >&2
  exit 1; }

mkdir -p "$OUT"
for r in "${RUNS[@]}"; do
  if ls "$OUT/${r}"*.fastq.gz >/dev/null 2>&1; then echo "[skip] $r (既存)"; continue; fi
  echo "[get ] $r"
  prefetch --max-size u "$r" -O "$OUT/.sra" || { echo "[fail] prefetch $r"; continue; }
  fasterq-dump --split-files --threads "$THREADS" -O "$OUT" "$OUT/.sra/$r" \
    || { echo "[fail] fasterq-dump $r"; continue; }
  for f in "$OUT/${r}"*.fastq; do [ -f "$f" ] && gzip -f "$f"; done
done
echo "完了: $OUT"
