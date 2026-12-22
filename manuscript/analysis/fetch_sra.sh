#!/usr/bin/env bash
# fetch_sra.sh — SRA から FASTQ を取得する(prefetch + fasterq-dump)。
#
# このスクリプトは Claude の実行環境では動かない(NCBI/ENA に到達できない)。
# ユーザー自身のターミナルで実行すること。
#
#   bash fetch_sra.sh --out DIR [--temp DIR] [--threads N] SRR... 
#   bash fetch_sra.sh --out DIR --dry-run SRR...     # サイズと所要容量だけ見積もる
#   bash fetch_sra.sh --out DIR --keep-sra SRR...    # .sra を消さずに残す
#
# 要点:
#   * fasterq-dump は変換時に最終 FASTQ の 7〜10 倍の一時領域を使う。
#     既定の $TMPDIR が小さいと途中で落ちるので --temp で明示する。
#   * prefetch は中断しても再開できる。fasterq-dump は最初からやり直しになる。
#   * 既に FASTQ がある run は飛ばすので、何度流しても安全。
set -uo pipefail

OUT=""; TMP=""; THREADS=""; DRY=0; KEEP=0; RUNS=()
while [ $# -gt 0 ]; do case "$1" in
  --out) OUT="$2"; shift 2;;
  --temp) TMP="$2"; shift 2;;
  --threads) THREADS="$2"; shift 2;;
  --dry-run) DRY=1; shift;;
  --keep-sra) KEEP=1; shift;;
  -h|--help) sed -n '2,18p' "$0"; exit 0;;
  -*) echo "unknown: $1" >&2; exit 2;;
  *) RUNS+=("$1"); shift;;
esac; done

[ -n "$OUT" ] || { echo "[error] --out は必須" >&2; exit 2; }
[ ${#RUNS[@]} -gt 0 ] || { echo "[error] SRR を1つ以上指定" >&2; exit 2; }
[ -n "$THREADS" ] || THREADS="$( (command -v nproc >/dev/null && nproc) || sysctl -n hw.ncpu 2>/dev/null || echo 8)"
mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"
[ -n "$TMP" ] || TMP="$OUT/.fqtmp"        # 既定で出力先と同じディスクに置く
mkdir -p "$TMP"; TMP="$(cd "$TMP" && pwd)"
SRADIR="$OUT/.sra"; mkdir -p "$SRADIR"

for c in prefetch fasterq-dump; do
  command -v "$c" >/dev/null 2>&1 || {
    echo "[error] $c がありません。sra-tools を入れてください:" >&2
    echo "        conda install -c bioconda sra-tools" >&2
    echo "        # または  brew install sratoolkit" >&2
    exit 1; }
done
GZ="gzip"; command -v pigz >/dev/null 2>&1 && GZ="pigz -p $THREADS"

avail(){ df -k "$1" 2>/dev/null | awk 'NR==2{printf "%.0f", $4/1048576}'; }   # GiB
echo "[env] out=$OUT"
echo "[env] temp=$TMP  (空き $(avail "$TMP") GiB)  threads=$THREADS  gzip=${GZ%% *}"
[ "$(avail "$TMP")" -lt 100 ] 2>/dev/null && \
  echo "[warn] 一時領域の空きが 100 GiB 未満です。--temp で大きいディスクを指定してください。" >&2

ok=0; ng=0
for r in "${RUNS[@]}"; do
  if ls "$OUT/${r}"*.fastq.gz >/dev/null 2>&1; then echo "[skip] $r (FASTQ 既存)"; continue; fi
  echo "=== $r ==="

  # --- 1) prefetch(再開可能・サイズ上限なし) ---
  if [ ! -s "$SRADIR/$r/$r.sra" ] && [ ! -s "$SRADIR/$r.sra" ]; then
    if [ "$DRY" -eq 1 ]; then echo "  [dry] prefetch $r"; else
      prefetch --max-size u --progress -O "$SRADIR" "$r" || { echo "  [fail] prefetch $r"; ng=$((ng+1)); continue; }
    fi
  else
    echo "  [skip] prefetch (.sra 既存)"
  fi
  sra="$(ls -1 "$SRADIR/$r/$r.sra" "$SRADIR/$r.sra" 2>/dev/null | head -1)"

  # --- 2) 所要容量の見積もり ---
  if [ -n "$sra" ]; then
    sz=$(du -m "$sra" | cut -f1)
    echo "  .sra=${sz} MiB  →  一時領域に約 $((sz*8/1024)) GiB 必要(目安)"
    if [ "$DRY" -eq 0 ] && [ "$(avail "$TMP")" -lt $((sz*8/1024+5)) ] 2>/dev/null; then
      echo "  [fail] $r : 一時領域が足りません"; ng=$((ng+1)); continue
    fi
  fi
  [ "$DRY" -eq 1 ] && { echo "  [dry] fasterq-dump $r"; continue; }

  # --- 3) fasterq-dump(--temp を明示するのが肝) ---
  fasterq-dump --split-files --skip-technical --threads "$THREADS" \
      --temp "$TMP" --outdir "$OUT" "$sra" \
    || { echo "  [fail] fasterq-dump $r"; ng=$((ng+1)); rm -rf "$TMP"/*; continue; }

  # --- 4) 圧縮 ---
  for f in "$OUT/${r}"*.fastq; do [ -f "$f" ] && { echo "  [gzip] $(basename "$f")"; $GZ -f "$f"; }; done
  [ "$KEEP" -eq 0 ] && rm -rf "$SRADIR/$r" "$SRADIR/$r.sra"
  rm -rf "$TMP"/* 2>/dev/null
  ok=$((ok+1)); echo "  [ok] $r"
done

rmdir "$TMP" 2>/dev/null; [ "$KEEP" -eq 0 ] && rmdir "$SRADIR" 2>/dev/null
echo; echo "完了: 成功 $ok / 失敗 $ng  → $OUT"
ls -lh "$OUT"/*.fastq.gz 2>/dev/null | tail -20
