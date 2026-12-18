#!/usr/bin/env bash
# chunk_features.sh - make_ae_input を分割+並列で実行し、完了したサンプルを結合する。
#   1回の呼び出しで 1ラウンド(最大 --jobs 本の並列チャンク)を実行して終了する(再開可能)。
#   bash chunk_features.sh [--out out250917] [--chunk 160000] [--jobs 3] [--rounds 2]
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"; cd "$SCRIPT_DIR"
. ./env_local.sh
OUT="out250917"; CHUNK=160000; JOBS=3; ROUNDS=1
SS="data/samplesheet_250917.tsv"; TG="data/targets_250917.tsv"
while [ $# -gt 0 ]; do case "$1" in
  --out) OUT="$2"; shift 2;; --chunk) CHUNK="$2"; shift 2;;
  --jobs) JOBS="$2"; shift 2;; --rounds) ROUNDS="$2"; shift 2;;
  *) echo "unknown $1" >&2; exit 2;; esac; done

tget(){ awk -F'\t' -v r="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next} $1==r{if(c in h)print $(h[c]);exit}' "$TG"; }
pick(){ for d in "$@"; do [ -d "$d" ] && { echo "$d"; return 0; }; done; }
GEN_ROOT="$(pick "/Volumes/Analysis/references/genomes" "$HOME/mnt/genomes")"
if [ -n "$GEN_ROOT" ]; then
  mkdir -p "$SCRIPT_DIR/refs/hg38" "$SCRIPT_DIR/refs/mm10"
  [ -f "$GEN_ROOT/hg38.fa" ]  && ln -sfn "$GEN_ROOT/hg38.fa"  "$SCRIPT_DIR/refs/hg38/genome.fa"
  [ -f "$GEN_ROOT/mm10.mfa" ] && ln -sfn "$GEN_ROOT/mm10.mfa" "$SCRIPT_DIR/refs/mm10/genome.fa"
fi
genome_for(){ case "$1" in *_hg38) echo "$SCRIPT_DIR/refs/hg38";; *_mm10) echo "$SCRIPT_DIR/refs/mm10";; esac; }
BL_ROOT="$(pick "/Volumes/Analysis/references/blacklist" "$HOME/mnt/blacklist")"
blacklist_for(){ [ -n "$BL_ROOT" ] || return 0
  case "$1" in *_hg38) f="$BL_ROOT/hg38-blacklist.v2.bed.gz";; *_mm10) f="$BL_ROOT/mm10-blacklist.v2.bed.gz";; *) return 0;; esac
  [ -f "$f" ] && echo "$f"; }

# 完了サンプルの結合
finalize(){
  while IFS=$'\t' read -r run model; do
    W="$OUT/work/$model"; P="$W/parts"
    [ -s "$W/${run}_features.npy" ] && continue
    n=$(ls "$P/${run}.p"*_features.npy 2>/dev/null | wc -l | tr -d ' '); [ "$n" -gt 0 ] || continue
    last="$P/${run}.p$(printf '%03d' $((n-1)))"
    grep -q '^eof=1' "$last.chunkinfo" 2>/dev/null || continue
    echo "[concat] $run : $n チャンク"
    args=(); for f in $(ls "$P/${run}.p"*_features.npy | sort); do args+=("${f%_features.npy}"); done
    python3 python/concat_parts.py -o "$W/$run" --run "$run" "${args[@]}" && { rm -f "$P/${run}.p"*; echo "[done] $run"; }
  done < <(awk -F'\t' 'NR>1{print $1"\t"$7}' "$SS")
}

run_chunk(){ # run model
  local run="$1" model="$2"
  local W="$OUT/work/$model" P="$OUT/work/$model/parts"; mkdir -p "$P"
  local bam="$OUT/alignments/$model/${run}.sorted.bam"
  local grna pam genome n skip outp
  grna="$(tget "$run" grna)"; pam="$(tget "$run" pam)"; genome="$(genome_for "$model")"
  bl="$(blacklist_for "$model")"
  n=$(ls "$P/${run}.p"*_features.npy 2>/dev/null | wc -l | tr -d ' ')
  skip=$((n*CHUNK)); outp="$P/${run}.p$(printf '%03d' "$n")"
  python3 python/make_ae_input.py -i "$bam" -g "$genome" --grna "$grna" \
     --protocol circleseq --enzyme "$model" ${pam:+--pam "$pam"} ${bl:+--blacklist "$bl"} \
     --skip-groups "$skip" --max-groups "$CHUNK" -o "$outp" > "$outp.log" 2>&1
  local rc=$?
  if [ $rc -ne 0 ]; then echo "[fail] $run p$n rc=$rc"; tail -2 "$outp.log"; rm -f "$outp"*; return 1; fi
  echo "[ok] $run p$n rows=$(python3 -c "import numpy as np;print(np.load('$outp'+'_features.npy',mmap_mode='r').shape[0])" 2>/dev/null) eof=$(grep -o 'eof=[01]' "$outp.chunkinfo"|cut -d= -f2)"
}

finalize
for r in $(seq 1 "$ROUNDS"); do
  pending=(); 
  while IFS=$'\t' read -r run model; do
    W="$OUT/work/$model"; P="$W/parts"
    [ -s "$W/${run}_features.npy" ] && continue
    n=$(ls "$P/${run}.p"*_features.npy 2>/dev/null | wc -l | tr -d ' ')
    if [ "$n" -gt 0 ] && grep -q '^eof=1' "$P/${run}.p$(printf '%03d' $((n-1))).chunkinfo" 2>/dev/null; then continue; fi
    pending+=("$run	$model")
  done < <(awk -F'\t' 'NR>1{print $1"\t"$7}' "$SS")
  [ ${#pending[@]} -eq 0 ] && { echo "[round $r] 残りなし"; break; }
  echo "[round $r] 並列 $JOBS / 残 ${#pending[@]} サンプル"
  i=0
  for e in "${pending[@]}"; do
    [ $i -ge "$JOBS" ] && break
    run="${e%%	*}"; model="${e##*	}"
    run_chunk "$run" "$model" & i=$((i+1))
  done
  wait
  finalize
done
tot=$(awk -F'\t' 'NR>1' "$SS" | wc -l | tr -d ' '); fin=0
while IFS=$'\t' read -r run model; do [ -s "$OUT/work/$model/${run}_features.npy" ] && fin=$((fin+1)); done < <(awk -F'\t' 'NR>1{print $1"\t"$7}' "$SS")
echo "[status] 特徴量完成 $fin / $tot"; [ "$fin" -eq "$tot" ] && echo "FEATURES_ALL_DONE"
