#!/usr/bin/env bash
# run_public.sh — 公開データ(Tsai 2015/2017 ほか)での共通モデル解析。論文の再現用。
#
#   bash manuscript/analysis/run_public.sh --model EMX1_hg38 \
#        --samplesheet data/samplesheet_pilot_emx1.tsv \
#        --targets     data/targets_pilot_emx1.tsv \
#        --outdir      out_pilot
#
# targets.tsv に role 列(target/control)と enzyme / pam / pam_side 列を置くことで、
# 1つの共通モデルに CIRCLE-seq と GUIDE-seq、SpCas9 と Cas12a を混在できる。
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"; cd "$SCRIPT_DIR"
[ -f env_local.sh ] && . ./env_local.sh

MODEL=""; SS=""; TG=""; OUT="out_pilot"; STEPS="train,cluster,parapeak,report"
THREADS="$( (command -v nproc >/dev/null && nproc) || sysctl -n hw.ncpu 2>/dev/null || echo 8)"
EPOCHS=100; QVAL=0.01; MINPILEUP=10; CLUSTER_MAXPTS=200000; NOCTL=0
while [ $# -gt 0 ]; do case "$1" in
  --model) MODEL="$2"; shift 2;;
  --samplesheet) SS="$2"; shift 2;;
  --targets) TG="$2"; shift 2;;
  --outdir) OUT="$2"; shift 2;;
  --steps) STEPS="$2"; shift 2;;
  --threads) THREADS="$2"; shift 2;;
  --epochs) EPOCHS="$2"; shift 2;;
  --min-pileup) MINPILEUP="$2"; shift 2;;
  --cluster-maxpts) CLUSTER_MAXPTS="$2"; shift 2;;
  --no-control) NOCTL=1; shift;;
  -q) QVAL="$2"; shift 2;;
  -h|--help) sed -n '2,12p' "$0"; exit 0;;
  *) echo "unknown: $1" >&2; exit 2;;
esac; done
[ -n "$MODEL" ] && [ -n "$SS" ] && [ -n "$TG" ] || { echo "--model/--samplesheet/--targets は必須" >&2; exit 2; }

has(){ case ",$STEPS," in *",$1,"*) return 0;; *) return 1;; esac; }
log(){ printf '\033[36m[%s]\033[0m %s\n' "$(date +%H:%M:%S)" "$*" >&2; }
pick(){ for d in "$@"; do [ -n "$d" ] && [ -d "$d" ] && { echo "$d"; return 0; }; done; }

GEN_ROOT="$(pick "${GENOME_DIR:-}" /Volumes/Analysis/references/genomes "$HOME/mnt/genomes")"
BL_ROOT="$(pick "${BLACKLIST_DIR:-}" /Volumes/Analysis/references/blacklist "$HOME/mnt/blacklist")"
ASM="${MODEL##*_}"
mkdir -p "refs/$ASM"
for cand in "$GEN_ROOT/$ASM/genome.fa" "$GEN_ROOT/$ASM.fa" "$GEN_ROOT/$ASM.mfa"; do
  [ -f "$cand" ] && { ln -sfn "$cand" "refs/$ASM/genome.fa"
                      [ -f "$cand.fai" ] && ln -sfn "$cand.fai" "refs/$ASM/genome.fa.fai"; break; }
done
BL=""; [ -n "$BL_ROOT" ] && [ -f "$BL_ROOT/${ASM}-blacklist.v2.bed.gz" ] && BL="$BL_ROOT/${ASM}-blacklist.v2.bed.gz"
log "model=$MODEL asm=$ASM genome=refs/$ASM/genome.fa blacklist=${BL:-なし}"

# role 列から control の run を取得
controls="$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}
  ("role" in h) && $(h["role"])=="control"{printf "%s%s", sep, $1; sep=","}' "$TG")"
log "control: ${controls:-なし}"

if has train; then
  log "共通モデル学習: $MODEL"
  bash ./train_models.sh --samplesheet "$SS" --targets "$TG" ${BL:+--blacklist "$BL"} \
       --alndir "$OUT/alignments" --work "$OUT/work" --models "$OUT/models" \
       --genome-hg38 "$SCRIPT_DIR/refs/hg38" --genome-mm10 "$SCRIPT_DIR/refs/mm10" \
       --model "$MODEL" --epochs "$EPOCHS" --threads "$THREADS" --include-control
fi

if has cluster; then
  log "潜在空間クラスタリング"
  bash ./run_cluster.sh --model-name "$MODEL" --targets "$TG" \
       --work "$OUT/work" --models-dir "$OUT/models" --out "$OUT/clusters" \
       --ot-source auto --mm-threshold 1 --no-stability \
       --max-cluster-points "$CLUSTER_MAXPTS"
fi

if has parapeak; then
  CTL=""; [ "$NOCTL" -eq 0 ] && [ -n "$controls" ] && CTL="--control $controls"
  log "parapeak ${CTL:-(control なし)}"
  bash ./run_parapeak.sh --model-name "$MODEL" --outdir "$OUT" --targets "$TG" \
       $CTL --use-full-bam -q "$QVAL" ${BL:+--blacklist "$BL"}
fi

if has report; then
  log "レポート生成"
  python3 python/report_250917.py --outdir "$OUT" -q "$QVAL" --targets "$TG" \
    --min-pileup "$MINPILEUP" --controls $(echo "${controls//,/ }") \
    --genome "$MODEL=refs/$ASM/genome.fa"
  log "レポート: $OUT/report/index.html"
fi
log "完了"
