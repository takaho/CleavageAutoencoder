#!/usr/bin/env bash
# run_250917.sh - 250917_CIRCLE-Seq (HEK293=hg38, Mouse-Brain/Tail=mm10) の共通モデル解析
#
#   種ごとに共通AEモデルを学習 -> 潜在空間クラスタリングで on-target クラスター同定
#   -> parapeak(NTCをcontrol)で有意なオフターゲットを検出
#
# 前提: 6本の name-sorted BAM (bowtie2済み) が $BAMSRC にあること。
#       参照FASTA(genome.fa)が train_models.sh の既定パスにあること。
#
# 使い方:
#   bash run_250917.sh --bamsrc /home/data/endo/250917_CIRCLE-Seq            # 全部
#   bash run_250917.sh --bamsrc DIR --steps stage,train                      # 一部だけ
#   bash run_250917.sh --steps report                                        # 可視化のみ
#   bash run_250917.sh --bamsrc DIR --matched-control                        # 組織ごとのNTCで検定
#   bash run_250917.sh --steps parapeak,report --no-control                  # NTCを使わず局所背景で検定
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"
[ -f "$SCRIPT_DIR/env_local.sh" ] && . "$SCRIPT_DIR/env_local.sh"   # ローカル実行用の環境

BAMSRC=""                      # 6本のBAMがあるディレクトリ
SS="data/samplesheet_250917.tsv"
TG="data/targets_250917.tsv"
OUT="out250917"
THREADS=16
EPOCHS=100
STEPS="stage,train,cluster,parapeak,report"
CLUSTER_MAXPTS=200000
MATCHED=0                      # 1: Target毎に同一組織のNTCをcontrolにする
NOCTL=0                        # 1: control を使わず局所バックグラウンドのみで検定
PPBIN="${PARAPEAK_BIN:-parapeak}"; PPPY="${PARAPEAK_PY:-python3}"
QVAL=0.01

while [ $# -gt 0 ]; do case "$1" in
  --bamsrc) BAMSRC="$2"; shift 2;;
  --outdir) OUT="$2"; shift 2;;
  --threads) THREADS="$2"; shift 2;;
  --epochs) EPOCHS="$2"; shift 2;;
  --steps) STEPS="$2"; shift 2;;
  --cluster-maxpts) CLUSTER_MAXPTS="$2"; shift 2;;
  --matched-control) MATCHED=1; shift;;
  --no-control) NOCTL=1; shift;;
  --parapeak-bin) PPBIN="$2"; shift 2;;
  --parapeak-python) PPPY="$2"; shift 2;;
  -q) QVAL="$2"; shift 2;;
  -h|--help) sed -n '2,16p' "$0"; exit 0;;
  *) echo "unknown: $1" >&2; exit 2;;
esac; done

has(){ case ",$STEPS," in *",$1,"*) return 0;; *) return 1;; esac; }

# ---- 実行環境に応じてデータ/ゲノムの場所を自動解決 (macOSネイティブ / Linux VM 両対応) ----
pick(){ for d in "$@"; do [ -n "$d" ] && [ -d "$d" ] && { echo "$d"; return 0; }; done; }
DATA_ROOT="${BAMSRC:-$(pick "/Volumes/Analysis/CIRCLEseq/250917_CIRCLE-Seq" "$HOME/mnt/250917_CIRCLE-Seq")}"
# GENOME_DIR / BLACKLIST_DIR は configure.sh の設定が最優先
GEN_ROOT="$(pick "${GENOME_DIR:-}" "/Volumes/Analysis/references/genomes" "$HOME/mnt/genomes")"
BAMSRC="${BAMSRC:-$DATA_ROOT}"
# refs/<asm>/genome.fa を現環境の実体へ貼り直す (.fai は内容が同じなので再利用可)
if [ -n "$GEN_ROOT" ]; then
  for A in hg38 mm10; do
    mkdir -p "$SCRIPT_DIR/refs/$A"
    for cand in "$GEN_ROOT/$A/genome.fa" "$GEN_ROOT/$A.fa" "$GEN_ROOT/$A.mfa" "$GEN_ROOT/$A.fasta"; do
      [ -f "$cand" ] && { ln -sfn "$cand" "$SCRIPT_DIR/refs/$A/genome.fa"
                          [ -f "$cand.fai" ] && ln -sfn "$cand.fai" "$SCRIPT_DIR/refs/$A/genome.fa.fai"
                          break; }
    done
  done
fi
echo "[env] DATA_ROOT=$DATA_ROOT"
BL_ROOT="$(pick "${BLACKLIST_DIR:-}" "/Volumes/Analysis/references/blacklist" "$HOME/mnt/blacklist")"
blacklist_for(){ [ -n "$BL_ROOT" ] || return 0
  case "$1" in *_hg38) f="$BL_ROOT/hg38-blacklist.v2.bed.gz";; *_mm10) f="$BL_ROOT/mm10-blacklist.v2.bed.gz";; *) return 0;; esac
  [ -f "$f" ] && echo "$f"; }
echo "[env] GEN_ROOT=$GEN_ROOT"
echo "[env] BL_ROOT=$BL_ROOT"
MODELS="CIRCLEseq_SpCas9_hg38 CIRCLEseq_SpCas9_mm10"
log(){ printf '\033[36m[%s]\033[0m %s\n' "$(date +%H:%M:%S)" "$*" >&2; }

# ---------- 0. BAM を results/alignments/<model>/<run>.sorted.bam に配置 ----------
if has stage; then
  [ -n "$BAMSRC" ] || { echo "--bamsrc が必要です" >&2; exit 1; }
  log "BAM を配置: $BAMSRC"
  awk -F'\t' 'NR>1{print $1"\t"$7}' "$SS" | while IFS=$'\t' read -r run model; do
    mkdir -p "$OUT/alignments/$model"
    dst="$OUT/alignments/$model/${run}.sorted.bam"
    [ -s "$dst" ] && { echo "  [skip] $run (既存)"; continue; }
    src=""
    for cand in "$BAMSRC/${run}.bam" "$BAMSRC/${run}.sorted.bam"; do
      [ -s "$cand" ] && { src="$cand"; break; }
    done
    [ -n "$src" ] || { echo "  [WARN] BAM 不在: $run"; continue; }
    ln -sf "$(cd "$(dirname "$src")" && pwd)/$(basename "$src")" "$dst"
    echo "  [ok] $run -> $dst"
  done
fi

# ---------- 1. 種ごとに共通モデルを学習 ----------
if has train; then
  for M in $MODELS; do
    log "共通モデル学習: $M"
    BL="$(blacklist_for "$M")"
    bash ./train_models.sh --samplesheet "$SS" --targets "$TG" ${BL:+--blacklist "$BL"} \
         --alndir "$OUT/alignments" --work "$OUT/work" --models "$OUT/models" \
         --genome-hg38 "$SCRIPT_DIR/refs/hg38" --genome-mm10 "$SCRIPT_DIR/refs/mm10" \
         --model "$M" --epochs "$EPOCHS" --threads "$THREADS" --include-control
  done
fi

# ---------- 2. 潜在空間クラスタリング(共通モデル) ----------
if has cluster; then
  for M in $MODELS; do
    log "クラスタリング: $M"
    bash ./run_cluster.sh --model-name "$M" --targets "$TG" \
         --work "$OUT/work" --models-dir "$OUT/models" --out "$OUT/clusters" \
         --ot-source auto --mm-threshold 1 \
         --no-stability --max-cluster-points "$CLUSTER_MAXPTS"
  done
fi

# ---------- 3. parapeak (NTC を control) ----------
if has parapeak; then
  if [ "$MATCHED" -eq 1 ]; then
    # 組織ごとに Target vs 同一組織NTC
    while IFS=$'\t' read -r t n m; do
      BLP="$(blacklist_for "$m")"
      log "parapeak(matched): $t  vs  $n"
      CTL=""; if [ "$NOCTL" -eq 0 ]; then CTL="--control $n"; fi
      bash ./run_parapeak.sh --model-name "$m" --outdir "$OUT" --targets "$TG" \
           $CTL --use-full-bam -q "$QVAL" ${BLP:+--blacklist "$BLP"} \
           --parapeak-bin "$PPBIN" --python "$PPPY"
    done <<'PAIR'
HEK293-Target	HEK293-NTC	CIRCLEseq_SpCas9_hg38
Mouse-Brain-Target	Mouse-Brain-NTC	CIRCLEseq_SpCas9_mm10
Mouse-Tail-Target	Mouse-Tail-NTC	CIRCLEseq_SpCas9_mm10
PAIR
  else
    BLH="$(blacklist_for CIRCLEseq_SpCas9_hg38)"; BLM="$(blacklist_for CIRCLEseq_SpCas9_mm10)"
    log "parapeak: hg38 (control=HEK293-NTC)"
    CTLH=""; if [ "$NOCTL" -eq 0 ]; then CTLH="--control HEK293-NTC"; fi
    bash ./run_parapeak.sh --model-name CIRCLEseq_SpCas9_hg38 --outdir "$OUT" --targets "$TG" \
         $CTLH --use-full-bam -q "$QVAL" ${BLH:+--blacklist "$BLH"} \
         --parapeak-bin "$PPBIN" --python "$PPPY"
    log "parapeak: mm10 (control=Mouse-Brain-NTC,Mouse-Tail-NTC)"
    CTLM=""; if [ "$NOCTL" -eq 0 ]; then CTLM="--control Mouse-Brain-NTC,Mouse-Tail-NTC"; fi
    bash ./run_parapeak.sh --model-name CIRCLEseq_SpCas9_mm10 --outdir "$OUT" --targets "$TG" \
         $CTLM --use-full-bam -q "$QVAL" ${BLM:+--blacklist "$BLM"} \
         --parapeak-bin "$PPBIN" --python "$PPPY"
  fi
fi

# ---------- 4. 可視化レポート ----------
if has report; then
  log "可視化レポート生成"
  python3 "$SCRIPT_DIR/python/report_250917.py" --outdir "$OUT" -q "$QVAL" --targets "$TG" ${FLANK:+--flank "$FLANK"}
  log "レポート: $OUT/report/index.html"
fi

log "完了。出力: $OUT/{work,models,clusters,parapeak,report}"
