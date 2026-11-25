#!/usr/bin/env bash
#
# batch_pca_compare.sh
# 全fastqで学習した「共通モデル」 と 各サンプル単体で学習した「個別AE」 の
# PCA 図をサンプルごとに並べて比較する(各 run: common/indiv/compare の3枚)。
# N サンプルなら common+indiv で 2N 枚の PCA 図が得られる。
#
# 前提: run_all.sh / train_models.sh 実行後。
#   共通モデル = <models>/<model>/model.h5、特徴量 = <work>/<model>/<run>_features.npy
#
# 使い方:
#   bash batch_pca_compare.sh --model-name binds122 --outdir out
#   bash batch_pca_compare.sh --model-name M --outdir out --epochs 150 --ot-source cas
#
# 出力: <outdir>/pca_compare/<model>/<run>.{common,indiv,compare}.png
#
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

MODELNAME=""; OUTDIR=""; TARGETS="data/targets.tsv"; THREADS=8; EPOCHS=""; PYX=()
while [ $# -gt 0 ]; do case "$1" in
  --model-name|--model) MODELNAME="$2"; shift ;;
  --outdir)             OUTDIR="$2"; shift ;;
  --targets)            TARGETS="$2"; shift ;;
  --threads)            THREADS="$2"; shift ;;
  --epochs)             EPOCHS="$2"; shift ;;
  --window)             PYX+=(--window "$2"); shift ;;
  --mm-threshold)       PYX+=(--mm-threshold "$2"); shift ;;
  --ot-source)          PYX+=(--ot-source "$2"); shift ;;
  --min-cluster-size)   PYX+=(--min-cluster-size "$2"); shift ;;
  --min-samples)        PYX+=(--min-samples "$2"); shift ;;
  -h|--help) grep '^#' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
  *) echo "不明引数 $1" >&2; exit 2 ;;
esac; shift; done

[ -n "$MODELNAME" ] || { echo "--model-name が必要" >&2; exit 2; }
if [ -n "$OUTDIR" ]; then WORK="$OUTDIR/work"; MODELS="$OUTDIR/models"; OUT="$OUTDIR/pca_compare/$MODELNAME";
else WORK="work"; MODELS="models"; OUT="results/pca_compare/$MODELNAME"; fi
COMMON="$MODELS/$MODELNAME"
mwork="$WORK/$MODELNAME"
[ -f "$COMMON/model.h5" ] || { echo "共通モデルがありません: $COMMON/model.h5" >&2; exit 1; }
[ -d "$mwork" ] || { echo "特徴量ディレクトリがありません: $mwork" >&2; exit 1; }
mkdir -p "$OUT" "$OUT/indiv_models"
EP=""; [ -n "$EPOCHS" ] && EP="--epochs $EPOCHS"

n=0
for f in "$mwork"/*_features.npy; do
  bn=$(basename "$f"); [ "$bn" = "combined_features.npy" ] && continue
  run="${bn%_features.npy}"
  m="$mwork/${run}_meta.tsv"; [ -f "$m" ] || { echo "[skip] $run meta無"; continue; }
  echo "==== $run ===="
  indiv="$OUT/indiv_models/$run"
  # 1) 個別サンプルAEを学習(このサンプルのみ)
  if [ ! -f "$indiv/model.h5" ]; then
    python3 "$SCRIPT_DIR/python/train_ae.py" --features "$f" --meta "$m" --output "$indiv" $EP \
      || { echo "[fail] $run 個別AE学習"; continue; }
  else
    echo "  [done] 個別AE既存 — 再利用"
  fi
  # 2) 共通 vs 個別 の PCA 比較図
  python3 "$SCRIPT_DIR/python/pca_compare.py" \
    --features "$f" --meta "$m" \
    --common-model "$COMMON" --indiv-model "$indiv" \
    --out "$OUT" --tag "$run" --targets "$TARGETS" "${PYX[@]}" \
    || echo "[fail] $run PCA比較"
  n=$((n+1))
done

echo
echo "完了。$n サンプル。図: $OUT/<run>.{common,indiv,compare}.png"
