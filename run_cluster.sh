#!/usr/bin/env bash
#
# run_cluster.sh
# シリーズ共通モデルを使い、(1) シリーズ全体(共通データ) と (2) 各実験 について
# 潜在空間クラスタリングで on-target クラスターを同定する。
# common(共通AE埋め込み) と perexp(実験単体PCA) の両方を出し、安定性を比較する。
#
# 前提: train_models.sh 実行後。work/<model>/{combined,<run>}_{features.npy,meta.tsv} が存在。
#
# 使い方:
#   bash run_cluster.sh                                   # 既定 CIRCLEseq_SpCas9_hg38
#   bash run_cluster.sh --model-name GUIDEseq_SpCas9_hg38
#   bash run_cluster.sh --no-stability --window 500 --min-cluster-size 30
#
set -uo pipefail
# cd しない: ユーザ指定の相対パス(work/out/targets/models)を呼び出し時のCWD基準で解決
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

MODELNAME="CIRCLEseq_SpCas9_hg38"
WORK="work"; OUTROOT="results/clusters"; TARGETS="data/targets.tsv"
STAB="--stability"; EXTRA=(); MODELS_DIR="models"
while [ $# -gt 0 ]; do case "$1" in
  --model-name) MODELNAME="$2"; shift ;;
  --out)        OUTROOT="$2"; shift ;;
  --work)       WORK="$2"; shift ;;
  --models-dir) MODELS_DIR="$2"; shift ;;
  --targets)    TARGETS="$2"; shift ;;
  --no-stability) STAB="" ;;
  --min-cluster-size) EXTRA+=(--min-cluster-size "$2"); shift ;;
  --min-samples)      EXTRA+=(--min-samples "$2"); shift ;;
  --window)           EXTRA+=(--window "$2"); shift ;;
  --mm-threshold)     EXTRA+=(--mm-threshold "$2"); shift ;;
  --ot-source)        EXTRA+=(--ot-source "$2"); shift ;;
  --eps)              EXTRA+=(--eps "$2"); shift ;;
  --max-cluster-points) EXTRA+=(--max-cluster-points "$2"); shift ;;
  -h|--help) grep '^#' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
  *) echo "不明引数 $1" >&2; exit 2 ;;
esac; shift; done

MODEL_DIR="${MODELS_DIR:-models}/${MODELNAME}"
mwork="${WORK}/${MODELNAME}"
OUT="${OUTROOT}/${MODELNAME}"
[ -f "${MODEL_DIR}/model.h5" ] || { echo "モデルがありません: ${MODEL_DIR}/model.h5 (train_models を先に)"; exit 1; }
[ -f "${mwork}/combined_features.npy" ] || { echo "combined 特徴量がありません: ${mwork}/combined_features.npy"; exit 1; }
mkdir -p "$OUT"

echo "################ 1) シリーズ全体(共通データ)で on-target クラスター ################"
python3 "$SCRIPT_DIR/python/cluster_ontarget.py" \
  --features "${mwork}/combined_features.npy" --meta "${mwork}/combined_meta.tsv" \
  --model "$MODEL_DIR" --out "$OUT" --tag SERIES --targets "$TARGETS" --mode both $STAB "${EXTRA[@]}"

echo "################ 2) 各実験ごとに on-target クラスター ################"
for f in "$mwork"/*_features.npy; do
  bn=$(basename "$f")
  [ "$bn" = "combined_features.npy" ] && continue
  run="${bn%_features.npy}"
  m="${mwork}/${run}_meta.tsv"
  [ -f "$m" ] || { echo "[skip] $run : meta なし"; continue; }
  echo "---- $run ----"
  python3 "$SCRIPT_DIR/python/cluster_ontarget.py" \
    --features "$f" --meta "$m" --model "$MODEL_DIR" --out "$OUT" \
    --tag "$run" --targets "$TARGETS" --mode both $STAB "${EXTRA[@]}" \
    || echo "[warn] $run 失敗"
done

echo "################ 3) 比較表(common vs perexp) ################"
python3 "$SCRIPT_DIR/python/summarize_clusters.py" "$OUT" | tee "${OUT}/COMPARISON.tsv"
echo
echo "出力先: $OUT/"
echo "  SERIES.* = シリーズ全体 / <run>.* = 各実験"
echo "  *.common.* = 共通AE埋め込み / *.perexp.* = 実験単体PCA"
echo "  COMPARISON.tsv = 一覧(低リード試料での安定性比較)"
