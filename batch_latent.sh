#!/usr/bin/env bash
# batch_latent.sh
# 共通モデル(combined基底)と個別モデル(自前基底)で各サンプルの潜在空間PCAを描画。
# 5サンプル x {common, indiv} = 10図 + TSV を出力。MPS既定。
#
# 例:
#   bash batch_latent.sh --grna hRHO.txt
#   bash batch_latent.sh --work out/work/binds122 --common-model out/models/binds122 \
#        --outdir out/latent --grna hRHO.txt --device mps --max-points 100000
set -u
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PY="python3"

WORK="out/work/binds122"
COMMON="out/models/binds122"
OUTDIR="out/latent"
GRNA=""
TARGETS=""
OT_SOURCE="mm"
MM_THR="1"
WINDOW="1000"
MAXPTS="100000"
DEVICE="mps"
BATCH="65536"
EPOCHS="60"              # 個別AEをその場学習する際のepoch
EXCLUDE="Undetermined"   # 除外する run 名(部分一致, カンマ区切り)
COLOR_BY="run"           # 散布図の色分け(run/cluster/on_target)
NO_CLUSTER="1"           # 1=クラスタリング省略(高速)
REVERSE="0"              # 1=計算順を逆(5→1)にする
SKIP_EXISTING="0"        # 1=既にPNGがある図はスキップ

while [ $# -gt 0 ]; do
  case "$1" in
    --work) WORK="$2"; shift 2;;
    --common-model) COMMON="$2"; shift 2;;
    --outdir) OUTDIR="$2"; shift 2;;
    --grna) GRNA="$2"; shift 2;;
    --targets) TARGETS="$2"; shift 2;;
    --ot-source) OT_SOURCE="$2"; shift 2;;
    --mm-threshold) MM_THR="$2"; shift 2;;
    --window) WINDOW="$2"; shift 2;;
    --max-points) MAXPTS="$2"; shift 2;;
    --device) DEVICE="$2"; shift 2;;
    --batch) BATCH="$2"; shift 2;;
    --epochs) EPOCHS="$2"; shift 2;;
    --exclude) EXCLUDE="$2"; shift 2;;
    --color-by) COLOR_BY="$2"; shift 2;;
    --cluster) NO_CLUSTER="0"; shift;;
    --reverse) REVERSE="1"; shift;;
    --skip-existing) SKIP_EXISTING="1"; shift;;
    -h|--help) grep '^#' "$0" | sed 's/^# \{0,1\}//'; exit 0;;
    *) echo "不明なオプション: $1" >&2; exit 2;;
  esac
done

SL="$SCRIPT_DIR/python/show_latent.py"
REF_FEAT="$WORK/combined_features.npy"
REF_META="$WORK/combined_meta.tsv"
INDIV_DIR="$OUTDIR/indiv_models"
mkdir -p "$OUTDIR" "$INDIV_DIR"

[ -f "$SL" ] || { echo "show_latent.py が無い: $SL" >&2; exit 1; }
[ -d "$COMMON" ] || { echo "共通モデルが無い: $COMMON" >&2; exit 1; }
[ -f "$REF_FEAT" ] || { echo "参照(combined_features.npy)が無い: $REF_FEAT" >&2; exit 1; }

is_excluded(){ local r="$1"; IFS=','; for e in $EXCLUDE; do [ -n "$e" ] && case "$r" in *"$e"*) return 0;; esac; done; return 1; }

# gRNA/targets 引数(共通)
COMMON_ARGS=(--ot-source "$OT_SOURCE" --mm-threshold "$MM_THR" --window "$WINDOW"
             --max-points "$MAXPTS" --device "$DEVICE" --batch "$BATCH"
             --color-by "$COLOR_BY")
[ -n "$GRNA" ]    && COMMON_ARGS+=(--grna "$GRNA")
[ -n "$TARGETS" ] && COMMON_ARGS+=(--targets "$TARGETS")
[ "$NO_CLUSTER" = "1" ] && COMMON_ARGS+=(--no-cluster)

# 対象featuresを収集(combined除外)。--reverse で逆順(5→1)。
FILES=()
for F in "$WORK"/*_features.npy; do
  [ "$(basename "$F" _features.npy)" = "combined" ] && continue
  FILES+=("$F")
done
if [ "$REVERSE" = "1" ]; then
  RF=(); for ((i=${#FILES[@]}-1; i>=0; i--)); do RF+=("${FILES[$i]}"); done
  FILES=("${RF[@]}")
  echo "[order] 逆順(5→1)で実行"
else
  echo "[order] 正順(1→5)で実行"
fi

made=0; failed=0; skipped=0
for F in "${FILES[@]}"; do
  base="$(basename "$F" _features.npy)"
  if is_excluded "$base"; then echo "[skip] $base (除外)"; continue; fi
  META="$WORK/${base}_meta.tsv"
  [ -f "$META" ] || { echo "[skip] $base: meta無し"; continue; }

  echo "==== $base : common ===="
  if [ "$SKIP_EXISTING" = "1" ] && [ -f "$OUTDIR/latent_${base}_common.png" ]; then
    echo "[skip] $base common (既にあり)"; skipped=$((skipped+1));
  elif $PY "$SL" --model "$COMMON" --features "$F" --meta "$META" \
       --pca-ref "$REF_FEAT" --pca-ref-meta "$REF_META" \
       --out-prefix "$OUTDIR/latent_${base}_common" "${COMMON_ARGS[@]}"; then
    made=$((made+1))
  else echo "[FAIL] $base common" >&2; failed=$((failed+1)); fi

  echo "==== $base : indiv ===="
  IM="$INDIV_DIR/$base"
  if [ "$SKIP_EXISTING" = "1" ] && [ -f "$OUTDIR/latent_${base}_indiv.png" ]; then
    echo "[skip] $base indiv (既にあり)"; skipped=$((skipped+1)); continue
  fi
  TRAIN=()
  [ -f "$IM/model.h5" ] || TRAIN=(--train-if-missing --epochs "$EPOCHS")
  # 個別モデルは自前基底 → --pca-ref は付けない
  if $PY "$SL" --model "$IM" --features "$F" --meta "$META" \
       "${TRAIN[@]}" \
       --out-prefix "$OUTDIR/latent_${base}_indiv" "${COMMON_ARGS[@]}"; then
    made=$((made+1))
  else echo "[FAIL] $base indiv" >&2; failed=$((failed+1)); fi
done

echo "---- 完了: 生成=$made スキップ=$skipped 失敗=$failed  出力=$OUTDIR ----"
ls -1 "$OUTDIR"/latent_*_common.png "$OUTDIR"/latent_*_indiv.png 2>/dev/null
