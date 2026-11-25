#!/usr/bin/env bash
# batch_latent_cpu.sh
# CPUのみのリモートサーバ向け batch_latent.sh ラッパー。
# - --device cpu を強制(後ろで --device を再指定すれば上書き可)
# - スレッド数を抑制(オーバーサブスクライブ防止; --threads で変更)
# - 画面表示なし(ヘッドレス前提)。軽めの既定(max-points/epochs)。
#
# 例:
#   bash batch_latent_cpu.sh --grna hRHO.txt
#   bash batch_latent_cpu.sh --grna hRHO.txt --threads 8 --max-points 60000 --epochs 60
#   bash batch_latent_cpu.sh --grna hRHO.txt --work out/work/binds122 --outdir out/latent_cpu
set -u
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

THREADS=""
PASS=()
while [ $# -gt 0 ]; do
  case "$1" in
    --threads) THREADS="$2"; shift 2;;
    -h|--help) grep '^#' "$0" | sed 's/^# \{0,1\}//'; echo; echo "----- batch_latent.sh のオプション -----";
               bash "$SCRIPT_DIR/batch_latent.sh" --help; exit 0;;
    *) PASS+=("$1"); shift;;
  esac
done

# スレッド数: 未指定なら nproc の半分(最低1, 最大8)を既定に
if [ -z "$THREADS" ]; then
  NC="$( (nproc 2>/dev/null || getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4) )"
  THREADS=$(( NC/2 )); [ "$THREADS" -lt 1 ] && THREADS=1; [ "$THREADS" -gt 8 ] && THREADS=8
fi
export OMP_NUM_THREADS="$THREADS"
export OPENBLAS_NUM_THREADS="$THREADS"
export MKL_NUM_THREADS="$THREADS"
export NUMEXPR_NUM_THREADS="$THREADS"
export VECLIB_MAXIMUM_THREADS="$THREADS"
export MPLBACKEND="Agg"      # 画面なしでPNG保存
export PYTORCH_ENABLE_MPS_FALLBACK="1"
echo "[cpu] threads=$THREADS  device=cpu  backend=Agg"

# CPU向けの軽め既定(先頭に置くので、後続の PASS で上書き可能)
exec bash "$SCRIPT_DIR/batch_latent.sh" \
  --device cpu --max-points 50000 --epochs 40 "${PASS[@]}"
