#!/usr/bin/env bash
# run_analysis.sh — 保存済み設定で CIRCLE-seq 共通モデル解析を実行する。
#
#   初回は configure.sh が対話的に設定を作り、2回目以降はそれを読むだけで走る。
#   Linux / macOS ではネイティブ実行。Windows のみ WSL に委譲する。
#
#   bash run_analysis.sh                       # 全ステップ
#   bash run_analysis.sh --steps cluster,report
#   bash run_analysis.sh --no-control          # NTC を使わず局所背景で検定
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$HERE/../../../.." && pwd)"
CONF="${XDG_CONFIG_HOME:-$HOME/.config}/cleavage-autoencoder/config.env"

# ---- Windows のときだけ WSL に委譲(それ以外はネイティブ) ----
case "$(uname -s)" in
  MINGW*|MSYS*|CYGWIN*)
    if command -v wsl.exe >/dev/null 2>&1; then
      echo "[info] Windows のため WSL で実行します" >&2
      exec wsl.exe bash "$0" "$@"
    fi
    echo "[error] Windows では WSL2 が必要です。" >&2; exit 1 ;;
esac

# ---- 設定(無ければ対話的に作る) ----
[ -f "$CONF" ] || bash "$HERE/configure.sh"
[ -f "$CONF" ] || { echo "[error] 設定を作成できませんでした" >&2; exit 1; }
. "$CONF"

# ---- python 環境の健全性チェック ----
need="numpy pandas pysam scipy sklearn h5py torch matplotlib"
miss="$("$PYBIN" -c '
import sys, importlib.util
print(" ".join(m for m in sys.argv[1:] if importlib.util.find_spec(m) is None))
' $need 2>/dev/null)"
if [ -n "${miss// /}" ]; then
  echo "[info] 不足モジュールを導入します: $miss" >&2
  "$PYBIN" -m pip install --quiet $(echo "$miss" | sed 's/\bsklearn\b/scikit-learn/') \
    || { echo "[error] pip install に失敗しました" >&2; exit 1; }
fi

cd "$REPO"
export GENOME_DIR BLACKLIST_DIR REF_DIR
exec bash ./run_250917.sh \
  --bamsrc  "$BAM_DIR" \
  --outdir  "$OUT_DIR" \
  --threads "$THREADS" \
  --cluster-maxpts "$CLUSTER_MAXPTS" \
  -q "$QVALUE" \
  "$@"
