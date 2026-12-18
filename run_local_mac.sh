#!/usr/bin/env bash
# run_local_mac.sh - 250917_CIRCLE-Seq 共通モデル解析を Mac ネイティブで通しで実行する。
#   既にある python / conda 環境 / samtools を探して使う。足りない分だけ追加する。
#
#   bash run_local_mac.sh                   # 全部
#   bash run_local_mac.sh --probe-only      # 環境を調べて表示するだけ
#   PYBIN=/path/to/python3 bash run_local_mac.sh    # 使う python を明示指定
set -uo pipefail
cd "$(dirname "$0")"
MODS="numpy pandas pysam scipy sklearn h5py torch"
PROBE_ONLY=0; [ "${1:-}" = "--probe-only" ] && { PROBE_ONLY=1; shift; }

probe(){  # $1=python -> "MAJOR.MINOR|欠けているモジュール..."   失敗時は空
  "$1" -c '
import sys, importlib.util
mods = "numpy pandas pysam scipy sklearn h5py torch matplotlib".split()
miss = [m for m in mods if importlib.util.find_spec(m) is None]
print("%d.%d|%s" % (sys.version_info[0], sys.version_info[1], " ".join(miss)))
' 2>/dev/null
}

# ---- 候補を集める ----
CANDS=()
[ -n "${PYBIN:-}" ] && CANDS+=("$PYBIN")
[ -n "${CONDA_PREFIX:-}" ] && CANDS+=("$CONDA_PREFIX/bin/python3")
for base in "$HOME/miniconda3" "$HOME/miniconda" "$HOME/anaconda3" "$HOME/.conda"; do
  for d in "$base/envs"/*; do [ -x "$d/bin/python3" ] && CANDS+=("$d/bin/python3"); done
  [ -x "$base/bin/python3" ] && CANDS+=("$base/bin/python3")
done
for d in "$HOME/venvs"/* "$HOME/py311" "$HOME/.venv"; do [ -x "$d/bin/python3" ] && CANDS+=("$d/bin/python3"); done
CANDS+=("$(command -v python3 2>/dev/null)")

echo "=== 環境の調査 ==="
BEST=""; BEST_MISS=""; BEST_SCORE=-1
SEEN=" "
for c in "${CANDS[@]}"; do
  [ -n "$c" ] && [ -x "$c" ] || continue
  r="$(readlink -f "$c" 2>/dev/null || echo "$c")"
  case "$SEEN" in *" $r "*) continue;; esac
  SEEN="$SEEN$r "
  out="$(probe "$c")"
  [ -n "$out" ] || { printf "  %-52s (起動不可)\n" "$c"; continue; }
  ver="${out%%|*}"; miss="${out#*|}"
  nmiss=$(echo $miss | wc -w | tr -d ' ')
  printf "  %-52s py%-5s %s\n" "$c" "$ver" "$([ "$nmiss" -eq 0 ] && echo '全て揃っています' || echo "不足($nmiss): $miss")"
  # torch が入る見込みのあるバージョンを優遇 (3.9-3.13)
  mm="${ver#*.}"; ok=0
  case "$ver" in 3.9|3.10|3.11|3.12|3.13) ok=1;; esac
  score=$(( (nmiss==0 ? 1000 : 0) + ok*100 - nmiss ))
  if [ "$score" -gt "$BEST_SCORE" ]; then BEST="$c"; BEST_MISS="$miss"; BEST_SCORE="$score"; BEST_VER="$ver"; fi
done
[ -n "$BEST" ] || { echo "使える python3 が見つかりません" >&2; exit 1; }
echo "=== 採用: $BEST (py$BEST_VER) ==="
[ "$PROBE_ONLY" -eq 1 ] && exit 0

# ---- 足りないものだけ追加 ----
if [ -n "${BEST_MISS// /}" ]; then
  echo "[setup] 不足分を追加: $BEST_MISS"
  pipmods="$(echo "$BEST_MISS" | sed 's/\bsklearn\b/scikit-learn/')"
  "$BEST" -m pip install -q $pipmods || {
    echo "[setup] 失敗。torch が py$BEST_VER 非対応の可能性があります。" >&2
    echo "        別環境を使う場合: PYBIN=/path/to/python3 bash run_local_mac.sh" >&2; exit 1; }
  left="$(probe "$BEST")"; left="${left#*|}"
  [ -z "${left// /}" ] || { echo "まだ不足: $left" >&2; exit 1; }
fi

export PATH="$(dirname "$BEST"):$PATH"
command -v samtools >/dev/null 2>&1 || export PATH="$PWD/bin:$PATH"
unset PYTHONPATH
echo "[env] python3=$(command -v python3)  samtools=$(command -v samtools)"
"$BEST" -c 'import torch,numpy,pysam;print(f"[env] torch {torch.__version__} mps={torch.backends.mps.is_available()} numpy {numpy.__version__} pysam {pysam.__version__}")'
THREADS="${THREADS:-$(sysctl -n hw.ncpu 2>/dev/null || nproc)}"
echo "[env] threads=$THREADS"
exec bash ./run_250917.sh --threads "$THREADS" "$@"
