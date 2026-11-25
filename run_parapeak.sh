#!/usr/bin/env bash
#
# run_parapeak.sh
# cluster_ontarget が同定した「on-target クラスター」のリードだけを各サンプルの BAM から抽出し、
# parapeak で有意な濃縮(ピーク)を検出 → 統計情報付き BED(有意ゲノム位置) を出力する。
# control(parapeak background NULL) を指定すると treated vs control で有意性を評価する。
#
# 前提: run_all.sh --cluster(または run_cluster.sh) 実行済みで、
#   <outdir>/clusters/<model>/<run>.common.clusters.tsv と
#   <outdir>/alignments/<model>/<run>.sorted.bam が存在すること。
#   parapeak, samtools, pysam が利用可能なこと(pip install parapeak)。
#
# 使い方:
#   bash run_parapeak.sh --model-name binds122 --outdir out
#   bash run_parapeak.sh --model-name M --outdir out --control NTC_S5_L001 \
#        --blacklist /path/hg38.bl.bed.gz -q 0.05 --min-count 5 --min-fold 2
#   # Python3.8のサーバ: conda環境(3.11)の parapeak/python を指定して使う
#   bash run_parapeak.sh --model-name M --outdir out \
#        --parapeak-bin ~/miniconda3/envs/parapeak/bin/parapeak \
#        --python       ~/miniconda3/envs/parapeak/bin/python
#
# 出力:
#   <outdir>/parapeak/<model>/<run>/<run>_peaks.narrowPeak   (parapeak原出力)
#   <outdir>/parapeak/<model>/<run>/<run>.significant.bed    (統計付きBED, on/off-target注釈)
#
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYDIR="$SCRIPT_DIR/python"

MODELNAME=""; OUTDIR=""; TARGETS="data/targets.tsv"; CMODE="common"
BLACKLIST=""; CONTROL=""; CONTROL_BAM=""; EXCLUDE="Undetermined_S0_L001"; WINDOW=1000; KEEP_BAM=0; USE_FULL=0; CWIN=1000
PARAPEAK_BIN="${PARAPEAK_BIN:-parapeak}"; PP_PY="${PARAPEAK_PY:-python3}"
PP=()   # parapeak 透過オプション
while [ $# -gt 0 ]; do case "$1" in
  --model-name|--model) MODELNAME="$2"; shift ;;
  --outdir)             OUTDIR="$2"; shift ;;
  --targets)            TARGETS="$2"; shift ;;
  --cluster-mode)       CMODE="$2"; shift ;;      # common(既定) / perexp
  --blacklist)          BLACKLIST="$2"; shift ;;
  --control)            CONTROL="$2"; shift ;;     # control の run_accession(カンマ区切り)
  --control-bam)        CONTROL_BAM="$2"; shift ;; # 明示 control BAM(カンマ区切り)
  --exclude)            EXCLUDE="$2"; shift ;;      # 処理しない run(カンマ区切り; 既定 Undetermined)
  --keep-bam)           KEEP_BAM=1 ;;               # 抽出BAMを残す(件数確認用)
  --use-full-bam)       USE_FULL=1 ;;               # full BAMでparapeak→クラスター座標に重なる有意ピークのみ採る
  --cluster-window)     CWIN="$2"; shift ;;         # クラスター座標との許容窓(bp, 既定1000)
  --window)             WINDOW="$2"; shift ;;      # on-target注釈の許容窓
  --parapeak-bin)       PARAPEAK_BIN="$2"; shift ;; # 例: ~/miniconda3/envs/parapeak/bin/parapeak
  --python)             PP_PY="$2"; shift ;;        # 例: ~/miniconda3/envs/parapeak/bin/python (pysam入り)
  # parapeak 透過
  -q|--qvalue)          PP+=(-q "$2"); shift ;;
  --min-count)          PP+=(--min-count "$2"); shift ;;
  --min-fold)           PP+=(--min-fold "$2"); shift ;;
  --local-window)       PP+=(--local-window "$2"); shift ;;
  --min-length)         PP+=(--min-length "$2"); shift ;;
  --max-gap)            PP+=(--max-gap "$2"); shift ;;
  --fragment-size)      PP+=(--fragment-size "$2"); shift ;;
  --bin-size)           PP+=(--bin-size "$2"); shift ;;
  --threads|-p)         PP+=(-p "$2"); shift ;;
  --signal-value)       PP+=(--signal-value "$2"); shift ;;
  -h|--help) grep '^#' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
  *) echo "不明引数 $1" >&2; exit 2 ;;
esac; shift; done

command -v "$PARAPEAK_BIN" >/dev/null 2>&1 || { echo "parapeak がありません: $PARAPEAK_BIN (conda環境を --parapeak-bin で指定)" >&2; exit 1; }
[ -n "$MODELNAME" ] || { echo "--model-name が必要" >&2; exit 2; }
if [ -n "$OUTDIR" ]; then ALN="$OUTDIR/alignments/$MODELNAME"; CLU="$OUTDIR/clusters/$MODELNAME"; OUT="$OUTDIR/parapeak/$MODELNAME";
else ALN="results/alignments/$MODELNAME"; CLU="results/clusters/$MODELNAME"; OUT="results/parapeak/$MODELNAME"; fi
[ -d "$CLU" ] || { echo "クラスタ結果がありません: $CLU (先に run_cluster)" >&2; exit 1; }
mkdir -p "$OUT"

# control を除外集合に
is_control(){ case ",$CONTROL," in *",$1,"*) return 0;; *) return 1;; esac; }
is_excluded(){ case ",$EXCLUDE," in *",$1,"*) return 0;; *) return 1;; esac; }

# control BAM 群(-c) を構築
ctrl_args=()
IFS=',' read -r -a _cruns <<< "$CONTROL"
for cr in "${_cruns[@]}"; do [ -n "$cr" ] && [ -s "$ALN/$cr.sorted.bam" ] && ctrl_args+=(-c "$ALN/$cr.sorted.bam"); done
IFS=',' read -r -a _cbams <<< "$CONTROL_BAM"
for cb in "${_cbams[@]}"; do [ -n "$cb" ] && [ -s "$cb" ] && ctrl_args+=(-c "$cb"); done
[ "${#ctrl_args[@]}" -gt 0 ] && echo "control(background): ${ctrl_args[*]}" || echo "control 未指定 → treated のみ(局所背景)"

# targets.tsv から run の on_target 領域
on_target_of(){ awk -F'\t' -v r="$1" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{gsub(/\r/,"")} $1==r{ if("on_target" in h) print $(h["on_target"]); exit }' "$TARGETS" 2>/dev/null; }

bl_arg=(); [ -n "$BLACKLIST" ] && bl_arg=(--blacklist "$BLACKLIST")

# クラスタ入力の決定:
#   SERIES(共通モデル・全サンプル)のクラスタがあれば、その run 列で各サンプルに分割して使う。
#   無ければ従来どおり per-run の <run>.CMODE.clusters.tsv を使う。
SERIES_CL="$CLU/SERIES.$CMODE.clusters.tsv"
use_series=0; [ -s "$SERIES_CL" ] && use_series=1
[ "$use_series" -eq 1 ] && echo "クラスタ入力: SERIES(共通モデル)を run 列で分割 → $SERIES_CL"                         || echo "クラスタ入力: per-run の *.$CMODE.clusters.tsv"

# 処理対象 run 一覧(アライメントBAMから; controlは除外)
runs_list=""
for b in "$ALN"/*.sorted.bam; do [ -e "$b" ] && runs_list="$runs_list $(basename "$b" .sorted.bam)"; done

n=0
for run in $runs_list; do
  if is_control "$run"; then echo "[skip] $run : control"; continue; fi
  if is_excluded "$run"; then echo "[skip] $run : 除外指定(--exclude)"; continue; fi
  bam="$ALN/$run.sorted.bam"
  [ -s "$bam" ] || { echo "[skip] $run : BAM無 $bam"; continue; }
  if [ "$use_series" -eq 1 ]; then
    cl="$SERIES_CL"; f2=(--filter2-col run --filter2-val "$run")
  else
    cl="$CLU/$run.$CMODE.clusters.tsv"; f2=()
    [ -s "$cl" ] || { echo "[skip] $run : クラスタTSV無 $cl"; continue; }
  fi
  echo "==== $run ===="
  rdir="$OUT/$run"; mkdir -p "$rdir"
  reg="$(on_target_of "$run")"
  otarg=(); [ -n "$reg" ] && otarg=(--on-target "$reg" --window "$WINDOW")

  if [ "$USE_FULL" -eq 1 ]; then
    # full BAM で parapeak。on-target クラスターの切断座標(このサンプル分)を points に。
    cpts="$rdir/$run.cluster_points.txt"
    awk -F'\t' -v r="$run" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{gsub(/\r/,"")}
      $(h["is_ontarget_cluster"])==1 && (!("run" in h) || $(h["run"])==r){print $(h["chrom"])"\t"$(h["midpoint"])}' \
      "$cl" > "$cpts"
    npts=$(wc -l < "$cpts" 2>/dev/null || echo 0)
    echo "  on-targetクラスター座標: ${npts} 点 → full BAM で parapeak"
    if ! "$PARAPEAK_BIN" -t "$bam" "${ctrl_args[@]}" "${bl_arg[@]}" --bigwig-bin 0 \
          -o "$rdir" -n "$run" "${PP[@]}"; then
      echo "[fail] $run : parapeak"; continue
    fi
    "$PP_PY" "$PYDIR/parapeak_to_bed.py" --peaks-tsv "$rdir/${run}_peaks.tsv" \
      --out "$rdir/$run.significant.bed" "${otarg[@]}" \
      --cluster-points "$cpts" --cluster-window "$CWIN" --require-cluster \
      || echo "[warn] $run BED整形失敗"
  else
    # on-target クラスターのリードだけ抽出 → parapeak (リードが十分ある場合)
    otbam="$rdir/$run.ontarget.bam"
    if ! "$PP_PY" "$PYDIR/filter_bam_by_ids.py" -i "$bam" -o "$otbam" \
          --ids "$cl" --id-col read_id --filter-col is_ontarget_cluster --filter-val 1 "${f2[@]}"; then
      echo "[skip] $run : on-target クラスターのリード抽出に失敗/0件"; continue
    fi
    if ! "$PARAPEAK_BIN" -t "$otbam" "${ctrl_args[@]}" "${bl_arg[@]}" --bigwig-bin 0 \
          -o "$rdir" -n "$run" "${PP[@]}"; then
      echo "[fail] $run : parapeak"; continue
    fi
    "$PP_PY" "$PYDIR/parapeak_to_bed.py" --peaks-tsv "$rdir/${run}_peaks.tsv" \
      --out "$rdir/$run.significant.bed" "${otarg[@]}" || echo "[warn] $run BED整形失敗"
    [ "$KEEP_BAM" -eq 0 ] && rm -f "$otbam" || echo "  抽出BAM保持: $otbam"
  fi
  n=$((n+1))
done

echo
echo "完了。$n サンプル。有意ゲノム位置(統計付き): $OUT/<run>/<run>.significant.bed"
