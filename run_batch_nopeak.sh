#!/usr/bin/env bash
#
# run_batch_nopeak.sh
# parapeak を Mac 側で実行する前提で、サーバ側の「parapeak 抜きバッチ」を一括実行し、
# 結果を zip アーカイブにまとめる。
#   1) クラスタリング(run_cluster.sh) … 未実施なら実行(common/perexp, COMPARISON.tsv)
#   2) PCA 比較(batch_pca_compare.sh) … 共通モデル vs 個別サンプルAE(各runで共通/個別/比較の3図)
#   3) on-target クラスターのリードだけ抽出した BAM を作成(Mac で parapeak にかける入力)
#   4) 上記成果物 + 入力BAM + targets を 1 つの zip に圧縮
#
# parapeak 自体はここでは実行しない(Mac 側で後述コマンドにより実行)。
# 抽出は pysam のみ使用するため既存(3.8)環境で動作する。
#
# 使い方:
#   bash run_batch_nopeak.sh --model-name binds122 --outdir out
#   bash run_batch_nopeak.sh --model-name M --outdir out --control NTC_S5_L001 --archive M_results.zip
#
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYDIR="$SCRIPT_DIR/python"

MODELNAME=""; OUTDIR=""; TARGETS="data/targets.tsv"; CONTROL=""; ARCHIVE=""
CMODE="common"; EPOCHS=""; THREADS=8; PYX=()
while [ $# -gt 0 ]; do case "$1" in
  --model-name|--model) MODELNAME="$2"; shift ;;
  --outdir)             OUTDIR="$2"; shift ;;
  --targets)            TARGETS="$2"; shift ;;
  --control)            CONTROL="$2"; shift ;;
  --archive)            ARCHIVE="$2"; shift ;;
  --cluster-mode)       CMODE="$2"; shift ;;
  --epochs)             EPOCHS="$2"; shift ;;
  --threads)            THREADS="$2"; shift ;;
  --window)             PYX+=(--window "$2"); shift ;;
  --mm-threshold)       PYX+=(--mm-threshold "$2"); shift ;;
  --ot-source)          PYX+=(--ot-source "$2"); shift ;;
  --min-cluster-size)   PYX+=(--min-cluster-size "$2"); shift ;;
  -h|--help) grep '^#' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
  *) echo "不明引数 $1" >&2; exit 2 ;;
esac; shift; done

[ -n "$MODELNAME" ] || { echo "--model-name が必要" >&2; exit 2; }
if [ -n "$OUTDIR" ]; then OUT="$OUTDIR"; else OUT="results"; fi
ALN="$OUT/alignments/$MODELNAME"; CLU="$OUT/clusters/$MODELNAME"; PCA="$OUT/pca_compare/$MODELNAME"
PKIN="$OUT/parapeak_inputs/$MODELNAME"
[ -f "$OUT/models/$MODELNAME/model.h5" ] || { echo "共通モデルがありません: $OUT/models/$MODELNAME/model.h5 (先に run_all)" >&2; exit 1; }

out_opt=(); [ -n "$OUTDIR" ] && out_opt=(--out "$OUT/clusters" --work "$OUT/work" --models-dir "$OUT/models")

echo "################ 1) クラスタリング ################"
if ls "$CLU"/*."$CMODE".clusters.tsv >/dev/null 2>&1; then
  echo "クラスタ結果あり — スキップ ($CLU)"
else
  bash "$SCRIPT_DIR/run_cluster.sh" --model-name "$MODELNAME" --targets "$TARGETS" "${out_opt[@]}" "${PYX[@]}" \
    || { echo "run_cluster 失敗"; exit 1; }
fi

echo "################ 2) PCA 比較(共通モデル vs 個別AE) ################"
pca_opt=(--model-name "$MODELNAME" --targets "$TARGETS" --threads "$THREADS")
[ -n "$OUTDIR" ] && pca_opt+=(--outdir "$OUT")
[ -n "$EPOCHS" ] && pca_opt+=(--epochs "$EPOCHS")
bash "$SCRIPT_DIR/batch_pca_compare.sh" "${pca_opt[@]}" "${PYX[@]}" || echo "[warn] PCA比較で一部失敗"

echo "################ 3) on-target クラスターBAM抽出(Mac parapeak 用入力) ################"
mkdir -p "$PKIN"
is_control(){ case ",$CONTROL," in *",$1,"*) return 0;; *) return 1;; esac; }
ncount=0
for cl in "$CLU"/*."$CMODE".clusters.tsv; do
  [ -e "$cl" ] || break
  run=$(basename "$cl" ".$CMODE.clusters.tsv")
  bam="$ALN/$run.sorted.bam"; [ -s "$bam" ] || { echo "[skip] $run BAM無"; continue; }
  if is_control "$run"; then
    cp -f "$bam" "$PKIN/$run.control.sorted.bam"; echo "[control] $run → control BAM として同梱"
    continue
  fi
  if python3 "$PYDIR/filter_bam_by_ids.py" -i "$bam" -o "$PKIN/$run.ontarget.bam" \
       --ids "$cl" --id-col read_id --filter-col is_ontarget_cluster --filter-val 1; then
    ncount=$((ncount+1))
  else
    echo "[skip] $run on-target抽出失敗/0件"
  fi
done
cp -f "$TARGETS" "$PKIN/targets.tsv" 2>/dev/null || true

# Mac 側 parapeak 手順の README を同梱
cat > "$PKIN/README_parapeak.txt" <<RD
Mac 側で parapeak を実行する手順
================================
treated = *.ontarget.bam (on-target クラスターのリードのみ)
control = *.control.sorted.bam (指定時のみ)

例(1サンプル):
  parapeak -t <run>.ontarget.bam [-c <ctrl>.control.sorted.bam] \\
     --blacklist /path/hg38-blacklist.v2.bed.gz --bigwig-bin 0 \\
     -o out_<run> -n <run> -q 0.05 --min-count 5 --min-fold 2
  python3 parapeak_to_bed.py --peaks-tsv out_<run>/<run>_peaks.tsv \\
     --out <run>.significant.bed [--on-target chrX:start-end]

run_parapeak.sh を使う場合は alignments/clusters 構成が要るため、
単体実行なら上記のように ontarget.bam を直接 parapeak に渡すのが簡単です。
RD

echo "################ 4) zip アーカイブ作成 ################"
[ -z "$ARCHIVE" ] && ARCHIVE="$OUT/${MODELNAME}_results.zip"
python3 - "$ARCHIVE" "$OUT" "clusters/$MODELNAME" "pca_compare/$MODELNAME" "parapeak_inputs/$MODELNAME" <<'PY'
import sys, os, zipfile
arc, base = sys.argv[1], sys.argv[2]
items = sys.argv[3:]
os.makedirs(os.path.dirname(os.path.abspath(arc)), exist_ok=True)
n = 0
with zipfile.ZipFile(arc, "w", zipfile.ZIP_DEFLATED) as z:
    for it in items:
        full = os.path.join(base, it)
        if os.path.isfile(full):
            z.write(full, it); n += 1
        elif os.path.isdir(full):
            for root, _, files in os.walk(full):
                for f in files:
                    fp = os.path.join(root, f)
                    z.write(fp, os.path.relpath(fp, base)); n += 1
print(f"  {n} files -> {arc}")
PY

echo
echo "完了。on-target BAM 抽出 $ncount 件。"
echo "アーカイブ: $ARCHIVE"
echo "  内容: clusters/(クラスタTSV・PCA図・COMPARISON) + pca_compare/(共通vs個別AE図) + parapeak_inputs/(ontarget.bam ほか)"
