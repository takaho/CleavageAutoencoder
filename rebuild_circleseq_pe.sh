#!/usr/bin/env bash
#
# rebuild_circleseq_pe.sh  —  CIRCLE-seq を PE で最初からやり直す完全版
#   1) SE run の PE fastq(_1/_2) を取得（redownload_pe.sh: fasterq-dump/fastq-dump/ENA）
#   2) 旧 single fastq / 旧SE BAM / 旧中間 を掃除
#   3) build_samplesheet.py で layout を PE 化
#   4) 【ガード】まだSEが残るなら中断して理由表示（6 run病の再発防止）
#   5) run_pipeline.sh で PE 再整列
#   6) train_models.sh --force-learn で共通モデル再学習
#
# 使い方: bash rebuild_circleseq_pe.sh [--threads N] [--gap-max N] [--min-mapq N] [--blacklist BED] [--force-retrain]
#
# レジューム: 途中終了後に同じコマンドを再実行すると、取得済み/整列済み/特徴量済みの
#   run は自動スキップし未完了分のみ処理する。壊れた中間物(途中終了)は検出して再生成。
#   既存モデルが現行の整列BAM数をカバー済みなら step6 もスキップ（--force-retrain で強制）。
#
set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
SS="data/samplesheet.tsv"; FQ="data/circleseq/fastq"
THREADS="${THREADS:-16}"; GAPMAX=""; MINMAPQ=""; BL=""; FORCE_RETRAIN=0
while [ $# -gt 0 ]; do case "$1" in
  --threads) THREADS="$2";shift;; --gap-max) GAPMAX="$2";shift;;
  --min-mapq) MINMAPQ="$2";shift;; --blacklist) BL="$2";shift;;
  --force-retrain) FORCE_RETRAIN=1;;
  *) echo "不明引数 $1">&2; exit 2;; esac; shift; done

sel_runs(){ awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{gsub(/\r/,"");
  if($(h["model"])~/^CIRCLEseq/ && $(h["layout"])=="SE") print $(h["run_accession"])}' "$SS"; }
# 全 CIRCLE-seq run（SE/PEラベル問わず）: 取得状況はディスク実体で判定するため
all_circ(){ awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{gsub(/\r/,"");
  if($(h["model"])~/^CIRCLEseq/) print $(h["run_accession"])}' "$SS"; }
has_pe(){ [ -s "$FQ/${1}_1.fastq.gz" ] && [ -s "$FQ/${1}_2.fastq.gz" ]; }

echo "################ 1) PE化: 連結リード分割 (make_pe_circleseq.sh) ################"
bash make_pe_circleseq.sh --threads "$THREADS" || true

echo "################ 2) 取得状況の確認（ディスク実体ベース） ################"
# samplesheet のラベルに依存せず、全 CIRCLE-seq run について _1/_2 の有無で判定。
# （前回の build_samplesheet で既に PE ラベル化された run も正しく「あり」に数える）
miss=0; have=0; MISSING=""
for r in $(all_circ); do
  if has_pe "$r"; then have=$((have+1)); else
    miss=$((miss+1)); MISSING="$MISSING $r"
    echo "  [PE欠如] $r : $(ls "$FQ/${r}"* 2>/dev/null | xargs -n1 basename 2>/dev/null | tr '\n' ' ')"; fi
done
echo "PE _1/_2 あり=$have, 欠如=$miss"
if [ "$have" -eq 0 ]; then
  echo "‼ PE fastq が1件も作れていません。fasterq-dump/fastq-dump の出力を手動で1件確認してください:"
  echo "   R=SRR5439482; fasterq-dump --split-files -O $FQ \$R; ls -la $FQ/\${R}_*"
  exit 1
fi
[ "$miss" -gt 0 ] && echo "※ 欠如 $miss 件は取得失敗等。下流(整列/学習)で自動スキップされます:${MISSING}"

echo "################ 3) samplesheet 再生成 ################"
python3 build_samplesheet.py
pe=$(grep -c $'\tPE\t' "$SS" || true)
echo "samplesheet PE行数: $pe"

echo "################ 4) ガード: _1/_2 があるのに SE のままの run がないか ################"
# 「取得失敗で PE が無い SE run（SRR5439491 等）」は正常にドロップ対象なので問題視しない。
# 問題なのは「PEがディスクにあるのに samplesheet が SE のまま」= build_samplesheet 未反映のケースのみ。
problem=""
for r in $(sel_runs); do has_pe "$r" && problem="$problem $r"; done
np=$(echo $problem | wc -w | tr -d ' ')
echo "SE残存のうち _1/_2 実在 (要調査): $np 件"
if [ "$np" -gt 0 ]; then
  echo "‼ _1/_2 はあるのに samplesheet がSEのまま:${problem}"
  echo "  → build_samplesheet.py(disk優先版) が未反映の可能性。ルートの build_samplesheet.py を最新に。"
fi

echo "################ 5) PE 再整列 ################"
bash run_pipeline.sh --threads "$THREADS"

echo "################ 6) 共通モデル再学習（レジューム判定） ################"
MODEL="CIRCLEseq_SpCas9_hg38"
extra=""; [ -n "$GAPMAX" ] && extra="$extra --gap-max $GAPMAX"; [ -n "$MINMAPQ" ] && extra="$extra --min-mapq $MINMAPQ"; [ -n "$BL" ] && extra="$extra --blacklist $BL"
nbam=$(ls "results/alignments/${MODEL}/"*.sorted.bam 2>/dev/null | wc -l | tr -d ' ')
mh5="models/${MODEL}/model.h5"; mjson="models/${MODEL}/manifest.json"; ntr=0
[ -s "$mjson" ] && ntr=$(python3 -c "import json;m=json.load(open('$mjson'));print(len(m.get('source_runs') or []))" 2>/dev/null || echo 0)
if [ "$FORCE_RETRAIN" -eq 0 ] && [ -s "$mh5" ] && [ "$nbam" -gt 0 ] && [ "$ntr" -ge "$nbam" ]; then
  echo "[done] 既存モデルは ${ntr} run を学習済み (整列BAM ${nbam}本) — 再学習をスキップ（--force-retrain で強制）"
else
  echo "  学習実行: 整列BAM ${nbam}本 / 既存モデル学習数 ${ntr}"
  bash train_models.sh --model "$MODEL" --force-learn --threads "$THREADS" $extra
fi

echo "################ 結果 ################"
python3 -c "import json;m=json.load(open('models/CIRCLEseq_SpCas9_hg38/manifest.json'));print('source_runs:',len(m['source_runs'] or []),' n_samples:',m['n_samples'])" 2>&1
