#!/usr/bin/env bash
#
# run_all.sh  -  汎用一括パイプライン（任意のファイルセット向け）
#   1) run_pipeline.sh   : Trim Galore → BWA-MEM → sorted BAM（+任意 blacklist 除去）
#   2) train_models.sh   : make_ae_input → concat → train_ae → models/<model>/model.h5 + manifest
#   3) (任意) run_cluster.sh : 潜在空間クラスタで on-target クラスター同定
#
# ※ run_pipeline.sh はアライメントまで。モデル構築は train_models.sh。本スクリプトが両者を連結する。
# ※ CIRCLE-seq 連結リードの PE 化が必要な公共データは rebuild_circleseq_pe.sh を使うこと。
#
# 前提:
#   - data/samplesheet.tsv（最小列: run_accession, model, fastq_1[, fastq_2]）
#       assembly は model 末尾(_hg38/_mm10)から自動導出、layout は fastq_2 有無で推定。
#   - gRNA は --grna で直接指定するか data/targets.tsv で run 別指定（どちらか必須）。
#   - trim_galore / bwa / samtools（必要なら bedtools）が PATH にあること。
#
# ======================== オプション ========================
# 入力:
#   --samplesheet FILE  サンプルシートTSV(既定 data/samplesheet.tsv)。相対パスは実行時CWD基準。
#                       最小列: run_accession, model, fastq_1 [, fastq_2]
#   --grna SPEC         gRNA(PAM無し)。配列を直接/カンマ・空白区切りで複数、またはファイルパス可
#                       (ファイルは A/C/G/T 15-30bp を自動抽出、名前/説明列は無視)。
#                       targets.tsv がある run はそちらが優先、無指定 run にこの値を使う。
#   --targets FILE      run別 grna/on_target/protocol の TSV(任意, 既定 data/targets.tsv)。
#   --protocol P        circleseq(既定)/guideseq を全 run に適用。
#   --cas-offinder FILE Cas-OFFinder 出力(off-target予測)を全 run に注釈として付与(任意)。
#                       ※ --cas-offinder 指定時は外部ファイルを使用(ot-method=external)。
#   --pam SEQ           builtin off-target 注釈の PAM(IUPAC可)。未指定は model 名の酵素から既定(SpCas9=NGG)。
#   --ot-method M       off-target注釈方式 auto(既定)/builtin/external/none。
#                       auto は --cas-offinder 指定時 external、無指定なら builtin(ゲノム走査・外部不要)。
#
# モデル名と assembly(重要):
#   --model-name NAME   model 列が NAME の行だけ処理する「フィルタ」。NAME は列値と完全一致が必要。
#   --force-model NAME  model 列を無視し全行を NAME として処理する「付与」。
#   --assembly ASM      hg38 / mm10 を明示。model 名の末尾が _hg38/_mm10 なら不要(自動導出)。
#                       ※ model 名に assembly が無い時(例 model=binds122)は --assembly hg38 が必須。
#                          参照ゲノムのパスを渡しても assembly 不明だと「BWAインデックス未定義」で全skip。
#
# 参照ゲノム(アライメント＋特徴抽出で使用):
#   --ref-hg38 PATH     hg38 参照を一括指定。PATH が *.fa ならそれを BWA に、その親dirを train に。
#                       ディレクトリなら DIR/genome.fa を BWA に、DIR を train に渡す。
#   --ref-mm10 PATH     mm10 も同様。
#   --bwa-hg38 FA / --bwa-mm10 FA         (個別) アライメント用 BWA index の genome.fa
#   --genome-hg38 DIR / --genome-mm10 DIR (個別) 特徴抽出用 genome FASTA ディレクトリ
#
# 出力先:
#   --outdir DIR        出力ルート。BAM=DIR/alignments, 中間=DIR/work, モデル=DIR/models,
#                       クラスタ=DIR/clusters にまとめる(align と train で自動的に揃う)。
#                       省略時は各スクリプト既定(results/ 等)。相対パスは実行時CWD基準。
#
# 除外 / 学習 / その他:
#   --blacklist BED        全 assembly に適用(.bed / .bed.gz)
#   --blacklist-hg38 BED / --blacklist-mm10 BED  assembly 別に適用(.gz 可)
#   --threads N            並列数(既定 8)
#   --gap-max N            ペア許容 gap(bp)   --min-mapq N  MAPQ 下限
#   --force-learn          既存モデルがあっても再学習(データを変えたら必須)
#   --cluster              最後に run_cluster.sh で on-target クラスター同定も実行
#   --parapeak             クラスタ後、on-targetクラスターのリードで parapeak を実行し、
#                          有意濃縮かつ特徴空間でon-targetと同位置のゲノム座標を Excel 出力
#                          (--cluster も自動ON)。control/blacklist/閾値は下記で指定。
#   --control RUN[,RUN]    parapeak の background(control) に使う同一モデル内 run_accession
#   --control-bam PATH[,PATH]  別ファイル/別プロジェクトの BAM を control に使う(絶対パス)
#   --parapeak-bin BIN     parapeak 実行ファイル(別Python環境時, 例 conda env の parapeak)
#   --parapeak-python PY   parapeak/openpyxl を持つ python(例 conda env の python)
#   -q / --min-count / --min-fold / --local-window  parapeak パラメータ
#   --epochs N / --latent-dim N   AE 学習パラメータ
#   --dry-run              実行せず各段の実コマンドを表示(確認用)
#
# ======================== 典型例 ========================
# (A) 自前データ一式を 1 モデルで学習。model 名に assembly が無いので --assembly を付与:
#   bash run_all.sh --samplesheet samplesheet.tsv --force-model binds122 --assembly hg38 \
#        --outdir out --grna hRHO.txt \
#        --blacklist /path/hg38-blacklist.bed.gz \
#        --ref-hg38 /refs/hg38/BWAIndex/genome.fa
#   # model 名を binds122_hg38 にすれば --assembly は不要(末尾から hg38 を導出)。
# (B) クラスタ同定まで通し、データ変更後に再学習:
#   bash run_all.sh --force-model X_hg38 --grna 'G1,G2' --outdir out --cluster --force-learn \
#        --ref-hg38 /refs/hg38/BWAIndex
# (C) まず dry-run で各段のコマンドを確認:
#   bash run_all.sh --force-model X_hg38 --grna hRHO.txt --outdir out --dry-run
#
# ※ スクリプトは cd しないので、相対パスはすべて実行時の作業ディレクトリ基準。
# ※ CIRCLE-seq 連結リードの PE 化が要る公共データは rebuild_circleseq_pe.sh を使う。
#
set -uo pipefail
# cd しない: ユーザ指定の相対パス(samplesheet/fastq/outdir等)を呼び出し時のCWD基準で解決する
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

MODEL_NAME=""; FORCE_MODEL=""; GRNA=""; PROTO=""; CAS=""; PAM=""; OTM=""; ASM=""; THREADS=8; SAMPLESHEET=""; OUTDIR=""; TARGETS=""; DRY=0; DO_CLUSTER=0; DO_PARAPEAK=0; FORCE=""
PK_CONTROL=""; PK_CONTROL_BAM=""; PK_BIN=""; PK_PY=""; PK_OPTS=()
GAPMAX=""; MINMAPQ=""; BL_ALL=""; BL_HG38=""; BL_MM10=""
BWA_HG38=""; BWA_MM10=""; GEN_HG38=""; GEN_MM10=""
EXTRA_TRAIN=()   # --epochs/--latent-dim 等の train 透過引数

while [ $# -gt 0 ]; do
  case "$1" in
    --model-name|--model) MODEL_NAME="$2"; shift ;;
    --force-model)        FORCE_MODEL="$2"; shift ;;
    --grna)               GRNA="$2"; shift ;;
    --protocol)           PROTO="$2"; shift ;;
    --cas-offinder)       CAS="$2"; shift ;;
    --pam)                PAM="$2"; shift ;;
    --ot-method)          OTM="$2"; shift ;;
    --assembly)           ASM="$2"; shift ;;
    --threads)            THREADS="$2"; shift ;;
    --samplesheet)        SAMPLESHEET="$2"; shift ;;
    --outdir)             OUTDIR="$2"; shift ;;
    --targets)            TARGETS="$2"; shift ;;
    --gap-max)            GAPMAX="$2"; shift ;;
    --min-mapq)           MINMAPQ="$2"; shift ;;
    --blacklist)          BL_ALL="$2"; shift ;;
    --blacklist-hg38)     BL_HG38="$2"; shift ;;
    --blacklist-mm10)     BL_MM10="$2"; shift ;;
    --bwa-hg38)           BWA_HG38="$2"; shift ;;
    --bwa-mm10)           BWA_MM10="$2"; shift ;;
    --genome-hg38)        GEN_HG38="$2"; shift ;;
    --genome-mm10)        GEN_MM10="$2"; shift ;;
    --ref-hg38)           _r="$2"; case "$_r" in *.fa|*.fasta|*.fna|*.fa.gz) BWA_HG38="$_r"; GEN_HG38="$(dirname "$_r")";; *) BWA_HG38="$_r/genome.fa"; GEN_HG38="$_r";; esac; shift ;;
    --ref-mm10)           _r="$2"; case "$_r" in *.fa|*.fasta|*.fna|*.fa.gz) BWA_MM10="$_r"; GEN_MM10="$(dirname "$_r")";; *) BWA_MM10="$_r/genome.fa"; GEN_MM10="$_r";; esac; shift ;;
    --force-learn)        FORCE="--force-learn" ;;
    --cluster)            DO_CLUSTER=1 ;;
    --parapeak)           DO_PARAPEAK=1; DO_CLUSTER=1 ;;
    --control)            PK_CONTROL="$2"; shift ;;
    --control-bam)        PK_CONTROL_BAM="$2"; shift ;;
    --parapeak-bin)       PK_BIN="$2"; shift ;;
    --parapeak-python)    PK_PY="$2"; shift ;;
    -q|--qvalue)          PK_OPTS+=(-q "$2"); shift ;;
    --min-count)          PK_OPTS+=(--min-count "$2"); shift ;;
    --min-fold)           PK_OPTS+=(--min-fold "$2"); shift ;;
    --local-window)       PK_OPTS+=(--local-window "$2"); shift ;;
    --epochs)             EXTRA_TRAIN+=(--epochs "$2"); shift ;;
    --latent-dim)         EXTRA_TRAIN+=(--latent-dim "$2"); shift ;;
    --dry-run)            DRY=1 ;;
    -h|--help)            grep '^#' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "不明な引数: $1" >&2; exit 2 ;;
  esac
  shift
done

# 共通の透過引数を組み立て
align_args=(--threads "$THREADS")
train_args=(--threads "$THREADS")
[ -n "$MODEL_NAME" ] && { align_args+=(--model "$MODEL_NAME"); train_args+=(--model "$MODEL_NAME"); }
[ -n "$FORCE_MODEL" ] && { align_args+=(--force-model "$FORCE_MODEL"); train_args+=(--force-model "$FORCE_MODEL"); }
[ -n "$GRNA" ]  && train_args+=(--grna "$GRNA")
[ -n "$PROTO" ] && train_args+=(--protocol "$PROTO")
[ -n "$CAS" ]   && train_args+=(--cas-offinder "$CAS")
[ -n "$PAM" ]   && train_args+=(--pam "$PAM")
[ -n "$OTM" ]   && train_args+=(--ot-method "$OTM")
[ -n "$ASM" ]   && { align_args+=(--assembly "$ASM"); train_args+=(--assembly "$ASM"); }
[ -n "$SAMPLESHEET" ] && { align_args+=(--samplesheet "$SAMPLESHEET"); train_args+=(--samplesheet "$SAMPLESHEET"); }
[ -n "$OUTDIR" ]      && { align_args+=(--outdir "$OUTDIR"); train_args+=(--outdir "$OUTDIR" --work "$OUTDIR/work" --models "$OUTDIR/models"); }
[ -n "$TARGETS" ]     && train_args+=(--targets "$TARGETS")
[ -n "$GAPMAX" ]  && train_args+=(--gap-max "$GAPMAX")
[ -n "$MINMAPQ" ] && train_args+=(--min-mapq "$MINMAPQ")
# blacklist: align は全種対応、train は単一 BED のみ（--blacklist）
[ -n "$BL_ALL" ]  && { align_args+=(--blacklist "$BL_ALL"); train_args+=(--blacklist "$BL_ALL"); }
[ -n "$BL_HG38" ] && align_args+=(--blacklist-hg38 "$BL_HG38")
[ -n "$BL_MM10" ] && align_args+=(--blacklist-mm10 "$BL_MM10")
# 参照ゲノム: align は BWA index(.fa)、train は genome-dir
[ -n "$BWA_HG38" ] && align_args+=(--bwa-hg38 "$BWA_HG38")
[ -n "$BWA_MM10" ] && align_args+=(--bwa-mm10 "$BWA_MM10")
[ -n "$GEN_HG38" ] && train_args+=(--genome-hg38 "$GEN_HG38")
[ -n "$GEN_MM10" ] && train_args+=(--genome-mm10 "$GEN_MM10")
[ -n "$FORCE" ]   && train_args+=("$FORCE")
[ "${#EXTRA_TRAIN[@]}" -gt 0 ] && train_args+=("${EXTRA_TRAIN[@]}")
[ "$DRY" -eq 1 ] && { align_args+=(--dry-run); train_args+=(--dry-run); }

echo "################ 1) アライメント (run_pipeline.sh) ################"
echo "+ bash $SCRIPT_DIR/run_pipeline.sh ${align_args[*]}"
bash "$SCRIPT_DIR/run_pipeline.sh" "${align_args[@]}" || { echo "run_pipeline 失敗"; exit 1; }

echo
echo "################ 2) モデル構築 (train_models.sh) ################"
echo "+ bash $SCRIPT_DIR/train_models.sh ${train_args[*]}"
bash "$SCRIPT_DIR/train_models.sh" "${train_args[@]}" || { echo "train_models 失敗"; exit 1; }

if [ "$DO_CLUSTER" -eq 1 ]; then
  echo
  echo "################ 3) on-target クラスター (run_cluster.sh) ################"
  cl_args=()
  cl_model="${FORCE_MODEL:-$MODEL_NAME}"
  [ -n "$cl_model" ] && cl_args+=(--model-name "$cl_model")
  [ -n "$TARGETS" ] && cl_args+=(--targets "$TARGETS")
  [ -n "$OUTDIR" ] && cl_args+=(--work "$OUTDIR/work" --models-dir "$OUTDIR/models" --out "$OUTDIR/clusters")
  if [ "$DRY" -eq 1 ]; then
    echo "(dry-run) + bash $SCRIPT_DIR/run_cluster.sh ${cl_args[*]}"
  else
    bash "$SCRIPT_DIR/run_cluster.sh" "${cl_args[@]}" || echo "[warn] run_cluster 失敗（モデル/特徴量を確認）"
  fi
fi

if [ "$DO_PARAPEAK" -eq 1 ]; then
  echo
  echo "################ 4) parapeak 有意濃縮 + Excel (on-targetクラスター) ################"
  pk_model="${FORCE_MODEL:-$MODEL_NAME}"
  pp_args=(--model-name "$pk_model")
  [ -n "$OUTDIR" ]     && pp_args+=(--outdir "$OUTDIR")
  [ -n "$TARGETS" ]    && pp_args+=(--targets "$TARGETS")
  [ -n "$PK_CONTROL" ] && pp_args+=(--control "$PK_CONTROL")
  [ -n "$PK_CONTROL_BAM" ] && pp_args+=(--control-bam "$PK_CONTROL_BAM")
  [ -n "$BL_ALL" ]     && pp_args+=(--blacklist "$BL_ALL")
  [ -n "$PK_BIN" ]     && pp_args+=(--parapeak-bin "$PK_BIN")
  [ -n "$PK_PY" ]      && pp_args+=(--python "$PK_PY")
  pp_args+=("${PK_OPTS[@]}")
  ppdir="${OUTDIR:-results}/parapeak/${pk_model}"
  xlsx="${ppdir}/${pk_model}_significant.xlsx"
  xpy="${PK_PY:-python3}"   # openpyxl を持つ環境(conda)で Excel 生成
  if [ "$DRY" -eq 1 ]; then
    echo "(dry-run) + bash $SCRIPT_DIR/run_parapeak.sh ${pp_args[*]}"
    echo "(dry-run) + $xpy $SCRIPT_DIR/python/significant_to_xlsx.py --parapeak-dir $ppdir --out $xlsx"
  else
    if bash "$SCRIPT_DIR/run_parapeak.sh" "${pp_args[@]}"; then
      "$xpy" "$SCRIPT_DIR/python/significant_to_xlsx.py" --parapeak-dir "$ppdir"         --out "$xlsx" --model "$pk_model"         || echo "[warn] Excel 生成失敗（openpyxl を conda install）"
    else
      echo "[warn] run_parapeak 失敗"
    fi
  fi
fi

echo
echo "完了。models/<model>/model.h5 + manifest.json"
[ "$DO_CLUSTER" -eq 1 ] && echo "クラスタ結果: results/clusters/<model>/"
[ "$DO_PARAPEAK" -eq 1 ] && echo "有意濃縮(on-targetクラスター) Excel: ${OUTDIR:-results}/parapeak/<model>/<model>_significant.xlsx"
