#!/usr/bin/env bash
#
# train_models.sh
# samplesheet.tsv + targets.tsv に従い、モデル群(<protocol>_<enzyme>_<assembly>)ごとに
#   各BAM -> make_ae_input.py -> (Runを連結) concat_ae_input.py -> train_ae.py
# を実行し、models/<model>/ に model.h5 + manifest.json を保存する。
#
# 方針:
#   - AE は control を使わない(A方針)。既定で *_Control_* は学習スキップ(parapeak背景用)。
#     --include-control で含める。
#   - 複数positive(+gRNA,+enzyme)を連結して共通モデルを学習。
#   - レジューム: 既存の中間/モデルがあれば再利用（--force-learn で再学習）。
#
# 前提: make_ae_input.py / concat_ae_input.py / train_ae.py が python/ にあり、
#       trim後BAMは results/alignments/<model>/<run>.sorted.bam。
#       per-run の grna / cas_offinder / on_target は data/targets.tsv に記入済み。
#
# 使い方:
#   ./train_models.sh                       # 全(非control)モデルを学習
#   ./train_models.sh --dry-run
#   ./train_models.sh --model GUIDEseq_SpCas9_hg38
#   ./train_models.sh --include-control
#   ./train_models.sh --epochs 200 --latent-dim 16
#   ./train_models.sh --samplesheet data/ss.tsv --outdir results --targets data/t.tsv  # パス上書き
#   ./train_models.sh --work work --models models --genome-hg38 /ref/hg38/BWAIndex
#   ./train_models.sh --force-model X_hg38 --grna 'G1,G2,G3'   # targets.tsv 無しで gRNA を直接指定
#   ./train_models.sh --force-model X_hg38 --grna hRHO.txt --cas-offinder cas.out  # cas-offinder注釈を全runに
#
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYDIR="${SCRIPT_DIR}/python"
SS="${SCRIPT_DIR}/data/samplesheet.tsv"
TARGETS="${SCRIPT_DIR}/data/targets.tsv"
ALNDIR="${SCRIPT_DIR}/results/alignments"
WORK="${SCRIPT_DIR}/work"
MODELS="${SCRIPT_DIR}/models"

# 参照ゲノム(FASTAディレクトリ)。assembly から解決。
GENOME_HG38="/home/data/references/iGenomes/Homo_sapiens/UCSC/hg38/Sequence/BWAIndex"  # genome.fa (UCSC hg38, BAMと同一)
GENOME_MM10="/home/data/references/iGenomes/Mus_musculus/UCSC/mm10/Sequence/WholeGenomeFasta"
BLACKLIST=""   # 任意: ENCODE blacklist BED (例: /home/data/references/blacklist/hg38.bed)

genome_dir_for(){ case "$1" in hg38) echo "$GENOME_HG38";; mm10) echo "$GENOME_MM10";; *) echo "";; esac; }

DRY_RUN=0; MODEL_FILTER=""; FORCE_MODEL=""; GRNA_CLI=""; PROTO_CLI=""; CAS_CLI=""; PAM_CLI=""; OT_METHOD=""; ASM_OVERRIDE=""; INCLUDE_CONTROL=0; FORCE=""; THREADS="${THREADS:-8}"; GAPMAX="" ; MINMAPQ=""
EPOCHS=""; LATENT=""; PYARGS=()
while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run)          DRY_RUN=1 ;;
    --model)            MODEL_FILTER="$2"; shift ;;
    --force-model)      FORCE_MODEL="$2"; shift ;;
    --grna)             GRNA_CLI="$2"; shift ;;
    --protocol)         PROTO_CLI="$2"; shift ;;
    --cas-offinder)     CAS_CLI="$2"; shift ;;
    --pam)              PAM_CLI="$2"; shift ;;
    --ot-method)        OT_METHOD="$2"; shift ;;
    --assembly)         ASM_OVERRIDE="$2"; shift ;;
    --include-control)  INCLUDE_CONTROL=1 ;;
    --force-learn)      FORCE="--force-learn" ;;
    --threads)          THREADS="$2"; shift ;;
    --gap-max)          GAPMAX="$2"; shift ;;
    --min-mapq)         MINMAPQ="$2"; shift ;;
    --blacklist)        BLACKLIST="$2"; shift ;;
    --samplesheet)      SS="$2"; shift ;;
    --targets)          TARGETS="$2"; shift ;;
    --outdir)           ALNDIR="$2/alignments"; shift ;;
    --alndir)           ALNDIR="$2"; shift ;;
    --work)             WORK="$2"; shift ;;
    --models)           MODELS="$2"; shift ;;
    --genome-hg38)      GENOME_HG38="$2"; shift ;;
    --genome-mm10)      GENOME_MM10="$2"; shift ;;
    --epochs)           PYARGS+=(--epochs "$2"); shift ;;
    --latent-dim)       PYARGS+=(--latent-dim "$2"); shift ;;
    --hidden-dims)      shift; while [ $# -gt 0 ] && [[ "$1" != --* ]]; do PYARGS+=(--hidden-dims "$1"); shift; done; continue ;;
    --blacklist)        BLACKLIST="$2"; shift ;;
    -h|--help)          grep '^#' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "不明な引数: $1" >&2; exit 2 ;;
  esac
  shift
done

run(){ echo "+ $*"; [ "$DRY_RUN" -eq 1 ] || eval "$*"; }

# 依存チェック
if [ "$DRY_RUN" -eq 0 ]; then
  for f in make_ae_input.py concat_parts.py train_ae.py; do
    [ -f "$PYDIR/$f" ] || { echo "必要なスクリプトがありません: $PYDIR/$f" >&2; exit 1; }
  done
  command -v samtools >/dev/null 2>&1 || { echo "samtools が必要です (name-sort用)" >&2; exit 1; }
  samtools --version >/dev/null 2>&1 || { echo "ERROR: samtools が実行できません(共有ライブラリ不足?)。中断します。" >&2; exit 1; }
fi
[ -f "$SS" ]      || { echo "samplesheet がありません: $SS" >&2; exit 1; }
if [ -z "$GRNA_CLI" ] && [ ! -f "$TARGETS" ]; then echo "targets.tsv がありません（--grna 指定なら不要）: $TARGETS" >&2; exit 1; fi

# targets.tsv から run の指定列を取得
tget(){ [ -f "$TARGETS" ] || return 0; awk -F'\t' -v r="$1" -v c="$2" 'NR==1{gsub(/\r/,"");for(i=1;i<=NF;i++)h[$i]=i;next} {gsub(/\r/,"")} $1==r{ if(c in h) print $(h[c]); exit }' "$TARGETS"; }
# model の assembly（最後の _ 以降）
asm_of(){ echo "${1##*_}"; }

# 対象モデル一覧
if [ -n "$FORCE_MODEL" ]; then
  models="$FORCE_MODEL"
else
  models=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{gsub(/\r/,"");print $(h["model"])}' "$SS" | sort -u | grep -v '^$')
fi

echo "models/ 出力先: $MODELS"
[ "$DRY_RUN" -eq 1 ] && echo "(dry-run: コマンド表示のみ)"

n_model=0; n_skip_model=0
for model in $models; do
  [ -n "$MODEL_FILTER" ] && [ "$model" != "$MODEL_FILTER" ] && continue
  if echo "$model" | grep -q '_Control_' && [ "$INCLUDE_CONTROL" -eq 0 ]; then
    echo "[skip] $model : control モデルは AE 学習対象外（parapeak背景用）。--include-control で含める"
    n_skip_model=$((n_skip_model+1)); continue
  fi
  asm="$(asm_of "$model")"; [ -n "$ASM_OVERRIDE" ] && asm="$ASM_OVERRIDE"; genome="$(genome_dir_for "$asm")"
  if [ -z "$genome" ]; then
    echo "[skip] $model : assembly '$asm' の genome-dir 未定義"; n_skip_model=$((n_skip_model+1)); continue
  fi

  echo
  echo "==== モデル: $model  (assembly=$asm) ===================="
  mwork="${WORK}/${model}"; mkdir -p "$mwork"
  # このモデルの Run 一覧
  if [ -n "$FORCE_MODEL" ]; then
    runs=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{gsub(/\r/,""); r=$(h["run_accession"]); if(r!="")print r}' "$SS")
  else
    runs=$(awk -F'\t' -v m="$model" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{gsub(/\r/,""); if($(h["model"])==m)print $(h["run_accession"])}' "$SS")
  fi

  tokens=()
  for run in $runs; do
    bam="${ALNDIR}/${model}/${run}.sorted.bam"
    grna="$(tget "$run" grna)"; cas="$(tget "$run" cas_offinder)"
    proto="$(tget "$run" protocol)"; dsodn="$(tget "$run" dsODN)"
    [ -z "$grna" ] && grna="$GRNA_CLI"      # targets 無指定なら CLI の --grna を使用
    [ -z "$proto" ] && proto="$PROTO_CLI"
    [ -z "$cas" ] && cas="$CAS_CLI"      # targets 無指定なら CLI の --cas-offinder
    pam="$(tget "$run" pam)"; [ -z "$pam" ] && pam="$PAM_CLI"
    # run 単位の酵素/PAM側(targets.tsv の enzyme, pam_side 列)。
    # 1つの共通モデルに SpCas9 と Cas12a を混在させられる。
    enz="$(tget "$run" enzyme)"; [ -z "$enz" ] && enz="$model"
    pside="$(tget "$run" pam_side)"
    if [ "$DRY_RUN" -eq 0 ] && [ ! -s "$bam" ]; then
      echo "  [skip] $run : BAM 不在 $bam"; continue
    fi
    if [ -z "$grna" ]; then
      echo "  [skip] $run : targets.tsv に grna 未設定"; continue
    fi
    outp="${mwork}/${run}"
    # レジューム: 既存の _features.npy と _meta.tsv が両方そろえば make_ae_input をスキップ
    if [ "$DRY_RUN" -eq 1 ] || [ ! -s "${outp}_features.npy" ] || [ ! -s "${outp}_meta.tsv" ]; then
      # make_ae_input は name-sorted BAM 前提。
      # 既に SO:queryname なら再ソートせずそのまま使う(大幅な時間/容量削減)。
      nsbam="${mwork}/${run}.nsorted.bam"
      so="$(samtools view -H "$bam" 2>/dev/null | awk '/^@HD/{for(i=1;i<=NF;i++) if($i ~ /^SO:/){sub(/^SO:/,"",$i); print $i}}' | head -1)"
      if [ "$so" = "queryname" ]; then
        echo "  [info] $run : 既に name-sorted のため再ソートをスキップ"
        nsbam="$bam"; NS_TEMP=0
      else
        if ! run "samtools sort -n -@ $THREADS -o '$nsbam' '$bam'"; then
          echo "  [fail] $run : name-sort 失敗"; continue
        fi
        NS_TEMP=1
      fi
      cmd="python3 '$PYDIR/make_ae_input.py' -i '$nsbam' -g '$genome' --grna '$grna' --protocol '${proto:-circleseq}' -o '$outp'"
      cmd="$cmd --enzyme '$enz'"                   # run 単位。無ければ model 名
      [ -n "$pam" ]    && cmd="$cmd --pam '$pam'"
      [ -n "$pside" ] && cmd="$cmd --pam-side '$pside'"
      [ -n "$OT_METHOD" ] && cmd="$cmd --ot-method $OT_METHOD"
      [ -n "$cas" ]    && cmd="$cmd --cas-offinder '$cas'"
      [ -n "$GAPMAX" ] && cmd="$cmd --gap-max $GAPMAX"
      [ -n "$MINMAPQ" ]&& cmd="$cmd --min-mapq $MINMAPQ"
      [ -n "$dsodn" ] && cmd="$cmd --dsODN '$dsodn'"
      [ -n "$BLACKLIST" ] && cmd="$cmd --blacklist '$BLACKLIST'"
      if ! run "$cmd"; then
        echo "  [fail] $run : make_ae_input 失敗"
        [ "${NS_TEMP:-0}" -eq 1 ] && run "rm -f '$nsbam'"
        run "rm -f '${outp}_features.npy' '${outp}_meta.tsv'"; continue
      fi
      [ "${NS_TEMP:-0}" -eq 1 ] && run "rm -f '$nsbam'"
    else
      echo "  [done] $run : 既存の特徴量を再利用"
    fi
    tokens+=("$run=$outp")
  done

  if [ "${#tokens[@]}" -eq 0 ]; then
    echo "[skip] $model : 学習可能な Run がありません（targets/BAM を確認）"
    n_skip_model=$((n_skip_model+1)); continue
  fi

  combined="${mwork}/combined"
  if ! run "python3 '$PYDIR/concat_parts.py' -o '$combined' ${tokens[*]}"; then
    echo "[fail] $model : 連結失敗"; n_skip_model=$((n_skip_model+1)); continue
  fi

  outdir="${MODELS}/${model}"; mkdir -p "$outdir"
  # 共通モデルは全read学習（--on-target は付けない）。manifestは train_ae.py が出力。
  tcmd="python3 '$PYDIR/train_ae.py' --features '${combined}_features.npy' --meta '${combined}_meta.tsv' --output '$outdir' $FORCE"
  for a in "${PYARGS[@]}"; do tcmd="$tcmd '$a'"; done
  if ! run "$tcmd"; then echo "[fail] $model : train_ae 失敗"; n_skip_model=$((n_skip_model+1)); continue; fi
  echo "[ok] $model -> $outdir/model.h5 (+ manifest.json)"
  n_model=$((n_model+1))
done

echo
echo "完了。学習モデル=$n_model, スキップ=$n_skip_model"
echo "保存先: $MODELS/<model>/model.h5 + manifest.json"
