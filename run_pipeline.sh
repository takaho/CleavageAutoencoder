#!/usr/bin/env bash
#
# run_pipeline.sh
# samplesheet.tsv に従い、各 Run について
#   1) Trim Galore でアダプタ/品質トリミング
#   2) BWA-MEM で種に応じた参照(hg38/mm10)へマッピング
#   3) samtools で sort / index / flagstat
# を実行し、結果を「モデル(<enzyme>_<assembly>)」ごとに整理する。
#
# 頑健性:
#   - fastq が存在しない Run は Trim Galore を呼ばずにスキップ（存在チェック）。
#   - 1 件が失敗しても全体は止めず、失敗件数を集計して継続（set -e は使わない）。
#   - TSV解析は awk（bashのIFS分割は空フィールドを詰めるため使わない）。
#   - 既存の完成 BAM はスキップ（レジューム）。
#
# 前提:
#   - build_samplesheet.py で data/samplesheet.tsv を生成し、flag が ok 以外の行は
#     species/assembly/enzyme/model を手修正済みであること。
#   - trim_galore, cutadapt, bwa, samtools が PATH にあること。
#   - 参照 BWA インデックス:
#       hg38: /home/data/references/iGenomes/Homo_sapiens/UCSC/hg38/Sequence/BWAIndex/genome.fa
#       mm10: /home/data/references/iGenomes/Mus_musculus/UCSC/mm10/Sequence/BWAIndex/genome.fa
#
# ======================== オプション ========================
# 入力/選択:
#   --samplesheet FILE   サンプルシートTSV(既定 data/samplesheet.tsv)。相対パスは実行時CWD基準。
#                        最小列: run_accession, model, fastq_1 [, fastq_2]
#   --model NAME         model 列が NAME の行だけ処理(フィルタ、完全一致)。
#   --force-model NAME   model 列を無視し全行を NAME として処理(付与)。
#   --assembly ASM       hg38/mm10 を明示。model 末尾が _hg38/_mm10 なら不要(自動導出)。
#                        ※ model に assembly が無い時(例 binds122)は必須。無いと
#                           「assembly '...' 用 BWA インデックス未定義」で全 skip される。
# 参照ゲノム(BWA index の genome.fa):
#   --bwa-hg38 FA        hg38 の genome.fa (内蔵既定パスを上書き)
#   --bwa-mm10 FA        mm10 の genome.fa
# 出力先:
#   --outdir DIR         出力ルート(既定 results)。
#                        BAM=DIR/alignments/<model>/<run>.sorted.bam, 中間=DIR/trimmed, ログ=DIR/logs。
#   --keep-trim          トリミング中間 fastq を残す(既定は削除)。
# blacklist 除去(bedtools で sort 後に実施):
#   --blacklist BED        全 assembly に適用(.bed / .bed.gz)
#   --blacklist-hg38 BED   assembly 別に適用(.gz 可)
#   --blacklist-mm10 BED
# その他:
#   --threads N          並列数(既定 8)
#   --dry-run            実コマンド表示のみ(存在チェックは省略)
#
# 例:
#   ./run_pipeline.sh --samplesheet data/samplesheet.tsv --outdir results --threads 16
#   ./run_pipeline.sh --force-model binds122 --assembly hg38 \
#        --bwa-hg38 /refs/hg38/BWAIndex/genome.fa --outdir out --threads 16
#   ./run_pipeline.sh --model GUIDEseq_SpCas9_hg38 --blacklist-hg38 /path/hg38.bl.bed.gz
#
# 最小サンプルシート: 必須列は run_accession, model, fastq_1 (PEなら fastq_2) のみ。
#   assembly は model 末尾(<proto>_<enzyme>_<assembly>)から自動導出、layout は fastq_2 有無で推定。
#   他の列(species/enzyme/flag/sample_title 等)は無くても動作する。
#
set -uo pipefail   # -e は付けない（1件の失敗で全体を止めないため）

# ---- 参照(必要なら書き換え) -------------------------------------------------
HG38_BWA="/home/data/references/iGenomes/Homo_sapiens/UCSC/hg38/Sequence/BWAIndex/genome.fa"
MM10_BWA="/home/data/references/iGenomes/Mus_musculus/UCSC/mm10/Sequence/BWAIndex/genome.fa"
# Bowtie2 版（参考）:
#   hg38: /home/data/references/iGenomes/Homo_sapiens/UCSC/hg38/Sequence/Bowtie2Index/genome
#   mm10: /home/data/references/iGenomes/Mus_musculus/UCSC/mm10/Sequence/Bowtie2Index/genome

bwa_index_for() {
  case "$1" in
    hg38) echo "$HG38_BWA" ;;
    mm10) echo "$MM10_BWA" ;;
    *)    echo "" ;;
  esac
}

# assembly ごとの blacklist BED を返す（--blacklist 明示が最優先）
bl_for() {
  if [ -n "$BL_ALL" ]; then echo "$BL_ALL"; return; fi
  case "$1" in
    hg38) echo "$BL_HG38" ;;
    mm10) echo "$BL_MM10" ;;
    *)    echo "" ;;
  esac
}

# ---- 既定値/引数 ------------------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SAMPLESHEET="${SCRIPT_DIR}/data/samplesheet.tsv"
OUTDIR="${SCRIPT_DIR}/results"
THREADS=8
DRY_RUN=0
MODEL_FILTER=""
FORCE_MODEL=""
KEEP_TRIM=0
BL_ALL=""; BL_HG38=""; BL_MM10=""; ASM_OVERRIDE=""

while [ $# -gt 0 ]; do
  case "$1" in
    --dry-run)     DRY_RUN=1 ;;
    --keep-trim)   KEEP_TRIM=1 ;;
    --threads)     THREADS="$2"; shift ;;
    --model)       MODEL_FILTER="$2"; shift ;;
    --force-model) FORCE_MODEL="$2"; shift ;;
    --samplesheet) SAMPLESHEET="$2"; shift ;;
    --outdir)      OUTDIR="$2"; shift ;;
    --blacklist)        BL_ALL="$2"; shift ;;
    --bwa-hg38)         HG38_BWA="$2"; shift ;;
    --bwa-mm10)         MM10_BWA="$2"; shift ;;
    --assembly)         ASM_OVERRIDE="$2"; shift ;;
    --blacklist-hg38)   BL_HG38="$2"; shift ;;
    --blacklist-mm10)   BL_MM10="$2"; shift ;;
    -h|--help)     grep '^#' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "不明な引数: $1" >&2; exit 2 ;;
  esac
  shift
done

run() { echo "+ $*"; [ "$DRY_RUN" -eq 1 ] || eval "$*"; }

# ---- 依存チェック -----------------------------------------------------------
if [ "$DRY_RUN" -eq 0 ]; then
  for t in trim_galore cutadapt bwa samtools; do
    command -v "$t" >/dev/null 2>&1 || { echo "必要なツールがありません: $t" >&2; exit 1; }
  done
  # samtools が「存在するが実行できない」(共有ライブラリ不足 等)場合、quickcheck 失敗を
  # BAM不正と誤認して正常BAMを削除する事故を防ぐため、ここで実行可否を確認して即中断する。
  if ! samtools --version >/dev/null 2>&1; then
    echo "ERROR: samtools が実行できません（libncursesw.so.5 等の共有ライブラリ不足の可能性）。" >&2
    echo "       BAM の誤削除を防ぐため中断します。samtools を修復してから再実行してください。" >&2
    exit 1
  fi
fi
[ -f "$SAMPLESHEET" ] || { echo "samplesheet が見つかりません: $SAMPLESHEET" >&2; exit 1; }

# ---- blacklist の gzip 展開（.gz は一時BEDへ展開し、以後それを使う）-----------
BL_TMPS=""
resolve_bl() {   # $1 = 変数名(BL_ALL/BL_HG38/BL_MM10)。.gz なら展開して中身を差し替える
  local name="$1"; local f="${!name}"
  [ -z "$f" ] && return
  if [ ! -s "$f" ]; then echo "[warn] blacklist が見つからない: $f" >&2; return; fi
  case "$f" in
    *.gz)
      [ "$DRY_RUN" -eq 1 ] && { echo "(dry-run) blacklist gz 展開は省略: $f"; return; }
      local t; t="$(mktemp "${TMPDIR:-/tmp}/bl.XXXXXX")" || return
      if zcat "$f" > "$t" 2>/dev/null && [ -s "$t" ]; then
        printf -v "$name" '%s' "$t"; BL_TMPS="$BL_TMPS $t"
        echo "[info] blacklist 展開: $(basename "$f") -> $t"
      else
        rm -f "$t"; echo "[warn] blacklist 展開失敗: $f" >&2
      fi ;;
  esac
}
resolve_bl BL_ALL; resolve_bl BL_HG38; resolve_bl BL_MM10
trap '[ -n "$BL_TMPS" ] && rm -f $BL_TMPS' EXIT

TRIMDIR="${OUTDIR}/trimmed"; ALNDIR="${OUTDIR}/alignments"; LOGDIR="${OUTDIR}/logs"
mkdir -p "$TRIMDIR" "$ALNDIR" "$LOGDIR"

echo "samplesheet: $SAMPLESHEET"
echo "出力先     : $OUTDIR   (threads=$THREADS)"
[ "$DRY_RUN" -eq 1 ] && echo "(dry-run: コマンド表示のみ・存在チェックは省略)"
[ -n "$MODEL_FILTER" ] && echo "対象モデル : $MODEL_FILTER"

n_done=0; n_skip=0; n_fail=0
# ---- 本処理 -----------------------------------------------------------------
# awk で必要列(run,model,assembly,layout,fastq_1,fastq_2)を \037 区切りで抽出。
while IFS=$'\037' read -r run model asm layout fq1 fq2; do
  [ -z "$run" ] && continue
  [ -n "$FORCE_MODEL" ] && model="$FORCE_MODEL"
  [ -n "$MODEL_FILTER" ] && [ "$model" != "$MODEL_FILTER" ] && continue

  # 分類・参照チェック（簡素サンプルシート対応）
  if [ -z "$model" ]; then
    echo "[skip] $run : model 未設定（samplesheet に model 列が必要）"; n_skip=$((n_skip+1)); continue
  fi
  # assembly 省略時は model 末尾(<proto>_<enzyme>_<assembly>)から導出
  [ -z "$asm" ] && asm="${model##*_}"
  [ -n "$ASM_OVERRIDE" ] && asm="$ASM_OVERRIDE"   # model名に依存せず明示指定を優先
  # layout 省略時は fastq_2 の有無から推定
  [ -z "$layout" ] && { [ -n "$fq2" ] && layout="PE" || layout="SE"; }
  idx="$(bwa_index_for "$asm")"
  if [ -z "$idx" ]; then
    echo "[skip] $run : assembly '$asm' 用 BWA インデックス未定義"; n_skip=$((n_skip+1)); continue
  fi

  mdir="${ALNDIR}/${model}"; bam="${mdir}/${run}.sorted.bam"; mkdir -p "$mdir"
  rm -f "${bam}.tmp"   # 前回の途中終了ゴミを除去
  if [ -s "$bam" ]; then
    if [ "$DRY_RUN" -eq 1 ] || { samtools quickcheck "$bam" 2>/dev/null && [ -s "${bam}.bai" ]; }; then
      echo "[done] $run : 完成BAM(+index)あり — スキップ"; n_skip=$((n_skip+1)); continue
    else
      echo "[redo] $run : 不完全BAM検出（途中終了?）— 削除して再整列"
      rm -f "$bam" "${bam}.bai" "${bam%.bam}.flagstat.txt"
    fi
  fi

  # fastq 存在チェック（存在しない fastq で Trim Galore を起動しない）
  if [ "$DRY_RUN" -eq 0 ]; then
    if [ -z "$fq1" ] || [ ! -s "$fq1" ]; then
      echo "[skip] $run : fastq 不在（未取得）: ${fq1:-<空>}"; n_skip=$((n_skip+1)); continue
    fi
    if [ "$layout" = "PE" ] && { [ -z "$fq2" ] || [ ! -s "$fq2" ]; }; then
      echo "[skip] $run : R2 不在（未取得）: ${fq2:-<空>}"; n_skip=$((n_skip+1)); continue
    fi
  fi

  echo
  echo "==== $run  (model=$model, layout=$layout) ===================="
  tdir="${TRIMDIR}/${run}"; mkdir -p "$tdir"
  rg="@RG\\tID:${run}\\tSM:${run}\\tLB:${model}\\tPL:ILLUMINA"
  tlog="${LOGDIR}/${run}.trim.log"; blog="${LOGDIR}/${run}.bwa.log"

  # 1) Trim Galore（既存の健全なトリミング出力があれば再トリムしない＝レジューム）
  skip_trim=0
  if [ "$DRY_RUN" -eq 0 ]; then
    if [ "$layout" = "PE" ] && [ -n "$fq2" ]; then
      et1=$(ls "$tdir"/*_val_1.fq.gz 2>/dev/null | head -1)
      et2=$(ls "$tdir"/*_val_2.fq.gz 2>/dev/null | head -1)
      if [ -n "$et1" ] && [ -s "$et1" ] && gzip -t "$et1" 2>/dev/null \
         && [ -n "$et2" ] && [ -s "$et2" ] && gzip -t "$et2" 2>/dev/null; then skip_trim=1; fi
    else
      et1=$(ls "$tdir"/*_trimmed.fq.gz 2>/dev/null | head -1)
      if [ -n "$et1" ] && [ -s "$et1" ] && gzip -t "$et1" 2>/dev/null; then skip_trim=1; fi
    fi
  fi
  if [ "$skip_trim" -eq 1 ]; then
    echo "[trim済] $run : 既存トリミング出力を再利用（trim_galore を再実行しない）"
  elif [ "$layout" = "PE" ] && [ -n "$fq2" ]; then
    if ! run "trim_galore --paired --gzip --cores $THREADS -o '$tdir' '$fq1' '$fq2' > '$tlog' 2>&1"; then
      echo "[fail] $run : トリミング失敗（$tlog 参照）"; n_fail=$((n_fail+1)); continue
    fi
  else
    if ! run "trim_galore --gzip --cores $THREADS -o '$tdir' '$fq1' > '$tlog' 2>&1"; then
      echo "[fail] $run : トリミング失敗（$tlog 参照）"; n_fail=$((n_fail+1)); continue
    fi
  fi

  # トリミング出力を実際に検出（命名差異に頑健。dry-run では予測名を表示）
  if [ "$DRY_RUN" -eq 1 ]; then
    if [ "$layout" = "PE" ] && [ -n "$fq2" ]; then
      t1="${tdir}/$(basename "${fq1}" | sed 's/\.\(fastq\|fq\)\.gz$//')_val_1.fq.gz"
      t2="${tdir}/$(basename "${fq2}" | sed 's/\.\(fastq\|fq\)\.gz$//')_val_2.fq.gz"
    else
      t1="${tdir}/$(basename "${fq1}" | sed 's/\.\(fastq\|fq\)\.gz$//')_trimmed.fq.gz"; t2=""
    fi
  else
    if [ "$layout" = "PE" ] && [ -n "$fq2" ]; then
      t1=$(ls "$tdir"/*_val_1.fq.gz 2>/dev/null | head -1)
      t2=$(ls "$tdir"/*_val_2.fq.gz 2>/dev/null | head -1)
    else
      t1=$(ls "$tdir"/*_trimmed.fq.gz 2>/dev/null | head -1); t2=""
    fi
    if [ -z "$t1" ] || [ ! -s "$t1" ]; then
      echo "[fail] $run : トリミング出力が見つからない（$tlog 参照）"; n_fail=$((n_fail+1)); continue
    fi
  fi

  # 2) BWA-MEM → sort（.tmp へ出力し、完全性確認後に本名へ mv：アトミック=レジューム安全）
  tmpbam="${bam}.tmp"
  if [ "$layout" = "PE" ] && [ -n "$fq2" ]; then
    ok=1; run "bwa mem -t $THREADS -R '$rg' '$idx' '$t1' '$t2' 2> '$blog' | samtools sort -@ $THREADS -o '$tmpbam' -" || ok=0
  else
    ok=1; run "bwa mem -t $THREADS -R '$rg' '$idx' '$t1' 2> '$blog' | samtools sort -@ $THREADS -o '$tmpbam' -" || ok=0
  fi
  if [ "$ok" -eq 0 ] || { [ "$DRY_RUN" -eq 0 ] && ! samtools quickcheck "$tmpbam" 2>/dev/null; }; then
    echo "[fail] $run : マッピング失敗/不完全（$blog 参照）"; rm -f "$tmpbam"; n_fail=$((n_fail+1)); continue
  fi
  run "mv -f '$tmpbam' '$bam'"

  # 2.5) blacklist 除去（任意。bedtools で重複アラインメントを削除）
  bl="$(bl_for "$asm")"
  if [ -n "$bl" ]; then
    if [ ! -s "$bl" ]; then
      echo "[warn] $run : blacklist BED が見つからない: $bl（スキップ）"
    elif command -v bedtools >/dev/null 2>&1; then
      if run "bedtools intersect -v -abam '$bam' -b '$bl' > '${bam}.bl' 2>>'$blog'" && [ "$DRY_RUN" -eq 1 -o -s "${bam}.bl" ]; then
        run "mv -f '${bam}.bl' '$bam'"
      else
        echo "[warn] $run : blacklist 除去に失敗（$blog 参照）"; rm -f "${bam}.bl"
      fi
    else
      echo "[warn] $run : bedtools が無いため blacklist 除去をスキップ（train_models 側 --blacklist でも適用可）"
    fi
  fi

  # 3) index / flagstat
  run "samtools index '$bam'"        || { echo "[fail] $run : index 失敗"; n_fail=$((n_fail+1)); continue; }
  run "samtools flagstat '$bam' > '${bam%.bam}.flagstat.txt'" || true

  # 中間ファイル削除（分類済み BAM のみ残す）
  [ "$KEEP_TRIM" -eq 0 ] && run "rm -rf '$tdir'"

  echo "[ok] $run -> $bam"; n_done=$((n_done+1))
done < <(awk -F'\t' '
    function F(k){ return (k in h) ? $(h[k]) : "" }
    NR==1{ sub(/\r$/,""); for(i=1;i<=NF;i++) h[$i]=i; next }
    {
      gsub(/\r/,"");
      printf "%s\037%s\037%s\037%s\037%s\037%s\n", \
        F("run_accession"), F("model"), F("assembly"), \
        F("layout"), F("fastq_1"), F("fastq_2")
    }' "$SAMPLESHEET")

echo
echo "完了。処理=$n_done, スキップ=$n_skip, 失敗=$n_fail"
echo "アライメント: $ALNDIR/<model>/<run>.sorted.bam"
[ "$n_fail" -gt 0 ] && exit 1 || exit 0
