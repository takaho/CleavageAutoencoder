#!/usr/bin/env bash
#
# download_data.sh
# CIRCLE-seq / GUIDE-seq の公共シーケンスデータ(FASTQ)を
# ENA(European Nucleotide Archive)から直接ダウンロードする。
#
# ・ENA は SRA と同期しており fastq.gz を直接 HTTPS 取得できる（SRA Toolkit 不要）。
# ・生の bcl は公共DBに登録されないため、取得対象は FASTQ。
# ・macOS 標準 bash 3.2 でも動作（連想配列不使用）。
#
# ★レジューム / 中断耐性:
#   - 各ファイルは <name>.part に落とし、md5 検証に通ったものだけを正式名へ rename。
#   - 転送が途中終了しても、再実行で .part から続きを再開（wget -c / curl -C -）。
#   - 完了済みでも md5 不一致なら破棄して取り直し。失敗はリトライし、件数を集計。
#   - メタデータ TSV も一時ファイル経由で原子的に保存（途中終了で壊れない）。
#
# 使い方:
#   ./download_data.sh                 # 全データセットの取得
#   ./download_data.sh --dry-run       # メタデータ(Run一覧)のみ取得
#   ./download_data.sh guideseq        # 指定データセットのみ (guideseq|circleseq)
#
# 環境変数:
#   DATA_DIR      出力先 (既定: ./data)
#   MAX_RETRIES   1ファイルの最大試行回数 (既定: 4)
#
set -uo pipefail   # -e は付けない（1ファイルの失敗で全体を止めないため）

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${DATA_DIR:-${SCRIPT_DIR}/data}"
MAX_RETRIES="${MAX_RETRIES:-4}"

ENA_API="https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS="run_accession,study_accession,sample_accession,sample_alias,sample_title,library_name,library_strategy,read_count,fastq_md5,fastq_bytes,fastq_ftp,submitted_ftp,submitted_md5"

NAMES="guideseq circleseq"
acc_of() {
  case "$1" in
    guideseq)  echo "SRP050338"  ;; # GUIDE-seq  Tsai 2015 Nat Biotechnol  doi:10.1038/nbt.3117
    circleseq) echo "SRP103697"  ;; # CIRCLE-seq Tsai 2017 Nat Methods     doi:10.1038/nmeth.4278
  esac
}

# ---- 引数 -------------------------------------------------------------------
DRY_RUN=0; SELECT=""
for arg in "$@"; do
  case "$arg" in
    --dry-run) DRY_RUN=1 ;;
    guideseq|circleseq) SELECT="$arg" ;;
    -h|--help) grep '^#' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "不明な引数: $arg" >&2; exit 2 ;;
  esac
done

command -v curl >/dev/null || { echo "curl が必要です" >&2; exit 1; }
HAVE_WGET=0; command -v wget >/dev/null 2>&1 && HAVE_WGET=1

md5_of() {
  if command -v md5sum >/dev/null 2>&1; then md5sum "$1" | awk '{print $1}'
  else md5 -q "$1"; fi
}

# 単一 URL をレジューム付きで取得。DL_RESUME <url> <final> <expected_md5>
DL_RESUME() {
  local url="$1" final="$2" want="$3"
  local part="${final}.part"

  # 既に正式名があり md5 一致ならスキップ
  if [ -s "$final" ]; then
    if [ -z "$want" ] || [ "$(md5_of "$final")" = "$want" ]; then
      echo "     完了済み(スキップ)"; return 0
    fi
    echo "     既存ファイルの md5 不一致 → 削除して取り直し"; rm -f "$final"
  fi

  local attempt=1 rc got
  while [ "$attempt" -le "$MAX_RETRIES" ]; do
    # .part へレジューム取得（中断時は続きから）
    if [ "$HAVE_WGET" -eq 1 ]; then
      if wget -c -q --show-progress -O "$part" "$url"; then rc=0; else rc=$?; fi
    else
      if curl -L -C - --fail --retry 3 -o "$part" "$url"; then rc=0; else rc=$?; fi
    fi

    if [ "$rc" -ne 0 ]; then
      echo "     転送中断 (rc=$rc) — 再試行 ${attempt}/${MAX_RETRIES}（続きから再開）"
      attempt=$((attempt+1)); sleep 3; continue
    fi

    # md5 検証
    if [ -n "$want" ]; then
      got="$(md5_of "$part")"
      if [ "$got" = "$want" ]; then
        mv -f "$part" "$final"; echo "     md5 OK"; return 0
      fi
      echo "     md5 不一致 (期待:$want 取得:$got) → .part 破棄して再取得 ${attempt}/${MAX_RETRIES}"
      rm -f "$part"; attempt=$((attempt+1)); continue
    else
      mv -f "$part" "$final"; echo "     取得完了 (md5情報なし)"; return 0
    fi
  done

  echo "     !! ${MAX_RETRIES} 回試行しても取得失敗: $url" >&2
  return 1
}

# メタデータ TSV を原子的に取得（一時ファイル→rename、リトライ付き）
fetch_meta() {  # fetch_meta <accession> <out_tsv>
  local acc="$1" out="$2" tmp="$2.part" a=1
  while [ "$a" -le "$MAX_RETRIES" ]; do
    if curl -sSL --fail --get "$ENA_API" \
        --data-urlencode "accession=${acc}" \
        --data-urlencode "result=read_run" \
        --data-urlencode "fields=${FIELDS}" \
        --data-urlencode "format=tsv" \
        -o "$tmp" && [ -s "$tmp" ]; then
      mv -f "$tmp" "$out"; return 0
    fi
    echo "  メタデータ取得失敗 — 再試行 ${a}/${MAX_RETRIES}" >&2
    rm -f "$tmp"; a=$((a+1)); sleep 3
  done
  return 1
}

# ---- メイン -----------------------------------------------------------------
mkdir -p "$DATA_DIR"
echo "出力先: $DATA_DIR"
[ "$DRY_RUN" -eq 1 ] && echo "(dry-run: メタデータのみ取得)"

total_fail=0
for name in $NAMES; do
  [ -n "$SELECT" ] && [ "$name" != "$SELECT" ] && continue
  acc="$(acc_of "$name")"
  outdir="${DATA_DIR}/${name}"; mkdir -p "$outdir/fastq"
  meta="${outdir}/${name}_${acc}_runs.tsv"

  echo
  echo "==== ${name}  (${acc}) ===================================="
  echo "メタデータ取得: $meta"
  if ! fetch_meta "$acc" "$meta"; then
    echo "  [error] メタデータを取得できませんでした。ネットワークを確認してください。" >&2
    total_fail=$((total_fail+1)); continue
  fi
  nruns=$(( $(wc -l < "$meta") - 1 ))
  echo "Run 数: ${nruns}"
  [ "$DRY_RUN" -eq 1 ] && continue

  # TSV解析は awk で行う（bashのIFS分割は空フィールドを詰めるため使わない）。
  # 各行を run<US>fastq_ftp<US>fastq_md5 に整形。fastq_ftp が空なら submitted_ftp へフォールバック。
  ds_fail=0
  while IFS=$'\037' read -r run ftps md5s; do
    [ -z "$run" ] && continue
    if [ -z "$ftps" ]; then
      echo "  [$run] ダウンロードURL無し(スキップ)"; continue
    fi
    OLDIFS="$IFS"; IFS=';'; set -f; urls=($ftps); md5arr=($md5s); set +f; IFS="$OLDIFS"
    i=0
    for url in "${urls[@]}"; do
      [ "${url#http}" = "$url" ] && url="https://${url}"
      fn="${outdir}/fastq/$(basename "$url")"
      echo "  [$run] $(basename "$url")"
      if ! DL_RESUME "$url" "$fn" "${md5arr[$i]:-}"; then
        ds_fail=$((ds_fail+1))
      fi
      i=$((i+1))
    done
  done < <(awk -F'\t' '
      NR==1{ sub(/\r$/,""); for(i=1;i<=NF;i++) h[$i]=i; next }
      {
        gsub(/\r/,"");
        run=$(h["run_accession"]); ftp=$(h["fastq_ftp"]); md5=$(h["fastq_md5"]);
        if(ftp=="" && ("submitted_ftp" in h)){ ftp=$(h["submitted_ftp"]); md5=$(h["submitted_md5"]) }
        printf "%s\037%s\037%s\n", run, ftp, md5
      }' "$meta")

  echo "---- ${name}: 失敗 ${ds_fail} 件 ----"
  total_fail=$((total_fail + ds_fail))
done

echo
if [ "$total_fail" -eq 0 ]; then
  echo "完了（全ファイル取得成功）。"
else
  echo "完了（失敗 ${total_fail} 件）。同じコマンドを再実行すると .part から再開します。"
  exit 1
fi
