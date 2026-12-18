#!/usr/bin/env bash
# configure.sh — CIRCLE-seq 共通モデル解析の設定を対話的に作成し、保存する。
#
#   初回   : 足りない項目だけを質問し、ローカルに無いゲノム/ブラックリストは自動取得
#   2回目  : 保存済み設定を読むだけで、同じことを聞かない
#
#   bash configure.sh                 # 足りない項目だけ対話
#   bash configure.sh --show          # 現在の設定を表示して終了
#   bash configure.sh --reconfigure   # 全項目を聞き直す
#   bash configure.sh --non-interactive   # 一切聞かず、既定値と既存設定だけで解決
set -uo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RES="$HERE/resources.tsv"

CONF_HOME="${XDG_CONFIG_HOME:-$HOME/.config}/cleavage-autoencoder"
CONF="$CONF_HOME/config.env"
PROJ_CONF="./.cleavage.conf"          # プロジェクト固有の上書き(あれば優先)

MODE=ask
while [ $# -gt 0 ]; do case "$1" in
  --show) MODE=show;; --reconfigure) MODE=redo;; --non-interactive|-y) MODE=auto;;
  --config) CONF="$2"; shift;;
  -h|--help) sed -n '2,12p' "$0"; exit 0;;
  *) echo "unknown: $1" >&2; exit 2;;
esac; shift; done

mkdir -p "$(dirname "$CONF")" 2>/dev/null || true
[ -f "$CONF" ] && . "$CONF"
[ -f "$PROJ_CONF" ] && . "$PROJ_CONF"

# ───────────────────────── OS 判定 ─────────────────────────
case "$(uname -s)" in
  Linux)  PLATFORM=linux  ;;
  Darwin) PLATFORM=macos  ;;
  MINGW*|MSYS*|CYGWIN*) PLATFORM=windows ;;
  *)      PLATFORM=unknown ;;
esac
if [ "$PLATFORM" = windows ]; then
  if command -v wsl.exe >/dev/null 2>&1; then
    echo "[info] Windows を検出しました。WSL 上で実行してください:" >&2
    echo "       wsl bash $0 $*" >&2
  else
    echo "[warn] Windows を検出しましたが WSL がありません。" >&2
    echo "       WSL2 か Linux/macOS 環境での実行を推奨します。" >&2
  fi
fi

say(){ printf '\033[36m%s\033[0m\n' "$*" >&2; }
warn(){ printf '\033[33m%s\033[0m\n' "$*" >&2; }

# ask VAR "プロンプト" "既定値"
ask(){
  local var="$1" prompt="$2" def="${3:-}" cur ans
  cur="${!var:-}"
  [ -n "$cur" ] && def="$cur"
  if [ "$MODE" = auto ] || { [ -n "$cur" ] && [ "$MODE" != redo ]; }; then
    printf -v "$var" '%s' "$def"; return
  fi
  if [ ! -t 0 ]; then printf -v "$var" '%s' "$def"; return; fi
  read -r -p "$prompt [${def:-未設定}]: " ans </dev/tty
  printf -v "$var" '%s' "${ans:-$def}"
}

if [ "$MODE" = show ]; then
  echo "設定ファイル: $CONF"; [ -f "$CONF" ] && cat "$CONF" || echo "(未作成)"; exit 0
fi

# ───────────────────────── 対話 ─────────────────────────
say "CIRCLE-seq 共通モデル解析の設定 (platform=$PLATFORM)"
ask REF_DIR       "参照データの保存先ディレクトリ"       "$HOME/references"
ask ASSEMBLIES    "使用するアセンブリ(空白区切り)"        "hg38 mm10"
ask BAM_DIR       "BAM があるディレクトリ"                "$PWD/bam"
ask OUT_DIR       "出力ディレクトリ"                      "$PWD/out"
ask SAMPLESHEET   "サンプルシート TSV"                    "data/samplesheet.tsv"
ask TARGETS       "ターゲット TSV (gRNA/on_target)"       "data/targets.tsv"
ask THREADS       "スレッド数"                            "$( (command -v nproc >/dev/null && nproc) || sysctl -n hw.ncpu 2>/dev/null || echo 8)"
ask QVALUE        "parapeak の q 値閾値"                  "0.01"
ask CLUSTER_MAXPTS "クラスタリングのサブサンプル上限"     "200000"
ask FLANK         "on-target 図の前後 bp"                 "10000"
ask PYBIN         "使用する python3"                      "$(command -v python3 || echo python3)"

# ───────────────────────── 取得 ─────────────────────────
url_for(){ awk -F'\t' -v a="$1" -v k="$2" '$1==a && $2==k {print $3; exit}' "$RES"; }

fetch(){  # fetch <url> <dest>
  local url="$1" dst="$2"
  [ -s "$dst" ] && { echo "  [skip] $(basename "$dst") (既存)"; return 0; }
  mkdir -p "$(dirname "$dst")"
  say "  [get ] $(basename "$dst") <- $url"
  if command -v curl >/dev/null 2>&1; then curl -fL --retry 3 -o "$dst.part" "$url"
  elif command -v wget >/dev/null 2>&1; then wget -q -O "$dst.part" "$url"
  else warn "  curl も wget もありません"; return 1; fi
  [ -s "$dst.part" ] || { warn "  取得失敗: $url"; rm -f "$dst.part"; return 1; }
  mv "$dst.part" "$dst"
}

say "参照データを確認します: $REF_DIR"
for A in $ASSEMBLIES; do
  GDIR="$REF_DIR/genomes/$A"; FA="$GDIR/genome.fa"
  if [ ! -s "$FA" ]; then
    U="$(url_for "$A" genome)"
    if [ -z "$U" ]; then
      warn "  $A のゲノム URL が resources.tsv にありません。手動で $FA を配置してください。"
    elif [ "$MODE" != auto ] && [ -t 0 ] && { read -r -p "  $A のゲノム(約1GB)をダウンロードしますか? [Y/n]: " yn </dev/tty; [ "${yn:-Y}" = n ] || [ "${yn:-Y}" = N ]; }; then
      warn "  $A のゲノム取得をスキップしました"
    elif fetch "$U" "$GDIR/$(basename "$U")"; then
      say "  [unzip] $A"
      gunzip -c "$GDIR/$(basename "$U")" > "$FA" && rm -f "$GDIR/$(basename "$U")"
    fi
  else
    echo "  [ok  ] $A genome.fa"
  fi
  if [ -s "$FA" ] && [ ! -s "$FA.fai" ]; then
    say "  [faidx] $A"
    if command -v samtools >/dev/null 2>&1; then samtools faidx "$FA"
    else "$PYBIN" -c "import pysam,sys; pysam.faidx(sys.argv[1])" "$FA" 2>/dev/null \
         || warn "  .fai を作れません (samtools か pysam が必要)"; fi
  fi
  BL="$REF_DIR/blacklist/${A}-blacklist.v2.bed.gz"
  if [ ! -s "$BL" ]; then
    U="$(url_for "$A" blacklist)"
    [ -n "$U" ] && fetch "$U" "$BL" || warn "  $A のブラックリストは未登録です(省略可)"
  else
    echo "  [ok  ] $A blacklist"
  fi
done

# ───────────────────────── 保存 ─────────────────────────
cat > "$CONF" <<CONFEOF
# cleavage-autoencoder 設定 ($(date '+%Y-%m-%d %H:%M:%S'))
# 再設定: bash .claude/skills/circleseq-common-model/scripts/configure.sh --reconfigure
PLATFORM="$PLATFORM"
REF_DIR="$REF_DIR"
ASSEMBLIES="$ASSEMBLIES"
GENOME_DIR="$REF_DIR/genomes"
BLACKLIST_DIR="$REF_DIR/blacklist"
BAM_DIR="$BAM_DIR"
OUT_DIR="$OUT_DIR"
SAMPLESHEET="$SAMPLESHEET"
TARGETS="$TARGETS"
THREADS="$THREADS"
QVALUE="$QVALUE"
CLUSTER_MAXPTS="$CLUSTER_MAXPTS"
FLANK="$FLANK"
PYBIN="$PYBIN"
CONFEOF
say "設定を保存しました: $CONF"
sed -n '3,$p' "$CONF" >&2
