#!/usr/bin/env bash
#
# sync_fastq.sh
# アライメント用サーバとの間で rsync 転送を行う。
#   push (既定): FASTQ・samplesheet・スクリプトをアライメントサーバへ送る
#   pull       : サーバ上の分類済み BAM (results/alignments) を回収する
#
# 使い方:
#   REMOTE=ubuntu@172.18.88.64:/home/data/endo/gpf/cleavage
#   REMOTE=user@align-server:/home/takaho/CleavageAutoencoder ./sync_fastq.sh push
#   ./sync_fastq.sh push user@align-server:/home/takaho/CleavageAutoencoder
#   ./sync_fastq.sh pull user@align-server:/home/takaho/CleavageAutoencoder
#   ./sync_fastq.sh push <REMOTE> --dry-run
#
# ・push 後にサーバ側で ./run_pipeline.sh を実行し、その後 pull で BAM を回収する想定。
# ・rsync -P で再開可能。--dry-run で転送内容の確認のみ。
#
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$SCRIPT_DIR"

MODE="push"
REMOTE="${REMOTE:-}"
RSYNC_DRY=""

for a in "$@"; do
  case "$a" in
    push|pull) MODE="$a" ;;
    --dry-run) RSYNC_DRY="-n" ;;
    *://*|*@*:*|*:*) REMOTE="$a" ;;
    *) echo "不明な引数: $a" >&2; exit 2 ;;
  esac
done

[ -n "$REMOTE" ] || { echo "転送先を REMOTE 環境変数か引数で指定してください (例: user@host:/path)" >&2; exit 1; }
command -v rsync >/dev/null || { echo "rsync が必要です" >&2; exit 1; }

RSYNC="rsync -avhP $RSYNC_DRY"

case "$MODE" in
  push)
    echo "=== PUSH -> $REMOTE ==="
    # 転送先ディレクトリ階層を作成
    host="${REMOTE%%:*}"; rpath="${REMOTE#*:}"
    if [ -z "$RSYNC_DRY" ]; then
      ssh "$host" "mkdir -p '$rpath/data' '$rpath/results'" || true
    fi
    # FASTQ（data/<ds>/fastq を階層維持で送る）。ローカルに無ければスキップ。
    if ls -d data/*/fastq >/dev/null 2>&1; then
      $RSYNC -R data/*/fastq "$REMOTE/"
    else
      echo "(ローカルに data/*/fastq が無いため fastq 転送はスキップ)"
    fi
    # data: samplesheet + gRNA反映済みtargets + 配列マスタ
    $RSYNC data/samplesheet.tsv data/targets.tsv data/grna_sequences.tsv data/samplesheet_250917.tsv data/targets_250917.tsv "$REMOTE/data/"
    # ルートのスクリプト
    $RSYNC download_data.sh build_samplesheet.py make_samplesheet.py build_targets.py fill_targets_grna.py map_guideseq_targets.py redownload_pe.sh make_pe_circleseq.sh rebuild_circleseq_pe.sh fix_rc_r2.sh run_pipeline.sh train_models.sh run_all.sh run_cluster.sh batch_pca_compare.sh batch_latent.sh batch_latent_cpu.sh run_250917.sh run_parapeak.sh run_batch_nopeak.sh parapeak-0.4.0-py3-none-any.whl README.md "$REMOTE/"
    # 参照(論文・補足表)
    ssh "$host" "mkdir -p '$rpath/references'" 2>/dev/null || true
    $RSYNC references/ "$REMOTE/references/"
    # 修正済み python (特定ファイルのみ; python/ 全体は上書きしない)
    ssh "$host" "mkdir -p '$rpath/python'" 2>/dev/null || true
    $RSYNC python/make_ae_input.py python/train_ae.py python/concat_ae_input.py python/diagnose_pairs.py python/split_concat_pe.py python/cluster_ontarget.py python/summarize_clusters.py python/pca_compare.py python/filter_bam_by_ids.py python/parapeak_to_bed.py python/significant_to_xlsx.py python/show_latent.py python/find_ontarget.py "$REMOTE/python/"
    echo "完了。サーバ側で: cd '$rpath' && ./run_pipeline.sh --threads N"
    ;;
  pull)
    echo "=== PULL (BAMのみ) <- $REMOTE ==="
    mkdir -p results/alignments
    # 分類済み BAM / bai / flagstat のみ回収（トリミング等は取得しない）
    $RSYNC --include='*/' \
           --include='*.sorted.bam' --include='*.sorted.bam.bai' --include='*.flagstat.txt' \
           --exclude='*' \
           "$REMOTE/results/alignments/" results/alignments/
    echo "完了。results/alignments/<model>/ に BAM を回収しました。"
    # クラスター解析結果（あれば）も回収
    mkdir -p results/clusters
    $RSYNC --include='*/' \
           --include='*.tsv' --include='*.json' --include='*.png' --include='*.bed' \
           --exclude='*' \
           "$REMOTE/results/clusters/" results/clusters/ 2>/dev/null || true
    echo "クラスター結果（存在時）: results/clusters/<model>/"
    ;;
esac
