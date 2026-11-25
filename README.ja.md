> [English](README.md) · **日本語** · [Web サイト](https://takaho.github.io/CleavageAutoencoder/)

# CleavageAutoencoder — データ取得 & 前処理パイプライン

CIRCLE-seq / GUIDE-seq の公共 FASTQ を取得 → **別のアライメント用サーバ**へ rsync 転送 →
トリミング(Trim Galore)→ マッピング(BWA-MEM)を行い、**酵素×アセンブリ = モデル**ごとに
分類した BAM のみを残す。

## スクリプト構成

| スクリプト | 実行場所 | 役割 |
|---|---|---|
| `download_data.sh`     | 手元 | ENA から FASTQ を直接取得（SRA Toolkit 不要）→ `data/<ds>/fastq/`。**レジューム対応**（中断後に再実行で続きから） |
| `build_samplesheet.py` | 手元 | Run一覧TSVから酵素・種を**自動判定** → 手修正用 `data/samplesheet.tsv` |
| `sync_fastq.sh`        | 手元 | アライメントサーバへ FASTQ を rsync（push）／BAM を回収（pull） |
| `run_pipeline.sh`      | **アライメントサーバ** | Trim Galore → BWA-MEM → samtools。中間ファイルは削除しBAMのみ残す |

## ワークフロー

```bash
# --- 手元 ---
./download_data.sh                       # ① FASTQ 取得（中断しても再実行で .part から再開）
./build_samplesheet.py                   # ② 酵素/種を自動判定 → data/samplesheet.tsv
#    flag 列が 'ok' 以外の行は species/assembly/enzyme/model を確認・手修正
#    （assembly は hg38|mm10、model = <protocol>_<enzyme>_<assembly> 例:GUIDEseq_SpCas9_hg38）
#    ※ GUIDE-seq と CIRCLE-seq は別モデル（接頭辞で分離し混入しない）

REMOTE=user@align-server:/home/takaho/CleavageAutoencoder
./sync_fastq.sh push "$REMOTE"           # ③ FASTQ+samplesheet+スクリプトを転送

# --- アライメントサーバ ---
cd /home/takaho/CleavageAutoencoder
./run_pipeline.sh --dry-run --threads 32 # コマンド確認
./run_pipeline.sh --threads 32           # ④ トリミング→マッピング→モデル別BAM
#    既定で中間トリミングfastqは削除。残す場合は --keep-trim

# --- 手元 ---
./sync_fastq.sh pull "$REMOTE"           # ⑤ 分類済みBAMのみ回収
```

## 出力（分類済み BAM のみ残る）

```
results/alignments/<model>/<run>.sorted.bam(.bai) + .flagstat.txt
results/logs/<run>.{trim,bwa}.log        # ログは保持（トラブル調査用）
# results/trimmed/<run>/ は BAM 生成後に自動削除（--keep-trim で保持）
```

## 自動判定の実績（初回 87 runs）

- model = `<protocol>_<enzyme>_<assembly>`（例 `GUIDEseq_SpCas9_hg38`, `CIRCLEseq_SpCas9_hg38`, `CIRCLEseq_Control_hg38`）。GUIDE-seq/CIRCLE-seq は別モデルに分離され混入しない
- GUIDE-seq はメタデータに酵素名が無いため既定 `SpCas9` を割当（`flag=review:dataset-default`）→要確認
- 判定ルールは `build_samplesheet.py` 冒頭の正規表現で拡張可能

## 参照インデックス（`run_pipeline.sh` 冒頭で変更可、アライメントサーバ上のパス）

- BWA hg38: `/home/data/references/iGenomes/Homo_sapiens/UCSC/hg38/Sequence/BWAIndex/genome.fa`
- BWA mm10: `/home/data/references/iGenomes/Mus_musculus/UCSC/mm10/Sequence/BWAIndex/genome.fa`
- Bowtie2(参考): `.../hg38/Sequence/Bowtie2Index/genome`, `.../mm10/Sequence/Bowtie2Index/genome`

## 必要ツール
- 手元: `curl`/`wget`, `python3`, `rsync`
- アライメントサーバ: `trim_galore`, `cutadapt`, `bwa`, `samtools`

## データセットと文献

| dataset | 手法 | ENA/SRA | 論文 |
|---|---|---|---|
| guideseq  | GUIDE-seq  | SRP050338 | Tsai SQ et al. *Nat Biotechnol* 33:187-197 (2015). doi:10.1038/nbt.3117 |
| circleseq | CIRCLE-seq | SRP103697 | Tsai SQ et al. *Nat Methods* 14:607-614 (2017). doi:10.1038/nmeth.4278 |

> 注: 生の bcl は公共DBに登録されないため、起点は FASTQ。


## 学習（AEモデルの作成・保存）

BAM を pull した後、モデル群ごとに AE を学習し `models/<model>/` に保存する。

```bash
# 1) per-run の gRNA / on-target / cas-offinder テンプレを生成 → 手入力
./build_targets.py          # data/targets.tsv を生成
#   grna(20nt,PAM無), on_target(chr:start-end), cas_offinder(生成済み出力のpath) を記入
#   control 行は記入不要（AE学習対象外）

# 2) モデル群ごとに学習（make_ae_input → concat → train_ae）
./train_models.sh --dry-run          # コマンド確認
./train_models.sh --epochs 100       # 学習実行
./train_models.sh --model GUIDEseq_SpCas9_hg38   # 個別
#   ・control(*_Control_*) は既定でスキップ（parapeak背景用）。--include-control で含む
#   ・中間は work/<model>/、モデルは models/<model>/model.h5 + manifest.json
#   ・レジューム: 既存の特徴量/モデルは再利用（--force-learn で再学習）
```

保存物: `models/<model>/model.h5`（重み＋アーキ）, `manifest.json`（学習Run一覧・
ハイパラ・入力ハッシュ・日付・環境）, `training_loss.csv`, latent CSV。

追加スクリプト: `build_targets.py`, `python/concat_ae_input.py`（新規）,
`python/train_ae.py`（manifest.json 出力を追加）。
