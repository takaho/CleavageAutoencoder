# Public-data analysis (manuscript)

再現用の入力と手順。生データは `.gitignore` 済みで、ここにはメタデータとスクリプトのみ置く。

| ファイル | 内容 |
|---|---|
| `guides_tsai.tsv` | Tsai 2015/2017 で使われた 11 本の gRNA スペーサー |
| `ontarget_sites_tsai.tsv` | 上記を hg38 全走査して得た on-target 座標。11 本とも**ゲノム内で一意かつ NGG PAM** |
| `guideseq_assignment.tsv` | GUIDE-seq 38 run がどの gRNA を使ったかを、on-target シグナルから推定した結果 |
| `fetch_sra.sh` | SRA からの取得: `prefetch` + `fasterq-dump`(**ユーザーのターミナルで実行**) |
| `sra_urls.sh` | ENA Portal API でアクセッション→FASTQ 直リンク/MD5 を引く(同上) |
| `run_public.sh` | 共通モデル解析の実行(train→cluster→parapeak→report) |

## GUIDE-seq の gRNA 推定

SRA のメタデータに gRNA が記載されていないため、11 箇所の on-target 座標における
リード数から使用 gRNA を逆推定した。38 run すべてに割り当てがつき、最良/次点の比は
EMX1 で 18,047 倍、RNF2 で 15,744 倍と明確に分離する。VEGFA site1 と site3 は
chr6 上で 174 bp しか離れておらず、一部の run では比が 1.4 倍程度にとどまる。

## EMX1 パイロット

CIRCLE-seq(酵素あり 3 / コントロール 3)と GUIDE-seq 3 を **1 つの共通モデル**
`EMX1_hg38` に入れ、手法をまたいだ潜在空間を得る。

```bash
bash manuscript/analysis/run_public.sh --model EMX1_hg38 \
     --samplesheet data/samplesheet_pilot_emx1.tsv \
     --targets     data/targets_pilot_emx1.tsv \
     --outdir      out_pilot
```

`targets_*.tsv` の `role`(target/control)、`enzyme`、`pam`、`pam_side` 列により、
1 つのモデルに CIRCLE-seq と GUIDE-seq、SpCas9 と Cas12a(TTTV, 5prime)を混在できる。


## FASTQ の取得

`fasterq-dump` は変換中に **最終 FASTQ の 7〜10 倍**の一時領域を使う。既定の `$TMPDIR`
(多くは `/tmp`)が小さいと途中で落ちるため、`--temp` で大きいディスクを明示する。

```bash
# まず所要容量だけ見積もる
bash manuscript/analysis/fetch_sra.sh --out /Volumes/Analysis/public/Fastq \
     --temp /Volumes/Analysis/tmp --dry-run \
     SRR30589043 SRR27922569 SRR27922570 SRR27922571 SRR27922572

# 本実行(中断しても再開できる。既存 FASTQ の run は飛ばす)
bash manuscript/analysis/fetch_sra.sh --out /Volumes/Analysis/public/Fastq \
     --temp /Volumes/Analysis/tmp --threads 16 \
     SRR30589043 SRR27922569 SRR27922570 SRR27922571 SRR27922572
```

- `prefetch` は中断しても再開できるが、`fasterq-dump` はやり直しになる
- `pigz` があれば自動で使う(`gzip` より大幅に速い)
- sra-tools: `conda install -c bioconda sra-tools` または `brew install sratoolkit`

サンプル(SRS)やスタディ(SRP/PRJNA)から run を展開するには:

```bash
bash manuscript/analysis/sra_urls.sh SRS22584167        # 配下の run 一覧とサイズ
bash manuscript/analysis/sra_urls.sh --md5 SRR27922569  # md5sum -c 用のチェックリスト
```
