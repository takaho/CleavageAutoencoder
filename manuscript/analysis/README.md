# Public-data analysis (manuscript)

再現用の入力と手順。生データは `.gitignore` 済みで、ここにはメタデータとスクリプトのみ置く。

| ファイル | 内容 |
|---|---|
| `guides_tsai.tsv` | Tsai 2015/2017 で使われた 11 本の gRNA スペーサー |
| `ontarget_sites_tsai.tsv` | 上記を hg38 全走査して得た on-target 座標。11 本とも**ゲノム内で一意かつ NGG PAM** |
| `guideseq_assignment.tsv` | GUIDE-seq 38 run がどの gRNA を使ったかを、on-target シグナルから推定した結果 |
| `fetch_sra.sh` | SRA からの取得(**ユーザーのターミナルで実行**。Claude の実行環境からは NCBI/ENA に到達できない) |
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
