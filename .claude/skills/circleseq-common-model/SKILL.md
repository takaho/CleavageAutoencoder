---
name: circleseq-common-model
description: Series-level (common-model) CIRCLE-seq / GUIDE-seq off-target analysis - feature extraction from name-sorted BAMs, a shared autoencoder per genome, latent-space clustering, parapeak statistics, and an HTML report with on-target read pileups. Settings (reference dir, genome, blacklist, BAM/output dirs, threads) are collected interactively on the first run, saved, and reused silently afterwards; missing genomes and ENCODE blacklists are downloaded automatically. Runs natively on Linux and macOS; WSL is used only on Windows. Use when the user wants to analyze CIRCLE-seq/GUIDE-seq cleavage data, build or re-run a common autoencoder model across samples, call off-targets, evaluate on-target recovery, or visualize these results.
---

# CIRCLE-seq common-model analysis

Name-sorted BAMs → 503-D cleavage feature vectors → one shared autoencoder per genome →
latent-space clustering → parapeak statistics → HTML report.

複数サンプルで **共通のオートエンコーダ**を学習することで、サンプル間で潜在空間を比較でき、
on-target / off-target の評価を同一座標系で行えます。

## When to use
CIRCLE-seq や GUIDE-seq の切断部位解析、共通モデルの学習・再実行、オフターゲット検出、
on-target 回収率の評価、それらの可視化。

## Platform policy
- **Linux / macOS → always run natively.** Do not create a VM or a container for this.
- **Windows → and only then** delegate to WSL2 (`scripts/run_analysis.sh` does this automatically).
- 既にある conda / venv / システム Python を使う。新しい仮想環境を作らない。
  不足モジュールだけを `pip install` する(`numpy pandas pysam scipy scikit-learn h5py torch matplotlib`)。

## First run — interactive, once only
最初の1回だけ対話で設定を集め、`~/.config/cleavage-autoencoder/config.env` に保存します。
**2回目以降は同じことを聞かないこと。** 設定があれば黙って使います。

```bash
bash .claude/skills/circleseq-common-model/scripts/configure.sh
```

聞く項目(既定値を示し、空入力で既定を採用):
参照ディレクトリ / アセンブリ / BAM ディレクトリ / 出力ディレクトリ /
サンプルシート / ターゲット TSV / スレッド数 / q 値 / クラスタ上限 / on-target 窓 / python

ローカルに無いゲノム FASTA と ENCODE blacklist v2 は `scripts/resources.tsv` の URL から
自動取得し、`.fai` も作成します。プロジェクト固有の上書きは `./.cleavage.conf` に置きます。

- 再設定: `configure.sh --reconfigure`
- 確認のみ: `configure.sh --show`
- 無人実行: `configure.sh --non-interactive`

## Running

```bash
bash .claude/skills/circleseq-common-model/scripts/run_analysis.sh            # 全ステップ
bash .claude/skills/circleseq-common-model/scripts/run_analysis.sh --steps cluster,parapeak,report
bash .claude/skills/circleseq-common-model/scripts/run_analysis.sh --no-control
```

ステップは `stage,train,cluster,parapeak,report`。各ステップは冪等で、既存の出力はスキップします。

## Input files
`samplesheet.tsv` — `run_accession dataset method species assembly enzyme model flag layout fastq_1 fastq_2 sample_title`
`targets.tsv` — `run_accession model protocol sample_title grna pam on_target cas_offinder dsODN notes`

- BAM は **name-sorted (`SO:queryname`)** が前提。既に name-sorted なら再ソートはスキップされる。
- `grna` はスペーサー配列のみ。T7 プロモーター(`CCTCTAATACGACTCACTATAG`, 22nt)と
  scaffold(`GTTTAAGAGCTATGC`, 15nt)を含む 57bp オリゴなら中央 20nt がスペーサー。
- `on_target` は `chr:start-end`。空でもよい(後述の方法で自動同定する)。

## Critical lessons — これを守らないと失敗する

### 1. クラスタリングは必ずサブサンプルする
HDBSCAN は数百万点では実用時間内に終わらない。`--max-cluster-points`(既定 200,000)で
サブサンプルし、残りは最近傍クラスタ重心に割り当てる。さらに:
- `--stability` は既定で **OFF**。ON にすると fraction×反復ぶん全クラスタリングを繰り返す(20回)。
- `silhouette_score` は O(n²) なので `sample_size=20000` で近似する。

症状: `SERIES: reads=2,768,705 ...` の直後で無限に止まる → 上記が効いていない。

### 2. ブラックリストを必ず渡す
`blacklist: (なし)` とログに出ていたら適用されていない。`work/*/\*_params.json` の
`blacklist` フィールドで実際に効いているか確認する。

### 3. on-target は座標で判定する。`site` 列を信用しない
`.significant.bed` の `site` 列は、実行時に on-target 座標が与えられていなければ
**全て `off-target`** になる。検出できていてもラベルが誤るので、必ず:
1. gRNA 配列でゲノムを完全一致走査して切断点を同定(`python/ontarget_pileup.py` の `locate`)
2. その座標 ±`--ot-window`(既定 1000bp)と重なるピークを on-target と判定

on-target 部位は **gRNA 数に比例して配置**する(gRNA 1本につき 1部位)。
スペーサー長が 19/20/22nt と揺れる場合があるので PAM 位置は ±3 まで探索する。

### 4. parapeak の control は scale_factor を確認してから使う
`<run>_run.json` の `statistics.scale_factor` が 5 を超えていたら要注意。
control のライブラリが低複雑度(座標重複や低 MAPQ が多い)だと、薄い control を
10倍に引き伸ばした背景がゲノム全体に敷かれ、**ピークが1本も出なくなる**。

```
treated: 使用 1,470,625   control: 使用 143,257   → scale_factor 10.3 → peaks_called 0
```

その場合は `--no-control` で局所バックグラウンドのみで検定し、NTC は事後フィルタに回す。

### 5. 生カバレッジと parapeak の pileup は一致しない
parapeak は座標重複を除去してから検定する(CIRCLE-seq は PCR 重複が同一座標に積み上がる)。
生カバレッジ 44,000 が独立断片 19 本になることは正常。レポートの f8 は重複除去なし、
f9 は除去後なので、両者を比べるときはこれを明記する。

### 6. Manhattan プロットに `q_z` を使わない
GC 回帰 Z スコア由来の `q_z` は全点 1e-300 に飽和して情報がない。
動的範囲のある負の二項検定 `q_nb` を使う。

## Report
`<OUT_DIR>/report/index.html` と `<OUT_DIR>/report/<model>/`:

| 図 | 内容 |
|---|---|
| f1 | 学習曲線 |
| f2 | 潜在空間(サンプル別、PAM 一致リードを強調) |
| f3 | 再構成誤差(サンプル別 / PAM 近接度別) |
| f4 | gRNA ミスマッチ数分布 |
| f5 | クラスタ重心(サイズ=リード数、on-target を星で表示) |
| f6 | (a) ピークの分類数(全 / off-target / on-target) (b) on-target 検出数 n/N |
| f7 | Manhattan(`q_nb`) |
| f8 | **on-target リードマップ**(gRNA ごと、鎖別カバレッジ、既定 ±10kb、`--flank` で変更) |
| f9 | on-target 検出マトリクス(gRNA × サンプル、-log10 q と fold) |

表: `peak_summary.tsv` `ontarget_peaks.tsv` `ontarget_sites.tsv` `cluster_metrics.tsv`

### peak_summary.tsv の列 — 混同しやすいので必ず区別する
| 列 | 意味 |
|---|---|
| `role` | `target` / `control`。`--controls` のパターンで判定 |
| `peaks` | parapeak が呼んだ全ピーク |
| `q_pass` | そのうち q_nb < 閾値 |
| `on_target_regions` | 有意ピークのうち on-target 座標 ±`--ot-window` と重なる**領域数**。同じピークが複数 gRNA に重なっても 1 |
| `off_target_regions` | 有意ピークのうち on-target から外れる領域数 = off-target 候補 |
| `on_target_detected` | `n/N`。gRNA N 本の on-target 部位のうち有意ピークが得られた箇所数 |
| `cluster_matched` | `.significant.bed` の行数。**統計量ではない** — AE 潜在空間の on-target クラスタ ±1kb と一致したピーク数で、q による足切りを一切しない。クラスタリングが on-target クラスタを割り当てられないと 0 になるので、検出失敗と読んではいけない |

### しきい値
`-q`(既定 0.01)に加えて `--min-pileup` と `--min-fold` を指定できる。
採用した値は HTML 冒頭の「判定基準」欄と f6 のタイトル・凡例に必ず表示される。

実験由来の弱い背景ピークは **`--min-pileup` で落とす**。pileup は重複除去後の
独立断片数なので、PCR 重複では稼げず、本物の切断だけが積み上がる。
`--min-fold` は局所背景との比なので、背景が薄いサンプルで偽陽性が残りやすく、
逆に真の on-target(fold 9.8 など)を取りこぼすことがある。

BINDS122(RHO 12 gRNA、5_S5 が gRNA 無しの対照)での挙動:

| しきい値 | target 4本の検出 | 対照 5_S5 |
|---|---|---|
| q<0.01 のみ | 9/12 | **9/12**(pileup 8, q=1.6e-4 の弱いピークが残る) |
| q<0.01, fold>=10 | 9/12 が3本、**4_S4 は 0/12**(fold 9.8 で脱落) | 0/12 |
| q<0.01, pileup>=10 | **9/12(4本とも)** | **0/12** |

**gRNA を入れていない対照サンプルは必ず `--controls` で指定する。** 指定しないと
「検出できなかった」ように見え、誤解を招く。既定は `*NTC*` `*control*` 等のパターン。

## Sanity checks — 結果を報告する前に必ず見る
- `ot_sites_detected` が 0 なのに f8 にピークが見えている → §3 の注釈バグ
- `peaks` が全サンプル 0 → §4 の scale_factor
- on-target 部位の PAM が NGG でない、または窓内にリードが無い
  → gRNA 設計か酵素条件の問題。**検出失敗として報告せず、事実として提示して確認を求める**
- `filtered_coord_duplicate` が極端に少ない(総リードの 1% 未満)→ 切断シグナルがほぼ無い兆候
- control で `on_target_detected` が 0 でない → キャリーオーバーかインデックスホッピング、
  あるいはその座位が内在的に切断されやすい可能性。q 値の桁を target と並べて提示する
  (弱い有意を「検出」と同列に扱わない)
