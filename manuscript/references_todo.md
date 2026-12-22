# references.bib の残作業

**29件収録。** すべて PDF 実体 / PMC / 出版社ページ / 機関リポジトリで確認した値のみ。
推測で巻号を埋めていない。

## 未確認(1件)
- **Hunter 2007, matplotlib** — 巻 9・頁 90–95 は NumPy 論文の参考文献欄から確認。
  **号(3)と DOI `10.1109/MCSE.2007.55` が未確認**(IEEE のページに到達できず)。

## 未収録(1件)
- **Virtanen et al. 2020, SciPy 1.0**, *Nat Methods* — PubMed が reCAPTCHA を返し取得できず。
  PMC 版か出版社ページの URL をいただければ収録します。

## 引用方針
`WRITING.md` と `citation-style.tex` を参照。`\cite` ではなく `\rc{}` を使い、
`\showcitesfalse` で全引用を落としても本文が成立することを確認できる形にしている。

## statsmodels は使っていない
FDR 補正は parapeak 0.4.0 の自前実装(`parapeak/stats.py:252`、numpy/scipy のみに依存)。
`statsmodels` を import しているのは `circleseq.py` と `mcmc_numba.py` だが、
どちらも現行パイプラインから呼ばれていない旧コード。Methods に statsmodels と
書くと事実と異なるため、実装を特定できる書き方にする。

## 確認で判明した誤り
| 項目 | 誤(記憶) | 正(確認) |
|---|---|---|
| Cas-OFFinder の DOI | `btt764` | `10.1093/bioinformatics/btu048` |
| DISCOVER-seq の DOI | `science.aax9023` | `10.1126/science.aav9023` |
| PMC6182299 | CRISPOR | Canver 2018 のプロトコル論文 |
