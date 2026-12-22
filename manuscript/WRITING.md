# 執筆上の規約

## 引用は削除可能に書く

雑誌によっては参考文献数に上限がある。引用を落としても本文が成立するよう、
**手法名・ソフトウェア名を本文に書き、\cite はその後ろに付けるだけ**にする。

| | 書き方 | \cite を消すと |
|---|---|---|
| ○ | `the Benjamini--Hochberg procedure~\rc{benjamini1995fdr}` | the Benjamini--Hochberg procedure |
| ○ | `aligned with Bowtie 2~\rc{langmead2012bowtie2}` | aligned with Bowtie 2 |
| ○ | `peaks were called with parapeak~\rc{...}` | peaks were called with parapeak |
| × | `the procedure of~\cite{benjamini1995fdr}` | the procedure of ← 壊れる |
| × | `\citet{tsai2017circleseq} reported that` | ← 主語が消える |

実装は `citation-style.tex` の `\rc{}` マクロ。`\showcitesfalse` にすると
全ての `\rc` が消えるので、**その状態で通読して文意が保たれるか確認できる**。

```latex
\input{citation-style}
...
Multiple testing was controlled with the Benjamini--Hochberg
procedure~\rc{benjamini1995fdr} at a false discovery rate of 0.01.
```

## バージョンを本文に書く

引用を落とす可能性があるぶん、**ソフトウェア名とバージョンは本文に明記**する。
文献が消えても再現できる状態を保つため。

> Peaks were called with parapeak 0.4.0, which applies the
> Benjamini--Hochberg procedure~\rc{benjamini1995fdr} to the
> negative-binomial P values.

## 自前実装は実装を特定できるように書く

本パイプラインの FDR 補正は parapeak 内の自前実装であり、statsmodels は
使っていない。「どのパッケージに任せたか」で済ませず、**何を実装したか**を
書く。Storey の q 値と BH では結果が変わるため、読者が判別できる必要がある。
