# references.bib の残作業

収録済みはすべて PMC / PubMed / 出版社ページで**実際に確認した**書誌情報のみ。
推測で巻号を埋めていない。以下は未収録または未確認。

## 未確認(bib に note で TODO を記載済み)
| 項目 | 状況 |
|---|---|
| Danecek 2021 SAMtools | DOI `10.1093/gigascience/giab008` は確定。巻号・論文番号が未取得(arXiv 版には記載なし) |
| Cameron 2017 SITE-seq | 巻号頁 `14(6):600-606` と DOI `10.1038/nmeth.4284` は確定。**著者全員の氏名が未取得**(PubMed/Springer とも et al. 表示) |

## 未収録(これから収集)
- Langmead & Salzberg 2012, Bowtie 2, Nat Methods — PMC3322381 は本文のみで書誌ヘッダなし
- Kim et al. 2016, Cpf1 の特異性解析, Nat Biotechnol, `10.1038/nbt.3609` — Nature のページが取得不可
- Kim et al. 2015, Digenome-seq, Nat Methods
- Pedregosa et al. 2011, scikit-learn, JMLR
- Paszke et al. 2019, PyTorch, NeurIPS
- Martin 2011, cutadapt, EMBnet.journal
- Hinton & Salakhutdinov 2006, Reducing the dimensionality of data with neural networks, Science
- Benjamini & Hochberg 1995, FDR, J R Stat Soc B
- Ester et al. 1996, DBSCAN, KDD
- Campello et al. 2013, HDBSCAN(density-based clustering の原著)

## 取得できなかった経路
- `api.crossref.org` — この実行環境では 403(許可ドメイン外)
- `www.nature.com` — WebFetch が client_error を返す
- `pubmed.ncbi.nlm.nih.gov` — ページにより本文が返らないことがある

**有効だった経路**: PMC(`pmc.ncbi.nlm.nih.gov`)、`link.springer.com`、
`joss.theoj.org`、`genomebiology.biomedcentral.com`、Harvard DASH の PDF。
