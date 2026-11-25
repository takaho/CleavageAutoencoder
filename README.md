> **English** · [日本語](README.ja.md) · **🌐 [Web site](https://takaho.github.io/CleavageAutoencoder/)**

# CleavageAutoencoder

Unsupervised, **signature-based detection of genome-editing off-targets**, with a portable
**FASTQ → BAM mapping pipeline** that any coding agent can drive.

An autoencoder learns the cleavage signature from read-pair distance patterns — independent of
gRNA similarity, assay (CIRCLE-seq / GUIDE-seq) and enzyme (SpCas9 / Cas12a / …) — and genomic
regions are classified by clustering in the learned latent space, then confirmed statistically.

📖 **Full overview and quickstart: https://takaho.github.io/CleavageAutoencoder/**

---

## Two things in this repository

1. **The off-target detection method** — data acquisition, preprocessing, autoencoder training and
   latent-space clustering (the original project; see the detailed Japanese guide in
   [README.ja.md](README.ja.md)).
2. **A reusable FASTQ mapping pipeline for coding agents** — interactive QC + alignment that prepares
   analysis-ready BAMs for the method above, or for any downstream analysis.

---

## FASTQ mapping pipeline (for Claude Code / Codex / Antigravity / OpenCode)

Point an agent at a directory of FASTQ files; it configures the run interactively and produces
coordinate-sorted, indexed BAMs.

- **QC** with `trim_galore`, **alignment** with `bowtie2` or `bwa` (auto-installed via bioconda when missing)
- Reference genome **FASTA + GTF downloaded by name** (`hg38`, `mm10`, `GRCh38`, …) **or by URL**
- FASTQ dir, genome, reference dir and output dir configured **interactively**, with progress reporting
- **Idempotent / resumable** — completed work is detected and skipped

### Direct use

```bash
bash .claude/skills/fastq-mapping-pipeline/scripts/run_mapping.sh \
  --fastq-dir ./fastq --genome hg38 \
  --ref-dir ./refs --out-dir ./mapping_out \
  --aligner bowtie2 --threads 8 --yes
```

### With an agent

```text
# Claude Code (auto-discovered skill)
> map the fastq files in ./fastq to hg38

# Codex / OpenCode / Antigravity
> Follow agent_pipeline/PIPELINE_PROMPT.md to map ./fastq against GRCh38 with bwa, 8 threads.
```

| File | Purpose |
|---|---|
| `.claude/skills/fastq-mapping-pipeline/SKILL.md` | Claude Code skill (auto-discovered) |
| `.claude/skills/fastq-mapping-pipeline/scripts/run_mapping.sh` | Engine: QC → align → sorted BAM (+ optional counts) |
| `.claude/skills/fastq-mapping-pipeline/scripts/genome_urls.tsv` | Genome name → UCSC FASTA + Ensembl GTF |
| `agent_pipeline/PIPELINE_PROMPT.md` | Bilingual (EN / 日本語) prompt for all four agents |
| `agent_pipeline/USING_SKILL.md` | Per-agent usage guide |
| `AGENTS.md` | Entry point for Codex / OpenCode / Antigravity |

---

## The cleavage autoencoder method (summary)

1. **Acquire & preprocess** public FASTQ (CIRCLE-seq / GUIDE-seq) → Trim Galore → BWA-MEM, keeping
   BAMs classified per **enzyme × assembly = model**.
2. **Vectorize** the genome in 500 bp windows (250 bp slide) into 503-dimension feature vectors
   (two read-pair distance histograms + GC% + a soft gRNA-similarity score).
3. **Train** a symmetric autoencoder (16-D latent code) to reconstruct the vectors — fully unsupervised.
4. **Cluster** the latent space (PCA → DBSCAN); the dense on-target cluster is the target cluster. A
   **common series model** stabilizes low-depth experiments.
5. **Confirm** enrichment with `parapeak` (negative-binomial + GC-Z, FDR < 0.01) → BED with statistics.

The data-acquisition, preprocessing and training workflow is documented step by step in
**[README.ja.md](README.ja.md)** (Japanese).

## Open-source tools (PyPI)

- **[parapeak](https://pypi.org/project/parapeak/)** — parallel, bias-aware, MACS3-compatible peak calling
  (`pip install parapeak`).
- **[umap-metal](https://pypi.org/project/umap-metal/)** — UMAP accelerated on Apple-Silicon via the Metal
  GPU, ~2.5× faster than umap-learn (`pip install umap-metal`).

## Requirements

- Mapping pipeline: `bash`, `curl`/`wget`, and `conda`/`mamba` (for bioconda auto-install); or
  pre-installed `trim_galore`, `cutadapt`, `samtools` and an aligner on `PATH`.
- Method scripts: `python3` with PyTorch, numpy, pandas, scikit-learn, pysam.

## Author

Takaho A. Endo · Genome & Transcriptome Analysis Unit, RIKEN.
