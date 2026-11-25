---
name: fastq-mapping-pipeline
description: Interactive NGS mapping pipeline from a FASTQ directory to analysis-ready sorted BAMs. QC with trim_galore, alignment with bowtie2 or bwa (auto-installed via bioconda when missing), and the reference genome FASTA + GTF downloaded by genome name (hg38, mm10, GRCh38, ...) or by URL. Use when the user wants to map/align FASTQ reads, build or run a read-mapping / alignment pipeline, or process sequencing reads against a reference genome. Collects FASTQ dir, genome, reference dir and output dir interactively and reports progress.
---

# FASTQ mapping pipeline (interactive)

Turn a directory of FASTQ files into analysis-ready, coordinate-sorted BAMs:
**trim_galore (QC) → bowtie2 / bwa (alignment) → samtools sort/index (+ optional featureCounts)**.
Missing tools are installed on demand; the reference genome FASTA and GTF are fetched by **name or URL**.

このスキルは FASTQ ディレクトリを解析可能な BAM に変換します（QC=trim_galore、アライメント=bowtie2/bwa、必要なツールは自動導入、参照ゲノムは名前または URL から取得）。

## When to use
Mapping/aligning raw reads, standing up a reusable alignment pipeline, or preparing BAMs for downstream analysis (peak calling, counts, the cleavage-autoencoder off-target pipeline, etc.).

## Interactive flow — ALWAYS confirm settings before running
Ask for these **one at a time**, show a sensible default, and accept the default on empty input. 日本語でも英語でも対応する。

1. **FASTQ directory** — folder containing `*.fastq.gz` / `*.fq.gz`. Then detect layout (paired vs single) and show the sample count.
2. **Genome** — either a known **name** (`hg38, hg19, GRCh38, mm10, mm39, GRCm39, rn7, dm6, ce11, danRer11, sacCer3`) **or a URL** to a genome FASTA (`.fa`/`.fa.gz`). Optionally a separate **GTF URL**.
3. **Reference directory** — where genome FASTA, GTF and the aligner index are stored/cached (reused across runs).
4. **Output directory** — where trimmed reads, BAMs, logs and counts go.
5. **Aligner** — `bowtie2` (default) or `bwa` / `bwa-mem2`.
6. **Threads**, and whether to run **featureCounts** (needs a GTF).

Print a summary table of the chosen settings and the detected samples, and **ask for confirmation** before doing any download or alignment.

## Running
Once confirmed, call the engine script (do **not** reimplement it):

```bash
bash .claude/skills/fastq-mapping-pipeline/scripts/run_mapping.sh \
  --fastq-dir  <FASTQ_DIR> \
  --genome     <NAME|URL> \
  [--gtf       <GTF_URL>] \
  --ref-dir    <REF_DIR> \
  --out-dir    <OUT_DIR> \
  --aligner    bowtie2 \
  --threads    8 \
  [--layout auto|pe|se] [--counts] [--yes]
```

- The script resolves a genome **name** to download URLs via `scripts/genome_urls.tsv` (UCSC FASTA + Ensembl GTF); a **URL** is downloaded directly.
- Tools are installed into a conda/mamba env (`ngsmap`) from **bioconda** when missing. If no conda/mamba is present, tell the user to install miniforge/mamba and stop — do not silently skip alignment.
- The index is built once and cached next to the FASTA.
- It is **idempotent**: existing valid BAMs, indices and downloads are skipped, so a re-run resumes.

## Reporting progress (important)
Relay the script's progress to the user as it runs — per sample `[$i/$N] step … done (elapsed)`, and at the end the `ok / failed` summary and the path to `run_manifest.tsv`. If `--yes` is not passed, pause for confirmation before large (>~1 GB) downloads. Never delete the user's data; write only under the reference and output directories.

## Outputs
```
<OUT_DIR>/trim/      trimmed FASTQ (trim_galore)
<OUT_DIR>/bam/       <sample>.sorted.bam (+ .bai)
<OUT_DIR>/logs/      per-sample trim/align/flagstat logs
<OUT_DIR>/counts/    counts.txt (if --counts and a GTF were given)
<OUT_DIR>/run_manifest.tsv   sample, layout, bam, reads_mapped, status
```

## Notes
- FASTQ pairing recognizes `_R1_001/_R2_001`, `_R1/_R2`, `_1/_2`.
- For a genome name not in `genome_urls.tsv`, ask the user for a FASTA (and GTF) URL, or add a row to the TSV.
- Keep a dedicated reference directory so genomes/indices are downloaded only once and shared across projects.
