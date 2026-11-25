# Using the mapping pipeline with each agent / 各エージェントでの使い方

This repo ships the pipeline in two interchangeable forms:

- **Skill**: `.claude/skills/fastq-mapping-pipeline/SKILL.md` (+ `scripts/`) — auto-discovered by Claude Code.
- **Prompt**: `agent_pipeline/PIPELINE_PROMPT.md` — a portable Markdown prompt for any agent.

Both call the same engine: `.claude/skills/fastq-mapping-pipeline/scripts/run_mapping.sh`.

リポジトリにはパイプラインが 2 形態で入っています（Skill と 可搬プロンプト）。どちらも同じエンジンスクリプトを呼びます。

---

## Claude Code

The skill is auto-detected because it lives under `.claude/skills/`. From the repo root:

```
claude
> map the fastq files in ./fastq to hg38      # the skill triggers; it then asks the remaining settings
# or explicitly:
> /fastq-mapping-pipeline
```

Claude Code reads `SKILL.md`, asks for the FASTQ dir / genome / reference dir / output dir interactively, shows a summary, and runs `run_mapping.sh` with progress. 日本語で「./fastq のリードを hg38 にマッピングして」でも起動します。

(If you keep skills globally, copy the folder to `~/.claude/skills/`.)

## Codex (OpenAI) — `AGENTS.md`

Codex reads `AGENTS.md` at the repo root, which points to the prompt. Then just ask:

```
codex
> Run the NGS mapping pipeline described in agent_pipeline/PIPELINE_PROMPT.md on ./fastq, genome mm10.
```

Or paste the contents of `agent_pipeline/PIPELINE_PROMPT.md` into the session. Codex will collect the settings and run the engine script.

## OpenCode — `AGENTS.md` / prompt

OpenCode also honours `AGENTS.md`. Start it in the repo and reference the prompt:

```
opencode
> Follow agent_pipeline/PIPELINE_PROMPT.md to map ./fastq against GRCh38 with bwa, 8 threads.
```

## Antigravity (Google) — prompt / rules

Add `agent_pipeline/PIPELINE_PROMPT.md` to the workspace (or paste it as a rule / context), then:

```
> Using PIPELINE_PROMPT.md, run the FASTQ mapping pipeline on ./fastq, genome hg38, output ./out.
```

---

## Direct / non-interactive use / 直接実行

Skip the agent entirely and call the engine:

```bash
bash .claude/skills/fastq-mapping-pipeline/scripts/run_mapping.sh \
  --fastq-dir ./fastq --genome hg38 \
  --ref-dir ./refs --out-dir ./mapping_out \
  --aligner bowtie2 --threads 8 --yes
```

Genome by **URL** instead of name:

```bash
bash .claude/skills/fastq-mapping-pipeline/scripts/run_mapping.sh \
  --fastq-dir ./fastq \
  --genome https://hgdownload.soe.ucsc.edu/goldenPath/mm39/bigZips/mm39.fa.gz \
  --gtf    https://ftp.ensembl.org/pub/release-110/gtf/mus_musculus/Mus_musculus.GRCm39.110.gtf.gz \
  --ref-dir ./refs --out-dir ./mapping_out --aligner bwa --threads 8 --counts --yes
```

`--yes` skips the >1 GB download confirmation (use in headless runs). Omit it for interactive confirmation.

## Requirements / 必要環境
- `bash`, `curl` or `wget`, and `conda`/`mamba`/`micromamba` (for auto-install from bioconda).
- No conda? Pre-install `trim_galore cutadapt samtools` and your aligner on `PATH`; the engine then uses them directly.
- Disk: a mammalian genome FASTA + index needs roughly 3–15 GB in the reference directory.

## Troubleshooting / トラブルシュート
- **Unknown genome name** → pass a FASTA URL (and GTF URL), or add a row to `scripts/genome_urls.tsv`.
- **No pairs detected** → check names match `_R1/_R2`, `_1/_2`, or `_R1_001/_R2_001`; force with `--layout se|pe`.
- **Re-running** → safe; existing valid BAMs/indices/downloads are skipped.
- **featureCounts skipped** → provide a GTF (name auto-fills it) and pass `--counts`.
