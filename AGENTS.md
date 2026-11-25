# AGENTS.md

This repository includes a portable, interactive **NGS read-mapping pipeline**
(FASTQ → QC with trim_galore → alignment with bowtie2/bwa → analysis-ready BAM),
with the reference genome FASTA + GTF downloaded by name or URL.

## For coding agents (Codex, OpenCode, Antigravity, Claude Code)
When the user asks to map/align FASTQ reads or to run "the mapping pipeline":

1. Read and follow **`agent_pipeline/PIPELINE_PROMPT.md`** (bilingual EN/日本語).
2. Collect settings interactively (FASTQ dir, genome name/URL, reference dir, output dir, aligner, threads).
3. Run the engine, do not reimplement it:
   `bash .claude/skills/fastq-mapping-pipeline/scripts/run_mapping.sh --help`
4. Report progress per sample and finish with `run_manifest.tsv`.

Claude Code additionally auto-discovers this as a skill at
`.claude/skills/fastq-mapping-pipeline/SKILL.md`.

Usage per agent: **`agent_pipeline/USING_SKILL.md`**.
