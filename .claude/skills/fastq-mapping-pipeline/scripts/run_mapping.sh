#!/usr/bin/env bash
# run_mapping.sh - FASTQ -> QC(trim_galore) -> align(bowtie2|bwa) -> sorted BAM (+optional counts)
# Reference genome FASTA + GTF are downloaded by name or URL. Tools are auto-installed when missing.
# Idempotent / resumable: completed outputs are detected and skipped.
#
# This is the non-interactive engine. The interactive wrapper (SKILL.md / PIPELINE_PROMPT.md)
# collects the settings and then calls this script.
#
# Usage:
#   bash run_mapping.sh --fastq-dir DIR --genome NAME|URL [--gtf URL] \
#        --ref-dir DIR --out-dir DIR [--aligner bowtie2|bwa] [--threads N] \
#        [--layout auto|pe|se] [--counts] [--env ENV] [--yes] [--max-download-gb 30]
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
URLS="$SCRIPT_DIR/genome_urls.tsv"

FASTQ_DIR=""; GENOME=""; GTF_URL=""; REF_DIR=""; OUT_DIR=""
ALIGNER="bowtie2"; THREADS="4"; LAYOUT="auto"; DO_COUNTS="0"
ENVNAME="ngsmap"; ASSUME_YES="0"; MAXGB="30"

log(){ printf '\033[36m[%s]\033[0m %s\n' "$(date +%H:%M:%S)" "$*" >&2; }
ok(){  printf '\033[32m[ OK ]\033[0m %s\n' "$*" >&2; }
warn(){ printf '\033[33m[warn]\033[0m %s\n' "$*" >&2; }
die(){ printf '\033[31m[FAIL]\033[0m %s\n' "$*" >&2; exit 1; }

while [ $# -gt 0 ]; do
  case "$1" in
    --fastq-dir) FASTQ_DIR="$2"; shift 2;;
    --genome) GENOME="$2"; shift 2;;
    --gtf) GTF_URL="$2"; shift 2;;
    --ref-dir) REF_DIR="$2"; shift 2;;
    --out-dir) OUT_DIR="$2"; shift 2;;
    --aligner) ALIGNER="$2"; shift 2;;
    --threads) THREADS="$2"; shift 2;;
    --layout) LAYOUT="$2"; shift 2;;
    --counts) DO_COUNTS="1"; shift;;
    --env) ENVNAME="$2"; shift 2;;
    --yes) ASSUME_YES="1"; shift;;
    --max-download-gb) MAXGB="$2"; shift 2;;
    -h|--help) sed -n '2,16p' "$0"; exit 0;;
    *) die "unknown option: $1";;
  esac
done

[ -n "$FASTQ_DIR" ] || die "--fastq-dir required"
[ -n "$GENOME" ]    || die "--genome required (name or URL)"
[ -n "$REF_DIR" ]   || die "--ref-dir required"
[ -n "$OUT_DIR" ]   || die "--out-dir required"
[ -d "$FASTQ_DIR" ] || die "fastq dir not found: $FASTQ_DIR"
case "$ALIGNER" in bowtie2|bwa|bwa-mem2) ;; *) die "aligner must be bowtie2|bwa|bwa-mem2";; esac

mkdir -p "$REF_DIR" "$OUT_DIR"/{trim,bam,logs,counts}
MANIFEST="$OUT_DIR/run_manifest.tsv"

# ---------- 1. tool provisioning ----------
have(){ command -v "$1" >/dev/null 2>&1; }
CONDA=""; for c in mamba micromamba conda; do have "$c" && { CONDA="$c"; break; }; done
RUN=""                       # prefix to run tools inside the env, if we created one
ensure_tools(){
  local need=(trim_galore cutadapt samtools "$ALIGNER")
  [ "$DO_COUNTS" = "1" ] && need+=(featureCounts)
  local missing=(); for t in "${need[@]}"; do have "$t" || missing+=("$t"); done
  if [ ${#missing[@]} -eq 0 ]; then ok "all tools present on PATH"; return 0; fi
  warn "missing tools: ${missing[*]}"
  if [ -n "$CONDA" ]; then
    log "installing via $CONDA (bioconda) into env '$ENVNAME' ..."
    local pkgs=(trim-galore cutadapt samtools)
    case "$ALIGNER" in bowtie2) pkgs+=(bowtie2);; bwa) pkgs+=(bwa);; bwa-mem2) pkgs+=(bwa-mem2);; esac
    [ "$DO_COUNTS" = "1" ] && pkgs+=(subread)
    if "$CONDA" env list 2>/dev/null | grep -q "^$ENVNAME[[:space:]]"; then :; else
      "$CONDA" create -y -n "$ENVNAME" -c conda-forge -c bioconda "${pkgs[@]}" \
        || "$CONDA" install -y -n "$ENVNAME" -c conda-forge -c bioconda "${pkgs[@]}" \
        || die "conda install failed"
    fi
    # resolve a run prefix for this env
    local base; base="$("$CONDA" info --base 2>/dev/null)"
    if [ -x "$base/envs/$ENVNAME/bin/samtools" ]; then
      RUN="$base/envs/$ENVNAME/bin/"; export PATH="$base/envs/$ENVNAME/bin:$PATH"
    fi
  else
    warn "no conda/mamba found; trying pip for cutadapt & multiqc (aligners still required)"
    pip install --quiet cutadapt 2>/dev/null || true
    die "please install ${missing[*]} (recommended: install miniforge/mamba, then re-run)"
  fi
  local still=(); for t in "${need[@]}"; do have "$t" || still+=("$t"); done
  [ ${#still[@]} -eq 0 ] && ok "tools ready" || die "still missing after install: ${still[*]}"
}
ensure_tools

# ---------- 2. genome + annotation ----------
resolve_url(){ # $1 genome name -> prints "fasta<TAB>gtf" or empty
  awk -F'\t' -v g="$1" '!/^#/ && $1==g {print $2"\t"$3; found=1} END{if(!found)exit 1}' "$URLS" 2>/dev/null
}
dl(){ # url dest
  local url="$1" dest="$2"
  [ -s "$dest" ] && { ok "exists: $(basename "$dest")"; return 0; }
  log "download: $url"
  if have curl; then curl -fL --retry 3 -o "$dest.part" "$url" || return 1
  elif have wget; then wget -q -O "$dest.part" "$url" || return 1
  else die "need curl or wget"; fi
  mv "$dest.part" "$dest"; ok "saved: $(basename "$dest")"
}
decompress(){ local gz="$1" out="${1%.gz}"; [ -s "$out" ] && return 0; log "gunzip $(basename "$gz")"; gunzip -kf "$gz"; }

GNAME="$GENOME"; FA_URL=""; 
if [[ "$GENOME" == http*://* ]]; then
  FA_URL="$GENOME"; GNAME="$(basename "${GENOME%%\?*}")"; GNAME="${GNAME%.gz}"; GNAME="${GNAME%.fa}"; GNAME="${GNAME%.fasta}"
  [ -n "$GNAME" ] || GNAME="custom"
else
  pair="$(resolve_url "$GENOME")" || die "unknown genome name '$GENOME'. Known: $(awk -F'\t' '!/^#/{printf "%s ",$1}' "$URLS"). Or pass a FASTA URL."
  FA_URL="$(printf '%s' "$pair" | cut -f1)"; [ -z "$GTF_URL" ] && GTF_URL="$(printf '%s' "$pair" | cut -f2)"
fi
GDIR="$REF_DIR/$GNAME"; mkdir -p "$GDIR"
FA_GZ="$GDIR/${GNAME}.fa.gz"; FA="$GDIR/${GNAME}.fa"
if [ ! -s "$FA" ]; then
  dl "$FA_URL" "$FA_GZ" || die "genome download failed"
  decompress "$FA_GZ"
fi
GTF="$GDIR/${GNAME}.gtf"
if [ -n "$GTF_URL" ] && [ ! -s "$GTF" ]; then
  dl "$GTF_URL" "$GTF.gz" && decompress "$GTF.gz" || warn "GTF download failed (continuing without counts)"
fi
ok "reference: $FA"

# ---------- 3. index ----------
IDX="$GDIR/index_${ALIGNER}"; mkdir -p "$IDX"
build_index(){
  case "$ALIGNER" in
    bowtie2)
      [ -s "$IDX/${GNAME}.1.bt2" ] || { log "bowtie2-build ..."; bowtie2-build --threads "$THREADS" "$FA" "$IDX/$GNAME" >/dev/null || die "bowtie2-build failed"; }
      IDX_PREFIX="$IDX/$GNAME";;
    bwa)
      [ -s "$FA.bwt" ] || { log "bwa index ..."; bwa index "$FA" || die "bwa index failed"; }
      IDX_PREFIX="$FA";;
    bwa-mem2)
      [ -s "$FA.bwt.2bit.64" ] || { log "bwa-mem2 index ..."; bwa-mem2 index "$FA" || die "bwa-mem2 index failed"; }
      IDX_PREFIX="$FA";;
  esac
}
build_index; ok "index ready ($ALIGNER)"

# ---------- 4. discover FASTQ pairs ----------
declare -A R1 R2; SAMPLES=()
shopt -s nullglob
for f in "$FASTQ_DIR"/*.fastq.gz "$FASTQ_DIR"/*.fq.gz "$FASTQ_DIR"/*.fastq "$FASTQ_DIR"/*.fq; do
  b="$(basename "$f")"
  if   [[ "$b" =~ (_R1_|_R1\.|_1\.|_1_) ]]; then s="$(echo "$b" | sed -E 's/(_R1_[0-9]+)?(_R1|_1)?\.(fastq|fq)(\.gz)?$//; s/_R1_[0-9]+.*$//; s/(_R1|_1)$//')"; R1["$s"]="$f"
  elif [[ "$b" =~ (_R2_|_R2\.|_2\.|_2_) ]]; then s="$(echo "$b" | sed -E 's/(_R2_[0-9]+)?(_R2|_2)?\.(fastq|fq)(\.gz)?$//; s/_R2_[0-9]+.*$//; s/(_R2|_2)$//')"; R2["$s"]="$f"
  else s="$(echo "$b" | sed -E 's/\.(fastq|fq)(\.gz)?$//')"; R1["$s"]="$f"; fi
done
for s in "${!R1[@]}"; do SAMPLES+=("$s"); done
IFS=$'\n' SAMPLES=($(printf '%s\n' "${SAMPLES[@]}" | sort -u)); unset IFS
[ ${#SAMPLES[@]} -gt 0 ] || die "no FASTQ found in $FASTQ_DIR"
log "samples detected: ${#SAMPLES[@]}"

echo -e "sample\tlayout\tbam\treads_mapped\tstatus" > "$MANIFEST"

# ---------- 5. per-sample QC + align ----------
align_cmd(){ # prefix r1 [r2]
  local pfx="$1" r1="$2" r2="${3:-}"
  case "$ALIGNER" in
    bowtie2) if [ -n "$r2" ]; then bowtie2 -p "$THREADS" -x "$IDX_PREFIX" -1 "$r1" -2 "$r2";
             else bowtie2 -p "$THREADS" -x "$IDX_PREFIX" -U "$r1"; fi;;
    bwa)     bwa mem -t "$THREADS" "$IDX_PREFIX" "$r1" ${r2:+$r2};;
    bwa-mem2) bwa-mem2 mem -t "$THREADS" "$IDX_PREFIX" "$r1" ${r2:+$r2};;
  esac
}
i=0; N=${#SAMPLES[@]}; made=0; failed=0
for s in "${SAMPLES[@]}"; do
  i=$((i+1)); r1="${R1[$s]}"; r2="${R2[$s]:-}"
  lay="SE"; [ -n "$r2" ] && lay="PE"
  [ "$LAYOUT" = "pe" ] && { [ -n "$r2" ] || { warn "[$i/$N] $s: --layout pe but no R2; skip"; continue; }; }
  [ "$LAYOUT" = "se" ] && r2=""
  bam="$OUT_DIR/bam/${s}.sorted.bam"
  printf '\033[35m==== [%d/%d] %s (%s) ====\033[0m\n' "$i" "$N" "$s" "$lay" >&2
  if [ -s "$bam" ] && [ -s "$bam.bai" ]; then ok "[$i/$N] $s: BAM exists, skip"; 
    mapped=$(samtools flagstat "$bam" 2>/dev/null | awk '/mapped \(/{print $1; exit}')
    echo -e "$s\t$lay\t$bam\t${mapped:-NA}\tskipped" >> "$MANIFEST"; made=$((made+1)); continue; fi
  # --- trim_galore ---
  td="$OUT_DIR/trim"; t0=$(date +%s)
  log "[$i/$N] $s: trim_galore ($lay) ..."
  if [ "$lay" = "PE" ]; then
    tv1="$td/$(basename "${r1%.gz}" | sed -E 's/\.(fastq|fq)$//')_val_1.fq.gz"
    if [ ! -s "$tv1" ]; then trim_galore --paired --gzip --cores "$THREADS" -o "$td" "$r1" "$r2" >"$OUT_DIR/logs/${s}.trim.log" 2>&1 || { warn "$s trim failed"; echo -e "$s\t$lay\t-\t-\ttrim_failed">>"$MANIFEST"; failed=$((failed+1)); continue; }; fi
    g1=$(ls "$td"/*_val_1.fq.gz 2>/dev/null | grep -F "$(basename "${r1%%.*}")" | head -1)
    g2=$(ls "$td"/*_val_2.fq.gz 2>/dev/null | grep -F "$(basename "${r2%%.*}")" | head -1)
    in1="$g1"; in2="$g2"
  else
    if ! ls "$td"/$(basename "${r1%%.*}")*_trimmed.fq.gz >/dev/null 2>&1; then trim_galore --gzip --cores "$THREADS" -o "$td" "$r1" >"$OUT_DIR/logs/${s}.trim.log" 2>&1 || { warn "$s trim failed"; echo -e "$s\t$lay\t-\t-\ttrim_failed">>"$MANIFEST"; failed=$((failed+1)); continue; }; fi
    in1=$(ls "$td"/$(basename "${r1%%.*}")*_trimmed.fq.gz 2>/dev/null | head -1); in2=""
  fi
  ok "[$i/$N] $s: trimmed ($(( $(date +%s)-t0 ))s)"
  # --- align + sort ---
  t0=$(date +%s); log "[$i/$N] $s: align with $ALIGNER + sort ..."
  if align_cmd "$IDX_PREFIX" "$in1" "$in2" 2>"$OUT_DIR/logs/${s}.align.log" | samtools sort -@ "$THREADS" -o "$bam.tmp" - 2>>"$OUT_DIR/logs/${s}.align.log"; then
    mv "$bam.tmp" "$bam"; samtools index "$bam"
    mapped=$(samtools flagstat "$bam" | tee "$OUT_DIR/logs/${s}.flagstat.txt" | awk '/mapped \(/{print $1; exit}')
    ok "[$i/$N] $s: BAM done, mapped=$mapped ($(( $(date +%s)-t0 ))s)"
    echo -e "$s\t$lay\t$bam\t$mapped\tok" >> "$MANIFEST"; made=$((made+1))
  else
    warn "[$i/$N] $s: alignment failed (see logs/${s}.align.log)"; rm -f "$bam.tmp"
    echo -e "$s\t$lay\t-\t-\talign_failed" >> "$MANIFEST"; failed=$((failed+1))
  fi
done

# ---------- 6. optional featureCounts ----------
if [ "$DO_COUNTS" = "1" ] && [ -s "$GTF" ]; then
  bams=$(ls "$OUT_DIR"/bam/*.sorted.bam 2>/dev/null)
  if [ -n "$bams" ] && have featureCounts; then
    log "featureCounts over $(echo "$bams" | wc -l | tr -d ' ') BAMs ..."
    featureCounts -T "$THREADS" -a "$GTF" -o "$OUT_DIR/counts/counts.txt" $bams >"$OUT_DIR/logs/featurecounts.log" 2>&1 \
      && ok "counts: $OUT_DIR/counts/counts.txt" || warn "featureCounts failed"
  fi
fi

printf '\033[32m==== DONE: ok=%d failed=%d / %d samples ====\033[0m\n' "$made" "$failed" "$N" >&2
log "manifest: $MANIFEST"
