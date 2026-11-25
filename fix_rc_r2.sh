#!/usr/bin/env bash
#
# fix_rc_r2.sh
# 誤って no-rc で分割された CIRCLE-seq の _2 を「その場で逆相補」して正しいFRメイトに修正する。
# 単一fastqは分割後に削除済みのため再取得は不要。genuine-PE run を壊さないよう、
# 既存BAMの同鎖率(mate strand)で判定し、同鎖優位(>=THRESH)の run だけを修正する。
# 修正した run は BAM/index/flagstat と work特徴量を無効化 → rebuild(レジューム)で再整列・再学習される。
#
# 使い方:
#   bash fix_rc_r2.sh [--dry-run] [--all] [--thresh 0.5] [--sample 100000]
#     --all    : 判定せず全 CIRCLE-seq run を rc 修正（BAM未作成でも強制）
#     --thresh : 同鎖率がこの値以上なら修正（既定 0.5）
#
set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
SS="data/samplesheet.tsv"; FQ="data/circleseq/fastq"; ALN="results/alignments"; WORK="work"
DRY=0; ALLRUN=0; THRESH="0.5"; SAMPLE=100000
while [ $# -gt 0 ]; do case "$1" in
  --dry-run) DRY=1;; --all) ALLRUN=1;; --thresh) THRESH="$2";shift;; --sample) SAMPLE="$2";shift;;
  *) echo "不明引数 $1">&2; exit 2;; esac; shift; done

command -v samtools >/dev/null || { echo "samtools が必要">&2; exit 1; }

# samplesheet から全 CIRCLE-seq run（SE/PEラベル問わず）
runs=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}{gsub(/\r/,"");
  if($(h["model"])~/^CIRCLEseq/) print $(h["run_accession"])}' "$SS" | sort -u | grep -v '^$')

# 同鎖率を返す（mate が同染色体にマップした read1 のうち同鎖の割合）
same_frac(){ # $1=bam
  python3 - "$1" "$SAMPLE" <<'PY'
import pysam,sys
bam,smp=sys.argv[1],int(sys.argv[2])
f=pysam.AlignmentFile(bam,"rb")
opp=same=n=0
for r in f:
    if r.is_secondary or r.is_supplementary or r.is_unmapped: continue
    if not (r.is_paired and r.is_read1): continue
    if r.mate_is_unmapped or r.next_reference_id!=r.reference_id: continue
    if r.is_reverse!=r.mate_is_reverse: opp+=1
    else: same+=1
    n+=1
    if n>=smp: break
print(f"{(same/ (opp+same)) if (opp+same) else 0:.3f}")
PY
}

# _2 をその場で逆相補（アトミック）
revcomp_r2(){ # $1=f2
  local f2="$1" rc="$1.rc.$$"
  python3 - "$f2" "$rc" <<'PY'
import gzip,sys
comp=str.maketrans("ACGTNacgtn","TGCANtgcan")
with gzip.open(sys.argv[1],"rt") as f, gzip.open(sys.argv[2],"wt") as o:
    while True:
        h=f.readline()
        if not h: break
        s=f.readline().rstrip("\n"); p=f.readline(); q=f.readline().rstrip("\n")
        o.write(h); o.write(s.translate(comp)[::-1]+"\n"); o.write(p); o.write(q[::-1]+"\n")
PY
  gzip -t "$rc" 2>/dev/null || { echo "  [fail] revcomp出力が不完全"; rm -f "$rc"; return 1; }
  mv -f "$rc" "$f2"
}

n_fix=0; n_ok=0; n_skip=0
for run in $runs; do
  f1="$FQ/${run}_1.fastq.gz"; f2="$FQ/${run}_2.fastq.gz"
  if [ ! -s "$f1" ] || [ ! -s "$f2" ]; then echo "[skip] $run : PE fastq なし"; n_skip=$((n_skip+1)); continue; fi
  bam=$(ls "$ALN"/CIRCLEseq_*/"${run}".sorted.bam 2>/dev/null | head -1)

  need=0
  if [ "$ALLRUN" -eq 1 ]; then need=1; reason="--all"
  elif [ -n "$bam" ] && [ -s "$bam" ]; then
    sf=$(same_frac "$bam")
    awkcmp=$(awk -v a="$sf" -v t="$THRESH" 'BEGIN{print (a>=t)?1:0}')
    if [ "$awkcmp" -eq 1 ]; then need=1; reason="同鎖率=$sf"; else need=0; reason="同鎖率=$sf(FR優位)"; fi
  else
    need=1; reason="BAM無し→連結SE分割とみなしrc適用"
  fi

  if [ "$need" -eq 1 ]; then
    echo "[fix] $run : $reason"
    if [ "$DRY" -eq 0 ]; then
      if revcomp_r2 "$f2"; then
        # 無効化: この run の BAM 群 + work 特徴量（全 CIRCLEseq_* モデル配下）
        for d in "$ALN"/CIRCLEseq_*; do
          [ -d "$d" ] && rm -f "$d/${run}.sorted.bam" "$d/${run}.sorted.bam.bai" "$d/${run}.sorted.flagstat.txt"
        done
        for w in "$WORK"/CIRCLEseq_*; do
          [ -d "$w" ] && rm -f "$w/${run}_features.npy" "$w/${run}_meta.tsv" "$w/${run}.nsorted.bam"
        done
      fi
    fi
    n_fix=$((n_fix+1))
  else
    echo "[ok]  $run : $reason — 変更なし"
    n_ok=$((n_ok+1))
  fi
done

# rc修正をした場合、既存モデルは誤データ由来なので無効化（rebuild step6 が再学習する）
if [ "$n_fix" -gt 0 ] && [ "$DRY" -eq 0 ]; then
  for md in models/CIRCLEseq_*; do
    [ -d "$md" ] && { rm -f "$md/model.h5" "$md/manifest.json"; echo "[invalidate] $md/model.h5 (再学習対象)"; }
  done
fi

echo
echo "完了。rc修正=$n_fix  据え置き(genuine-PE等)=$n_ok  PE無しskip=$n_skip"
[ "$DRY" -eq 1 ] && echo "(dry-run: 実変更なし)"
echo "次: bash rebuild_circleseq_pe.sh --threads 32 --gap-max 1000   # 無効化した run だけ再整列→再学習"
