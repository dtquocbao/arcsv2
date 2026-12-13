#!/usr/bin/env bash
#SBATCH -J truth733rc3
#SBATCH -A 132702112504
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=4
#SBATCH --mem=30G
#SBATCH -t 04:00:00
#SBATCH -p medium
#SBATCH -o truth733rc3.%j.out
# Haplotype-label the ARC-SV2 1.9.0-rc3 HG00733 merged.tab (same labeller and inputs as job 20923474).
set -euo pipefail
A=$SCRATCH/arcsv2
SIF=$A/sif/arcsv2_1.7.5.sif
OUT=$A/data/truth_HG00733
HAPDIR=$A/data/samples/HG00733/haps
REF=$A/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa
cd "$OUT"
cp -f $A/data/caller_HG00733_rc3/HG00733/merged.tab rc3.merged.tab
echo "rows: rc3 $(($(wc -l < rc3.merged.tab)-1)) (expect 6272)"
H1=$(ls $HAPDIR/*hap1*.fa $HAPDIR/*hap1*.fa.gz $HAPDIR/*hap1*.fasta* 2>/dev/null | grep -v '\.fai$' | head -1 || true)
H2=$(ls $HAPDIR/*hap2*.fa $HAPDIR/*hap2*.fa.gz $HAPDIR/*hap2*.fasta* 2>/dev/null | grep -v '\.fai$' | head -1 || true)
I1="$HAPDIR/$(basename "$H1" | sed -E 's/\.(fa|fasta)(\.gz)?$//').mmi"
I2="$HAPDIR/$(basename "$H2" | sed -E 's/\.(fa|fasta)(\.gz)?$//').mmi"
ls -l "$I1" "$I2"
UNREL=""; [[ -s $A/ref/unreliable.bed ]] && UNREL="--unreliable $A/ref/unreliable.bed"
/usr/bin/time -v singularity exec "$SIF" arcsv2 ml-label --calls rc3.merged.tab \
  --reference "$REF" --hap1 "$H1" --hap2 "$H2" --hap1-index "$I1" --hap2-index "$I2" \
  $UNREL --threads 4 --sample HG00733 -o rc3.labeled.tsv > rc3.label.log 2>&1
tail -3 rc3.label.log
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}{n[$h["svtype"]"\t"$h["label"]]++}END{for(k in n)print k"\t"n[k]}' rc3.labeled.tsv | sort
md5sum rc3.merged.tab rc3.labeled.tsv
