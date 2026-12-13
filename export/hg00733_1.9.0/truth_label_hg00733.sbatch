#!/usr/bin/env bash
#SBATCH -J truth733
#SBATCH -A 132702112504
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=60G
#SBATCH -t 08:00:00
#SBATCH -p medium
#SBATCH -o truth733.%j.out
# Haplotype-label both HG00733 filtered call sets (original 0.9.7, ARC-SV2 1.8.1)
# with the ARC-SV2 labeller in the full image. Insertions come out NA (no_sequence).
set -euo pipefail
A=$SCRATCH/arcsv2
SIF=$A/sif/arcsv2_1.7.5.sif
OUT=$A/data/truth_HG00733
HAPDIR=$A/data/samples/HG00733/haps
REF=$A/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa
mkdir -p "$OUT"; cd "$OUT"

# Inputs: ARC-SV2 merged.tab from the 1.8.1 run; original merged table copied from the laptop.
cp -f $A/data/caller_HG00733_181/HG00733/merged.tab arcsv2_181.merged.tab
test -s orig097.merged.tab || { echo "missing $OUT/orig097.merged.tab (scp it first)"; exit 1; }
echo "rows: arcsv2 $(($(wc -l < arcsv2_181.merged.tab)-1)) (expect 5456), orig $(($(wc -l < orig097.merged.tab)-1)) (expect 6508)"

# Haplotypes: find hap1/hap2 FASTA, build .mmi once if missing.
H1=$(ls $HAPDIR/*hap1*.fa $HAPDIR/*hap1*.fa.gz $HAPDIR/*hap1*.fasta* 2>/dev/null | grep -v '\.fai$' | head -1 || true)
H2=$(ls $HAPDIR/*hap2*.fa $HAPDIR/*hap2*.fa.gz $HAPDIR/*hap2*.fasta* 2>/dev/null | grep -v '\.fai$' | head -1 || true)
[[ -n "$H1" && -n "$H2" ]] || { echo "no hap1/hap2 FASTA in $HAPDIR"; ls -l $HAPDIR; exit 1; }
echo "hap1=$H1"; echo "hap2=$H2"
for h in "$H1" "$H2"; do
  idx="$HAPDIR/$(basename "$h" | sed -E 's/\.(fa|fasta)(\.gz)?$//').mmi"
  if [[ ! -s "$idx" ]]; then
    singularity exec "$SIF" minimap2 -t 8 -d "$idx" "$h"
    singularity exec "$SIF" arcsv2 mmi-validate "$idx" --fasta "$h" --reference "$REF"
  fi
done
I1="$HAPDIR/$(basename "$H1" | sed -E 's/\.(fa|fasta)(\.gz)?$//').mmi"
I2="$HAPDIR/$(basename "$H2" | sed -E 's/\.(fa|fasta)(\.gz)?$//').mmi"
UNREL=""; [[ -s $A/ref/unreliable.bed ]] && UNREL="--unreliable $A/ref/unreliable.bed"

# Two labelling runs side by side, 4 threads each.
for set in arcsv2_181 orig097; do
  /usr/bin/time -v singularity exec "$SIF" arcsv2 ml-label --calls $set.merged.tab \
    --reference "$REF" --hap1 "$H1" --hap2 "$H2" --hap1-index "$I1" --hap2-index "$I2" \
    $UNREL --threads 4 --sample HG00733 -o $set.labeled.tsv > $set.label.log 2>&1 &
done
wait
for set in arcsv2_181 orig097; do
  echo "== $set"; tail -3 $set.label.log; grep -E "Maximum resident|Elapsed" $set.label.log || true
  awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}{n[$h["svtype"]"\t"$h["label"]]++}END{for(k in n)print k"\t"n[k]}' $set.labeled.tsv | sort
done
md5sum *.merged.tab *.labeled.tsv > MD5SUMS
