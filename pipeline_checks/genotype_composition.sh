#!/usr/bin/env bash
# genotype_composition.sh
# Compares the genotype composition of genotyped and imputed variants in the
# imputed and filtered VCF produced by prs-mendel-nf. Only aggregated counts
# and percentages are printed (no sample names).
# Usage: bash genotype_composition.sh imputed_filtered.vcf.gz
# Requires: bcftools. Genotyped variants carry the flag INFO/TYPED (Minimac4).

set -euo pipefail
VCF=$1
N=$(bcftools query -l "$VCF" | wc -l)
echo "samples: $N"

# Genotype counts and percentages for the subset of variants defined by the
# bcftools filter options passed after the label.
stats_block() {
  label=$1; shift
  echo "== $label"
  bcftools stats -s - "$@" "$VCF" | awk -F'\t' -v n="$N" '
    $1=="SN" && $2==0 && $3=="number of records:" {rec=$4}
    $1=="SN" && $2==0 && $3=="number of SNPs:" {snp=$4}
    $1=="SN" && $2==0 && $3=="number of indels:" {ind=$4}
    $1=="PSC" {r+=$4; a+=$5; h+=$6}
    END {t=r+a+h
      printf "records %d  SNPs %d  indels %d  genotypes counted %d  records*samples %d  difference %.1f%%\n", rec, snp, ind, t, rec*n, 100*(1-t/(rec*n))
      printf "homref %.2f%%  het %.2f%%  homalt %.2f%%\n", 100*r/t, 100*h/t, 100*a/t}'
}

# Mean imputation R2 and proportion of variants with R2 >= 0.8.
r2_block() {
  label=$1; shift
  bcftools query "$@" -f '%INFO/R2\n' "$VCF" | awk -v l="$label" '
    {s+=$1; n++; if ($1>=0.8) k++}
    END {printf "%s: mean R2 %.3f  with R2>=0.8: %.1f%%\n", l, s/n, 100*k/n}'
}

stats_block "genotyped, all variants" -i 'INFO/TYPED=1'
stats_block "imputed, all variants" -e 'INFO/TYPED=1'
stats_block "genotyped, SNPs only" -i 'INFO/TYPED=1 && TYPE="snp"'
stats_block "imputed, SNPs only" -e 'INFO/TYPED=1 || TYPE="indel"'
r2_block "imputed, all variants" -e 'INFO/TYPED=1'
r2_block "imputed, SNPs only" -e 'INFO/TYPED=1 || TYPE="indel"'
