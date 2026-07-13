#!/bin/bash
set -e
cd ~/projects/prs-ancestry-portability/data

# Build a variant ID column matching PLINK2's format (chr:pos:ref:alt)
# using the scoring file's chr, pos, effect_allele, other_allele
awk -F'\t' 'BEGIN{OFS="\t"} {print $2":"$3":"$5":"$4, $4, $6}' pgs001403_autosomal_clean.tsv > plink_score_file.tsv
# Columns: variant_id (chr:pos:other:effect), effect_allele, effect_weight

echo "First few lines of score file:"
head -3 plink_score_file.tsv
wc -l plink_score_file.tsv

# Run PLINK2 scoring
plink2 --pfile extracted/prs_variants_1000g \
    --score plink_score_file.tsv 1 2 3 header no-mean-imputation \
    --out prs_results/eBMD_PGS001403

