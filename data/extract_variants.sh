#!/bin/bash
set -e

BASE_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502"

for chr in $(seq 1 22); do
    echo "=== Extracting chr${chr} ==="
    bcftools view \
        -R regions/chr${chr}_regions.txt \
        ${BASE_URL}/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz \
        -Oz -o extracted/chr${chr}_prs_variants.vcf.gz

    tabix -p vcf extracted/chr${chr}_prs_variants.vcf.gz

    n_extracted=$(gzcat extracted/chr${chr}_prs_variants.vcf.gz | grep -vc "^#")
    n_expected=$(wc -l < regions/chr${chr}_regions.txt)
    echo "chr${chr}: expected ${n_expected}, extracted ${n_extracted}"
done
