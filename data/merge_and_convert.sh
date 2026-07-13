#!/bin/bash
set -e
cd ~/projects/prs-ancestry-portability/data

bcftools concat -f vcf_list.txt -Oz -o extracted/all_chr_prs_variants.vcf.gz
tabix -p vcf extracted/all_chr_prs_variants.vcf.gz

plink2 --vcf extracted/all_chr_prs_variants.vcf.gz \
    --make-pgen \
    --out extracted/prs_variants_1000g \
    --set-all-var-ids @:#:\$r:\$a \
    --new-id-max-allele-len 100

echo "=== Variant count check ==="
grep -c "^#" extracted/prs_variants_1000g.pvar
grep -vc "^#" extracted/prs_variants_1000g.pvar
