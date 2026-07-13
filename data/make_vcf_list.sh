#!/bin/bash
cd ~/projects/prs-ancestry-portability/data
> vcf_list.txt
for chr in $(seq 1 22); do
    echo "extracted/chr${chr}_prs_variants.vcf.gz" >> vcf_list.txt
done
cat vcf_list.txt
