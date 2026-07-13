#!/bin/bash
mkdir -p regions extracted

for chr in $(seq 1 22); do
    awk -F'\t' -v c="$chr" '$2==c {print $2"\t"$3}' pgs001403_autosomal_clean.tsv > regions/chr${chr}_regions.txt
    n=$(wc -l < regions/chr${chr}_regions.txt)
    echo "chr${chr}: ${n} variants"
done
