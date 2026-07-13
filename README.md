# PRS Ancestry Portability: A Simulation-Based Case Study in Bone Mineral Density

Polygenic risk scores (PRS) trained on European-ancestry cohorts are known to lose predictive power when applied to other ancestries. This project reproduces and investigates that problem end to end -- real variant extraction, real PRS calculation, and a principled simulation of predictive accuracy loss -- using **estimated heel bone mineral density (eBMD)** as the case trait.

**[Read the full report](https://enriqueescm.github.io/prs-ancestry-portability/report/prs_ancestry_portability_report.html)** (or open `report/prs_ancestry_portability_report.html` locally)

## Key finding

A naive phenotype simulation, where the PRS is treated as an equally reliable proxy for true genetic value in every population, fails to reproduce known portability loss -- a demonstration of circularity, not a bug. Attenuating the simulation by population-level $F_{ST}$ (calibrated on a single AFR-EUR anchor point, to avoid fitting the answer we already knew) recovers the headline EUR/AFR contrast, but consistently -- across 500 Monte Carlo replicates and three tested heritability values -- **inverts the expected EAS/SAS ordering**. This is the most informative result in the project: it demonstrates that global genetic distance ($F_{ST}$) alone is insufficient to explain PRS portability, which instead depends on population-specific linkage disequilibrium structure at the scored variants -- consistent with, and illustrating with original data, the broader PRS portability literature (Martin et al. and successors).

## Data

- **PRS**: [PGS001403](https://www.pgscatalog.org/score/PGS001403/) (Tanigawa et al. 2022, *PLOS Genetics*), 8,285-variant eBMD score trained on UK Biobank European ancestry, GRCh37.
- **Genotypes**: 1000 Genomes Phase 3, 7,834 autosomal candidate variants extracted via indexed remote `bcftools` queries (no full-genome download required).
- **Phenotype**: simulated (1000 Genomes has no associated phenotype data); heritability assumption documented and sensitivity-tested ($h^2 = 0.12, 0.20, 0.30$).

## Pipeline

1. `split_regions.sh` / `extract_variants.sh` -- remote variant extraction from 1000 Genomes by chromosome
2. `make_vcf_list.sh` / `merge_and_convert.sh` -- concatenation and conversion to PLINK2 format
3. `run_prs_score.sh` -- PRS calculation (`plink2 --score`, 98.2% variant match rate)
4. `analyze_prs_distribution.R` -- PRS distribution by superpopulation
5. `simulate_phenotype_and_r2.R` -- naive phenotype simulation (circularity demonstration)
6. `simulate_phenotype_fst_attenuation.R` / `simulate_montecarlo.R` -- FST-informed attenuation, single-point calibration, Monte Carlo validation (n=500)
7. `sensitivity_h2.R` -- heritability sensitivity analysis
8. `report/prs_ancestry_portability_report.qmd` -- full Quarto report

## Requirements

PLINK2, bcftools/tabix, R (dplyr, ggplot2, readr, tidyr, purrr), Quarto.

## Limitations

This project models *ancestry-dependent attenuation of simulated PRS predictive accuracy*, not measured real-world portability (no phenotype data exists for 1000 Genomes). eBMD is a heel ultrasound proxy, not DXA. Full limitations and methodological caveats are documented in the report.
