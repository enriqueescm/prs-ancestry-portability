# PRS Ancestry Portability: A Simulation-Based Case Study in Bone Mineral Density

A worked example of how a European-trained polygenic score (PGS001403, heel eBMD) behaves across ancestries, using real 1000 Genomes Phase 3 genotypes end to end, plus a transparent test of a simple attenuation model against published ancestry-specific R² values.

**[Read the full report](https://enriqueescm.github.io/prs-ancestry-portability/report/prs_ancestry_portability_report.html)** (or open `report/prs_ancestry_portability_report.html` locally)

## What this project does and does not show

1000 Genomes has no phenotypes, so **portability is not measured here**. The project:

1. **Builds and validates a pipeline.** Remote extraction of 7,834 candidate autosomal variants from 22 VCFs (no full download), PRS calculation with PLINK2 (7,692 variants matched, 98.2%), and an independent Python recomputation of the scores that reproduces PLINK2 and exposed one pipeline error (a `--score header` flag that silently dropped the first variant), now corrected.
2. **Describes the real score by ancestry.** Score variance is lower outside Europe (AFR realized variance is 60% of EUR's), and scored variants are positively correlated in every population, least in AFR. These are descriptive diagnostics, not accuracy estimates.
3. **Tests a one-parameter $F_{ST}$-based attenuation model** (calibrated on AFR only) against published R² values. Under this model the simulated R² equals $h^2\rho^2$ analytically, so agreement for AFR (calibration target) and EUR ($\rho = 1$) is built in. The one independent check, EAS, fails, and the SAS > EAS ordering follows directly from the $F_{ST}$ inputs.

**Main takeaway (a negative one):** neither genome-wide $F_{ST}$ nor the variance of the score reproduces the published ancestry-specific accuracy. Explaining it would need LD-aware information (e.g., LD between scored and causal variants per population), which this project does not include.

## Data

- **PRS**: [PGS001403](https://www.pgscatalog.org/score/PGS001403/) (Tanigawa et al. 2022, *PLOS Genetics*), 8,285-variant eBMD score trained on UK Biobank European ancestry, GRCh37.
- **Genotypes**: 1000 Genomes Phase 3 (2,504 individuals, 5 superpopulations).
- **Reference accuracy**: published R² by ancestry from the PGS Catalog evaluation of PGS001403 (used as point estimates).
- **Phenotype**: simulated, with $h^2 = 0.12, 0.20, 0.30$ (anchored to Kemp et al. 2017).

## Pipeline (`data/`)

1. `split_regions.sh`, `extract_variants.sh` -- remote variant extraction per chromosome
2. `make_vcf_list.sh`, `merge_and_convert.sh` -- concatenation, PLINK2 conversion
3. `run_prs_score.sh` -- PRS with `plink2 --score`
4. `compute_expected_prs_variance.py` -- independent score recomputation (validation) and variance by ancestry
5. `analyze_prs_distribution.R` -- PRS distribution by superpopulation
6. `simulate_phenotype_and_r2.R` -- naive simulation (no ancestry adjustment)
7. `simulate_phenotype_fst_attenuation.R`, `simulate_montecarlo.R`, `sensitivity_h2.R` -- $F_{ST}$-informed model, 500 replicates, $h^2$ sensitivity
8. `report/prs_ancestry_portability_report.qmd` -- full Quarto report

## Requirements

PLINK2, bcftools/tabix, Python 3 with numpy, R (dplyr, ggplot2, readr, tidyr, purrr), Quarto.

## Limitations

Simulated phenotype; heel ultrasound eBMD rather than DXA; chrX/XY excluded; $F_{ST}$ from chr1 only; 31 variants at multiallelic sites not matched by the PLINK2 ID scheme; published reference estimates taken without their own uncertainty. Details in the report.
