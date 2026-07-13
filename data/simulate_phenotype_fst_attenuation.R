# ============================================================
# Project 4: PRS Ancestry Portability
# Step 3: Phenotype simulation with FST-based attenuation
# Calibrated on a SINGLE anchor pair (AFR-EUR) to avoid circularity
# ============================================================

library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)

set.seed(42)

# --- Load PRS + population data -------------------------------------------
prs <- read_delim("prs_results/eBMD_PGS001403.sscore", delim = "\t",
                   col_names = c("IID", "ALLELE_CT", "NAMED_ALLELE_DOSAGE_SUM", "SCORE1_AVG"),
                   skip = 1, show_col_types = FALSE)

panel <- read_delim("integrated_call_samples_v3.20130502.ALL.panel", delim = "\t",
                     show_col_types = FALSE) %>%
  select(sample, pop, super_pop, gender)

prs_annotated <- prs %>% inner_join(panel, by = c("IID" = "sample"))

# --- FST relative to EUR, from project 1 (chr1_fst_snp.fst.summary) -------
fst_to_eur <- tibble(
  super_pop = c("AFR", "AMR", "EAS", "SAS", "EUR"),
  fst_eur   = c(0.126346, 0.0218907, 0.0935548, 0.0324725, 0)
)

# --- Calibrate attenuation using AFR-EUR anchor only -----------------------
# rho = correlation between the PRS and the "true" latent genetic value
# rho_pop = exp(-k * FST_pop_to_EUR)
# h2 = 0.20 (documented assumption, see previous script)
# Target: AFR published R2 = 0.026 -> rho_AFR = sqrt(0.026 / 0.20)
h2 <- 0.20
rho_afr_target <- sqrt(0.026 / h2)
k <- -log(rho_afr_target) / 0.126346
cat("Calibrated decay constant k (from AFR-EUR anchor only):", k, "\n")

fst_to_eur <- fst_to_eur %>%
  mutate(rho = exp(-k * fst_eur))

print(fst_to_eur)

# --- Simulate phenotype with population-specific rho -----------------------
prs_annotated <- prs_annotated %>%
  left_join(fst_to_eur, by = "super_pop") %>%
  group_by(super_pop) %>%
  mutate(
    prs_z = as.numeric(scale(SCORE1_AVG)),
    g_true = rho * prs_z + sqrt(1 - rho^2) * rnorm(n()),
    noise = rnorm(n()),
    phenotype_sim = sqrt(h2) * g_true + sqrt(1 - h2) * noise
  ) %>%
  ungroup()

# --- R² by superpopulation ---------------------------------------------------
r2_by_pop <- prs_annotated %>%
  group_by(super_pop) %>%
  summarise(n = n(),
            r2_simulated = summary(lm(phenotype_sim ~ prs_z))$r.squared,
            .groups = "drop")

benchmark <- tibble(super_pop = c("EUR", "EAS", "SAS", "AFR"),
                     published_r2 = c(0.181, 0.107, 0.082, 0.026))

comparison <- r2_by_pop %>%
  left_join(benchmark, by = "super_pop") %>%
  arrange(desc(r2_simulated))

print(comparison)
write_csv(comparison, "prs_results/r2_comparison_fst_attenuated.csv")

cat("\nDone.\n")
