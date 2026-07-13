# ============================================================
# Project 4: PRS Ancestry Portability
# Step 2: Simulate phenotype from PRS + noise, compute R² by ancestry
# ============================================================

library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)

set.seed(42)  # reproducibility

# --- Load merged PRS + population data ----------------------------------
prs <- read_delim(
  "prs_results/eBMD_PGS001403.sscore",
  delim = "\t",
  col_names = c("IID", "ALLELE_CT", "NAMED_ALLELE_DOSAGE_SUM", "SCORE1_AVG"),
  skip = 1,
  show_col_types = FALSE
)

panel <- read_delim(
  "integrated_call_samples_v3.20130502.ALL.panel",
  delim = "\t",
  show_col_types = FALSE
) %>%
  select(sample, pop, super_pop, gender)  # drop any phantom trailing columns

prs_annotated <- prs %>%
  inner_join(panel, by = c("IID" = "sample"))

# --- Simulate phenotype ---------------------------------------------------
# Model: phenotype = sqrt(h2) * standardized_PRS + sqrt(1-h2) * noise
# h2 = 0.20, a conservative estimate anchored to Kemp et al. 2017 (Nat Genet),
# who report that genome-wide significant eBMD loci alone explain ~12% of
# phenotypic variance -- true SNP heritability from the full polygenic score
# is expected to be somewhat higher, so 0.20 is a reasoned, documented choice,
# not an arbitrary one. This must be stated explicitly as a modeling
# assumption in the report, not presented as measured heritability.

h2 <- 0.20

prs_annotated <- prs_annotated %>%
  mutate(
    prs_z = as.numeric(scale(SCORE1_AVG)),  # standardize PRS (mean 0, sd 1)
    noise = rnorm(n(), mean = 0, sd = 1),
    phenotype_sim = sqrt(h2) * prs_z + sqrt(1 - h2) * noise
  )

# --- Compute R² (PRS predicting simulated phenotype) by superpopulation --
r2_by_pop <- prs_annotated %>%
  group_by(super_pop) %>%
  summarise(
    n = n(),
    r2 = summary(lm(phenotype_sim ~ prs_z))$r.squared,
    .groups = "drop"
  ) %>%
  arrange(desc(r2))

print(r2_by_pop)
write_csv(r2_by_pop, "prs_results/r2_by_superpop_simulated.csv")

# --- Compare against published benchmark (Tanigawa et al. 2022, PGS001403) ---
benchmark <- tibble(
  super_pop = c("EUR", "EAS", "SAS", "AFR"),
  published_r2 = c(0.181, 0.107, 0.082, 0.026)
)

comparison <- r2_by_pop %>%
  inner_join(benchmark, by = "super_pop") %>%
  rename(simulated_r2 = r2)

print(comparison)
write_csv(comparison, "prs_results/r2_comparison_simulated_vs_published.csv")

# --- Visualization ---------------------------------------------------------
comparison_long <- comparison %>%
  pivot_longer(cols = c(simulated_r2, published_r2),
               names_to = "source", values_to = "r2_value") %>%
  mutate(source = recode(source,
                          simulated_r2 = "Simulated (this project)",
                          published_r2 = "Published (Tanigawa et al. 2022)"))

p <- ggplot(comparison_long, aes(x = super_pop, y = r2_value, fill = source)) +
  geom_col(position = "dodge") +
  labs(
    title = "PRS Predictive Power (R²) by Ancestry: Simulated vs Published Benchmark",
    subtitle = "eBMD PGS001403 -- portability degradation pattern",
    x = "Superpopulation", y = expression(R^2),
    fill = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

ggsave("prs_results/r2_comparison_plot.png", p, width = 8, height = 6, dpi = 300)

cat("\nDone.\n")
