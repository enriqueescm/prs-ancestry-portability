# ============================================================
# Project 4: PRS Ancestry Portability
# Step 4: Monte Carlo repetition of FST-attenuated simulation
# Addresses reviewer point: single-seed simulation has unknown
# sampling variability; report mean +/- SD across N replicates.
# ============================================================

library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)
library(purrr)

# --- Load PRS + population data (unchanged from before) --------------------
prs <- read_delim("prs_results/eBMD_PGS001403.sscore", delim = "\t",
                   col_names = c("IID", "ALLELE_CT", "NAMED_ALLELE_DOSAGE_SUM", "SCORE1_AVG"),
                   skip = 1, show_col_types = FALSE)

panel <- read_delim("integrated_call_samples_v3.20130502.ALL.panel", delim = "\t",
                     show_col_types = FALSE) %>%
  select(sample, pop, super_pop, gender)

prs_annotated <- prs %>%
  inner_join(panel, by = c("IID" = "sample")) %>%
  group_by(super_pop) %>%
  mutate(prs_z = as.numeric(scale(SCORE1_AVG))) %>%
  ungroup()

fst_to_eur <- tibble(
  super_pop = c("AFR", "AMR", "EAS", "SAS", "EUR"),
  fst_eur   = c(0.126346, 0.0218907, 0.0935548, 0.0324725, 0)
)

h2 <- 0.20
rho_afr_target <- sqrt(0.026 / h2)
k <- -log(rho_afr_target) / 0.126346

fst_to_eur <- fst_to_eur %>% mutate(rho = exp(-k * fst_eur))

prs_annotated <- prs_annotated %>% left_join(fst_to_eur, by = "super_pop")

# --- Monte Carlo replication -------------------------------------------------
n_reps <- 500

run_one_rep <- function(rep_id) {
  prs_annotated %>%
    mutate(
      g_true = rho * prs_z + sqrt(1 - rho^2) * rnorm(n()),
      noise = rnorm(n()),
      phenotype_sim = sqrt(h2) * g_true + sqrt(1 - h2) * noise
    ) %>%
    group_by(super_pop) %>%
    summarise(r2 = summary(lm(phenotype_sim ~ prs_z))$r.squared, .groups = "drop") %>%
    mutate(rep = rep_id)
}

set.seed(42)
mc_results <- map_dfr(1:n_reps, run_one_rep)

mc_summary <- mc_results %>%
  group_by(super_pop) %>%
  summarise(
    r2_mean = mean(r2),
    r2_sd = sd(r2),
    r2_lower = quantile(r2, 0.025),
    r2_upper = quantile(r2, 0.975),
    .groups = "drop"
  )

benchmark <- tibble(super_pop = c("EUR", "EAS", "SAS", "AFR"),
                     published_r2 = c(0.181, 0.107, 0.082, 0.026))

mc_comparison <- mc_summary %>%
  left_join(benchmark, by = "super_pop") %>%
  arrange(desc(r2_mean))

print(mc_comparison)
write_csv(mc_comparison, "prs_results/r2_montecarlo_summary.csv")
write_csv(mc_results, "prs_results/r2_montecarlo_all_reps.csv")

# --- Plot with error bars ----------------------------------------------------
p <- ggplot(mc_comparison, aes(x = reorder(super_pop, -r2_mean), y = r2_mean)) +
  geom_col(fill = "steelblue", alpha = 0.7) +
  geom_errorbar(aes(ymin = r2_lower, ymax = r2_upper), width = 0.2) +
  geom_point(aes(y = published_r2), color = "firebrick", size = 3, shape = 18) +
  labs(
    title = "PRS Predictive Power by Ancestry: Monte Carlo Simulation (n=500) vs Published Benchmark",
    subtitle = "Bars: simulated R\u00b2 mean \u00b1 95% interval | Red diamond: published (Tanigawa et al. 2022)",
    x = "Superpopulation", y = expression(R^2)
  ) +
  theme_minimal(base_size = 13)

ggsave("prs_results/r2_montecarlo_plot.png", p, width = 8, height = 6, dpi = 300)

cat("\nDone. n_reps =", n_reps, "\n")
