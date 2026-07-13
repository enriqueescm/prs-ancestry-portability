# ============================================================
# Project 4: PRS Ancestry Portability
# Step 5: Sensitivity analysis across h2 assumption
# ============================================================

library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)
library(purrr)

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

benchmark <- tibble(super_pop = c("EUR", "EAS", "SAS", "AFR"),
                     published_r2 = c(0.181, 0.107, 0.082, 0.026))

n_reps <- 300  # reduced from 500 per h2 to keep total runtime reasonable across 3 h2 values

run_for_h2 <- function(h2_val) {
  rho_afr_target <- sqrt(0.026 / h2_val)
  # Guard: rho must be <= 1; if h2 is too low, the AFR target R2 is unreachable
  if (rho_afr_target >= 1) {
    warning(paste("h2 =", h2_val, "too low: implied rho_AFR >= 1. Skipping."))
    return(NULL)
  }
  k_val <- -log(rho_afr_target) / 0.126346

  fst_local <- fst_to_eur %>% mutate(rho = exp(-k_val * fst_eur))
  data_local <- prs_annotated %>% left_join(fst_local, by = "super_pop")

  reps <- map_dfr(1:n_reps, function(i) {
    data_local %>%
      mutate(
        g_true = rho * prs_z + sqrt(1 - rho^2) * rnorm(n()),
        noise = rnorm(n()),
        phenotype_sim = sqrt(h2_val) * g_true + sqrt(1 - h2_val) * noise
      ) %>%
      group_by(super_pop) %>%
      summarise(r2 = summary(lm(phenotype_sim ~ prs_z))$r.squared, .groups = "drop")
  })

  reps %>%
    group_by(super_pop) %>%
    summarise(r2_mean = mean(r2), r2_sd = sd(r2),
              r2_lower = quantile(r2, 0.025), r2_upper = quantile(r2, 0.975),
              .groups = "drop") %>%
    mutate(h2 = h2_val)
}

set.seed(42)
h2_values <- c(0.12, 0.20, 0.30)
sensitivity_results <- map_dfr(h2_values, run_for_h2)

sensitivity_results <- sensitivity_results %>%
  left_join(benchmark, by = "super_pop") %>%
  arrange(h2, desc(r2_mean))

print(sensitivity_results, n = 20)
write_csv(sensitivity_results, "prs_results/h2_sensitivity_summary.csv")

# --- Check: does the EAS/SAS inversion persist across all h2 values? -------
inversion_check <- sensitivity_results %>%
  filter(super_pop %in% c("EAS", "SAS")) %>%
  select(h2, super_pop, r2_mean) %>%
  pivot_wider(names_from = super_pop, values_from = r2_mean) %>%
  mutate(sas_higher_than_eas = SAS > EAS)

cat("\n=== EAS/SAS inversion across h2 values ===\n")
print(inversion_check)

# --- Plot ---------------------------------------------------------------
p <- ggplot(sensitivity_results, aes(x = reorder(super_pop, -r2_mean), y = r2_mean, fill = factor(h2))) +
  geom_col(position = "dodge") +
  geom_errorbar(aes(ymin = r2_lower, ymax = r2_upper), position = position_dodge(0.9), width = 0.2) +
  geom_point(aes(y = published_r2), color = "black", shape = 18, size = 3,
             position = position_dodge(0.9)) +
  labs(
    title = "Sensitivity of FST-Informed Simulation Results to Heritability Assumption",
    subtitle = "Bars: simulated R\u00b2 mean \u00b1 95% empirical interval, by h\u00b2 | Diamonds: published reference",
    x = "Superpopulation", y = expression(R^2), fill = expression(h^2)
  ) +
  theme_minimal(base_size = 13)

ggsave("prs_results/h2_sensitivity_plot.png", p, width = 9, height = 6, dpi = 300)

cat("\nDone.\n")
