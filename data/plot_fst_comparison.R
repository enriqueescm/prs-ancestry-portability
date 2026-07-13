library(dplyr)
library(ggplot2)
library(readr)
library(tidyr)

comparison <- read_csv("prs_results/r2_comparison_fst_attenuated.csv", show_col_types = FALSE)

comparison_long <- comparison %>%
  select(super_pop, r2_simulated, published_r2) %>%
  pivot_longer(cols = c(r2_simulated, published_r2),
               names_to = "source", values_to = "r2_value") %>%
  mutate(source = recode(source,
                          r2_simulated = "Simulated (FST-attenuated)",
                          published_r2 = "Published (Tanigawa et al. 2022)")) %>%
  filter(!is.na(r2_value))

p <- ggplot(comparison_long, aes(x = reorder(super_pop, -r2_value), y = r2_value, fill = source)) +
  geom_col(position = "dodge") +
  labs(
    title = "PRS Predictive Power (R²) by Ancestry: FST-Attenuated Simulation vs Published Benchmark",
    subtitle = "eBMD PGS001403 -- calibrated on AFR-EUR anchor only",
    x = "Superpopulation", y = expression(R^2), fill = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "bottom")

ggsave("prs_results/r2_fst_comparison_plot.png", p, width = 8, height = 6, dpi = 300)
cat("Saved.\n")
