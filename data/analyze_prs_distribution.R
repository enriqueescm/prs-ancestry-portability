# ============================================================
# Project 4: PRS Ancestry Portability
# Step 1 sensitivity check: PRS distribution by superpopulation
# Trait: eBMD (PGS001403, Tanigawa et al. 2022)
# ============================================================

library(dplyr)
library(ggplot2)
library(readr)

# --- Load data ---------------------------------------------------------
prs <- read_delim(
  "prs_results/eBMD_PGS001403.sscore",
  delim = "\t",
  col_names = c("IID", "ALLELE_CT", "NAMED_ALLELE_DOSAGE_SUM", "SCORE1_AVG"),
  skip = 1
)

panel <- read_delim(
  "integrated_call_samples_v3.20130502.ALL.panel",
  delim = "\t"
)

# --- Merge PRS scores with population labels ----------------------------
prs_annotated <- prs %>%
  inner_join(panel, by = c("IID" = "sample"))

# Sanity check: confirm no samples were lost in the join
cat("Samples in PRS file:", nrow(prs), "\n")
cat("Samples in panel file:", nrow(panel), "\n")
cat("Samples after join:", nrow(prs_annotated), "\n")

# --- Summary statistics by superpopulation ------------------------------
summary_by_pop <- prs_annotated %>%
  group_by(super_pop) %>%
  summarise(
    n = n(),
    mean_prs = mean(SCORE1_AVG),
    sd_prs = sd(SCORE1_AVG),
    median_prs = median(SCORE1_AVG),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_prs))

print(summary_by_pop)
write_csv(summary_by_pop, "prs_results/prs_summary_by_superpop.csv")

# --- Visualization: PRS distribution by superpopulation -----------------
p <- ggplot(prs_annotated, aes(x = super_pop, y = SCORE1_AVG, fill = super_pop)) +
  geom_violin(alpha = 0.6, trim = FALSE) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8) +
  labs(
    title = "eBMD Polygenic Score Distribution by Superpopulation",
    subtitle = "PGS001403 (Tanigawa et al. 2022) applied to 1000 Genomes Phase 3",
    x = "Superpopulation",
    y = "PRS (SCORE1_AVG)",
    caption = "AFR: African, AMR: Admixed American, EAS: East Asian, EUR: European, SAS: South Asian"
  ) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none")

ggsave("prs_results/prs_distribution_by_superpop.png", p, width = 8, height = 6, dpi = 300)

cat("\nDone. Summary table and plot saved to prs_results/\n")
