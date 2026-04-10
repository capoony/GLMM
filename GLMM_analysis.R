# =============================================================================
# GLMM analysis of allele frequency data — three SNPs
#
# SNP1: selected increases, control drifts       (treatment × timepoint interaction)
# SNP2: both treatments increase                 (timepoint effect, no interaction)
# SNP3: both treatments drift                    (no effects)
#
# Design:
#   - 2 treatments: control vs. selected
#   - 4 timepoints: generations 0, 15, 30, 45  (continuous)
#   - 4 replicates per treatment
#   - Coverage: 100 reads per sample (Pool-seq style)
#
# Model (per SNP):
#   - Fixed effects : treatment * timepoint (treatment as factor, timepoint continuous)
#   - Random effect : replicate_ID (random intercept, categorical)
#   - Error structure: binomial (count successes / total coverage)
#   - Test: Type II LRT (car::Anova, Chi-square)
#
# Packages: lme4, car, ggplot2, dplyr
# =============================================================================

setwd("C:/Users/mkapun/Desktop/GLMM")

install.packages(c('lme4', 'car'), repos='https://cloud.r-project.org')
library(lme4)
library(car)
library(ggplot2)
library(dplyr)

# ---- 1. Load data ------------------------------------------------------------

data <- read.csv("allele_frequencies.csv")

# ---- 2. Factor coding --------------------------------------------------------

data$snp          <- factor(data$snp)
data$treatment    <- factor(data$treatment, levels = c("control", "selected"))
# timepoint kept as numeric (continuous)
data$replicate_ID <- factor(data$replicate_ID)

cat("Data summary:\n")
print(str(data))
cat("\n")

# ---- 3. GLMM + Type II LRT per SNP ------------------------------------------
# Response: cbind(count, coverage - count)  →  successes / failures
# Random intercept per replicate captures between-replicate variance

snp_levels <- levels(data$snp)
model_list <- list()
anova_all  <- list()   # collect ANOVA tables for all SNPs

for (s in snp_levels) {
  cat("\n", strrep("=", 60), "\n")
  cat("SNP:", s, "\n")
  cat(strrep("=", 60), "\n")

  d <- subset(data, snp == s)

  m <- glmer(
    cbind(count, coverage - count) ~ treatment * timepoint + (1 | replicate_ID),
    data    = d,
    family  = binomial(link = "logit"),
    control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  )
  model_list[[s]] <- m

  cat("\n--- Model summary ---\n")
  print(summary(m))

  cat("\n--- Type II ANOVA (LRT, Chi-square) ---\n")
  aov_tab <- Anova(m, type = "II", test.statistic = "Chisq")
  print(aov_tab)

  # Convert to data frame and tag with SNP name
  aov_df        <- as.data.frame(aov_tab)
  aov_df$term   <- rownames(aov_df)
  aov_df$snp    <- s
  anova_all[[s]] <- aov_df[, c("snp", "term", "Chisq", "Df", "Pr(>Chisq)")]
}

# ---- 4. Write combined ANOVA table to file ----------------------------------

anova_combined <- do.call(rbind, anova_all)
rownames(anova_combined) <- NULL
colnames(anova_combined)[colnames(anova_combined) == "Pr(>Chisq)"] <- "p.value"

write.csv(anova_combined, "anova_results.csv", row.names = FALSE)
cat("\nANOVA results saved to: anova_results.csv\n")

# ---- 4. Line plot — all three SNPs in one faceted figure --------------------
# Average allele frequency ± SD across replicates per SNP × treatment × timepoint

summary_data <- data %>%
  group_by(snp, treatment, timepoint) %>%
  summarise(
    mean_freq = mean(allele_freq),
    sd_freq   = sd(allele_freq),
    .groups   = "drop"
  )

# Custom facet labels
snp_labels <- c(
  SNP1 = "SNP1: selected increases, control drifts",
  SNP2 = "SNP2: both treatments increase",
  SNP3 = "SNP3: both treatments drift"
)

p <- ggplot(summary_data,
            aes(x     = timepoint,
                y     = mean_freq,
                color = treatment,
                group = treatment)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = mean_freq - sd_freq,
        ymax = mean_freq + sd_freq),
    width = 1.5
  ) +
  facet_wrap(~ snp, ncol = 3, labeller = labeller(snp = snp_labels)) +
  scale_color_manual(
    values = c("control"  = "steelblue",
               "selected" = "firebrick"),
    labels = c("Control", "Selected")
  ) +
  scale_x_continuous(breaks = c(0, 15, 30, 45)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0.02, 0)) +
  labs(
    x     = "Generation",
    y     = "Allele Frequency",
    color = "Treatment",
    title = "Allele Frequency Trajectories Across Generations"
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position   = "bottom",
    plot.title        = element_text(hjust = 0.5, face = "bold"),
    axis.title        = element_text(face = "bold"),
    strip.text        = element_text(face = "bold", size = 10),
    strip.background  = element_rect(fill = "grey92", colour = NA)
  )

print(p)

ggsave("allele_freq_plot.pdf", plot = p, width = 14, height = 5)
ggsave("allele_freq_plot.png", plot = p, width = 14, height = 5, dpi = 300)

cat("\nPlots saved: allele_freq_plot.pdf / allele_freq_plot.png\n")

cat("\nPlots saved: allele_freq_plot.pdf / allele_freq_plot.png\n")
