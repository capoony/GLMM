# GLMM Analysis of Allele Frequency Trajectories

## Overview

This analysis models allele frequency changes over time in an experimental evolution framework using **Generalized Linear Mixed Models (GLMMs)** with a binomial error structure. Three simulated SNPs represent contrasting evolutionary scenarios:

| SNP | Control | Selected | Expected signal |
|-----|---------|----------|-----------------|
| **SNP1** | Drifts (~0.10) | Increases (~0.09 → 0.70) | Significant `treatment × timepoint` interaction |
| **SNP2** | Increases (~0.10 → 0.65) | Increases (~0.09 → 0.72) | Significant `timepoint`, no interaction |
| **SNP3** | Drifts (~0.40–0.47) | Drifts (~0.41–0.47) | No significant effects |

## Experimental Design

- **Treatments**: control (genetic drift only) vs. selected (directional selection)
- **Timepoints**: generations 0, 15, 30, 45 (treated as continuous)
- **Replicates**: 4 per treatment
- **Coverage**: 100 reads per sample (Pool-seq style)

## Statistical Model

A GLMM was fitted separately for each SNP using `lme4::glmer()`:

```
cbind(count, coverage - count) ~ treatment * timepoint + (1 | replicate_ID)
```

- **Fixed effects**: `treatment` (factor), `timepoint` (continuous), and their interaction
- **Random effect**: `(1 | replicate_ID)` — random intercept per replicate, accounting for non-independence of repeated measures within replicates
- **Error structure**: binomial (logit link)
- **Significance test**: Type II likelihood ratio test (Chi-square) via `car::Anova()`, which respects the principle of marginality

## Results

### ANOVA Tables (Type II LRT)

| SNP | Term | χ² | df | *p*-value |
|-----|------|----|----|-----------|
| SNP1 | treatment | 295.66 | 1 | 2.9 × 10⁻⁶⁶ |
| SNP1 | timepoint | 187.04 | 1 | 1.4 × 10⁻⁴² |
| SNP1 | treatment:timepoint | 107.81 | 1 | 3.0 × 10⁻²⁵ |
| SNP2 | treatment | 6.80 | 1 | 0.009 |
| SNP2 | timepoint | 551.86 | 1 | 5.0 × 10⁻¹²² |
| SNP2 | treatment:timepoint | 1.89 | 1 | 0.170 |
| SNP3 | treatment | 0.25 | 1 | 0.617 |
| SNP3 | timepoint | 0.23 | 1 | 0.632 |
| SNP3 | treatment:timepoint | 0.03 | 1 | 0.872 |

Full results are stored in [anova_results.csv](anova_results.csv).

### Interpretation

- **SNP1**: The significant `treatment × timepoint` interaction confirms that allele frequency increases specifically in selected lines — the hallmark of a selected SNP. The control fluctuates around the starting frequency (drift).
- **SNP2**: A highly significant `timepoint` effect with no interaction indicates that allele frequency increased in *both* treatments at a similar rate — consistent with a locus under selection independent of the experimental treatment (e.g., adaptation to lab conditions or a standing sweep).
- **SNP3**: No significant effects, as expected for a neutral locus drifting around its starting frequency in both treatments.

## Figure

Allele frequency trajectories averaged across replicates (± SD) for all three SNPs:

![Allele Frequency Trajectories](allele_freq_plot.png)

*Lines show the mean allele frequency per treatment and timepoint; error bars indicate ± 1 SD across the four replicates. Blue = control, red = selected.*

## Files

| File | Description |
|------|-------------|
| `allele_frequencies.csv` | Input data (96 observations: 3 SNPs × 2 treatments × 4 timepoints × 4 replicates) |
| `GLMM_analysis.R` | R script for GLMM fitting, Type II ANOVA, and plotting |
| `anova_results.csv` | Combined ANOVA output table for all three SNPs |
| `allele_freq_plot.pdf` | Figure (vector format) |
| `allele_freq_plot.png` | Figure (raster format, 300 dpi) |

## Requirements

```r
install.packages(c("lme4", "car", "ggplot2", "dplyr"))
```
