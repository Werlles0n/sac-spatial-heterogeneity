# Visualizing Spatial Dependence & Non-Stationarity Regimes in R

Reproducible R scripts using `ggplot2` and `patchwork` to generate conceptual, publication-ready vector figures illustrating **Spatial Autocorrelation (SAC)**, **Moran Scatterplots**, and **Spatial Non-Stationarity Regimes** ($1^{\text{st}}$ and $2^{\text{nd}}$ order).

---

## 📌 Figures & Conceptual Overview

### Figure 1: Spatial Autocorrelation & Moran Scatterplot (`fig_sac_moran.R`)
Generates a $2 \times 3$ panel comparing spatial fields ($12 \times 12$ grids) against their corresponding Moran scatterplots ($z_i$ vs. $W z_i$) using a **Rook neighborhood spatial weight matrix** ($W$):
* **Positive SAC ($I > 0$):** Spatial smoothing with local spatial clustering (High-High and Low-Low quadrants).
* **Complete Spatial Randomness (CSR, $I \approx 0$):** Independent Gaussian noise grid.
* **Negative SAC ($I < 0$):** Alternating spatial pattern (checkerboard effect; High-Low and Low-High quadrants).

### Figure 2: Three Regimes of Spatial Stochastic Processes (`fig_stationarity_combined.R`)
Generates a $3 \times 3$ diagnostic matrix comparing $16 \times 16$ spatial fields, cross-sectional transects ($y = N/2$), and focal window diagnostics ($r = 2$):
1. **Stationary Process:** Constant mean ($E[Z(s)] = 0$) and uniform local variance across space.
2. **$1^{\text{st}}$-Order Non-Stationarity (Trend in Mean):** Linear spatial gradient in $X$, captured via OLS trend line on the cross-section and focal mean map $E[Z(s)]$.
3. **$2^{\text{nd}}$-Order Non-Stationarity (Structural Break in Variance/Covariance):** Spatial shift in correlation scale across $X = N/2$, demonstrated via cross-sectional amplitude changes and focal variance map $\text{Var}[Z(s)]$.

---

## 🛠️ Requirements & Dependencies

This repository relies on standard `tidyverse` packages:

```r
install.packages(c("ggplot2", "patchwork", "dplyr", "scales"))