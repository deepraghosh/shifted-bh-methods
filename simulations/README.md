# Simulations and FDR bounds

The scripts generate empirical power and false discovery rate (FDR) plots for two-sided Gaussian mean testing and regression variable selection, plus a deterministic comparison of two upper bounds for the FDR of ordinary BH. The settings below describe how to run the code and assemble the panels in the work.

| Script | Analysis |
| --- | --- |
| `known_corr_mean.R` | Setting 1. Gaussian mean tests with known correlation |
| `known_corr_var_sel.R` | Setting 2. Regression coefficient tests with correlation determined by the observed design |
| `shif_BH_corr_unknown.R` | Setting 3. Gaussian mean tests with known unit marginal variances and an unknown correlation matrix, using an independent Wishart matrix |
| `bh_fdr_bound_comparison.R` | Correlation-dependent and Benjamini–Yekutieli bounds for ordinary BH |

## Run and export one scenario at a time

Install any missing packages before opening the scripts in RStudio. `MASS` and `Matrix` are supplied with many R installations.

```r
install.packages(c("psych", "future", "future.apply", "MASS", "nleqslv",
                   "ggplot2", "simstudy", "Matrix", "tidyr", "dplyr",
                   "pracma", "remotes"))
remotes::install_github("lihualei71/dbh@58c25fa17da4db67f4dd1ed9d13f1f8677d88db8")
```

1. Run the package imports and helper definitions above the first simulation block. For Setting 3, stop before the first `n_size` assignment and skip to one of the two parallel blocks described below.
2. In the chosen block, set `method`, `rho` where applicable, and the other parameters described below. Set `simN <- 500` for each Setting 1 or 2 scenario and `Nsim <- 500` for each Setting 3 scenario. The replication count applies to each point on the horizontal axis.
3. Run the selected block from its parameter assignments through its plot definitions. In Settings 1 and 2, set a seed of your choice just before running the block if you want to repeat your run. The parallel Setting 3 blocks manage their own seeds.
4. Export the plots and, optionally, the summary data before running another block or changing scenarios. Each run reuses the plot and data object names.

```r
# Settings 1 and 2: change the filename prefix for each scenario.
ggplot2::ggsave("scenario-power.png", plot = pow1, width = 7, height = 6, dpi = 300)
ggplot2::ggsave("scenario-fdr.png", plot = fdp1, width = 7, height = 6, dpi = 300)
write.csv(df_long, "scenario-results.csv", row.names = FALSE)

# Setting 3: use a distinct prefix for each configuration and axis.
ggplot2::ggsave("scenario-power.png", plot = power_plot, width = 7, height = 6, dpi = 300)
ggplot2::ggsave("scenario-fdr.png", plot = fdr_plot, width = 7, height = 6, dpi = 300)
write.csv(summary_data, "scenario-results.csv", row.names = FALSE)
```

Simulated FDR is the mean of the false discovery proportion over replications. Simulated power is the mean proportion of nonnull hypotheses rejected. Fresh runs produce Monte Carlo estimates, so individual plotted values can vary.

## Correlation structures

| `method` | Construction and parameter |
| --- | --- |
| `"Equi"` | Compound symmetry. All off-diagonal correlations are `rho`. |
| `"AR"` | AR(1). Entry $(i,j)$ is $\rho^{|i-j|}$. |
| `"IAR"` | Inverse AR(1). Invert the AR(1) matrix and rescale it to a correlation matrix. |
| `"Cluster"` | Block diagonal, with a separate uniformly drawn within-block correlation for each block. Settings 1 and 2 use blocks of size five and draw within-block correlations from $[0,0.5]$. Setting 3 uses ten blocks and draws from $[0,0.7]$. |
| `"Sparse"` | Sparse symmetric random matrix adjusted to be positive definite and standardized to a correlation matrix. The mask cutoff is `0.1` in Settings 1 and 2 and `0.2` in Setting 3. |

For `Equi`, `AR`, and `IAR`, use `rho <- 0.3` or `rho <- 0.5` as specified below. The `Cluster` and `Sparse` branches have their own random generators; changing `rho` does not change those branches.

## Setting 1: Gaussian mean tests with known correlation

- **Varying test sizes.** Set `alpha <- 0.05` and use `d_size <- c(100, 150, 200, 250, 300)`. Each draw has 10% nonnull coordinates with mean `a <- 2`, with locations sampled without replacement. The correlation matrix is fixed for each dimension and scenario.
- **Varying null proportions.** Fix `p <- 100`. The vector `K` contains nonnull counts, so `K <- p * c(0.25, 0.20, 0.15, 0.10, 0.05)` corresponds to true-null proportions 0.75–0.95. Keep `a <- 2` and `alpha <- 0.05`.
- **Panel layout.** For Figure 1, run varying test sizes at `rho <- 0.3` with `method <- "AR"` in the top row and `method <- "IAR"` in the bottom row. Power is on the left and FDR on the right. Supplement Figures 2–3 use the dimension block for AR/IAR at `rho <- 0.5` and for Cluster/Sparse, respectively. Supplement Figures 4–6 use the null-proportion block for AR/IAR at `rho <- 0.3`, AR/IAR at `rho <- 0.5`, and Cluster/Sparse, respectively.

## Setting 2: regression variable selection

- **Varying test sizes.** Use `d_size <- c(100, 150, 200, 250, 300)`, `n_size <- d_size + 50`, and `alpha <- 0.05`. Sample 10% nonnull coefficients with coefficient `a <- 0.5` and generate Gaussian errors with variance `sig <- 2`. The script generates the design from the chosen Gaussian correlation model, generates the response, and normalizes the design columns before fitting. The two-sided marginal OLS tests use $n-d$ residual degrees of freedom.
- **Varying null proportions.** Fix `p <- 100` and `n <- 150`. To run the true-null grid displayed in the supplementary panels (0.75, 0.80, 0.85, 0.90, 0.95), set `K <- p * c(0.25, 0.20, 0.15, 0.10, 0.05)`. The saved block uses a different `K` vector; the exact historical configuration could not be recovered. The exported plots calculate the actual true-null proportions as `1 - K / p`. Keep `a <- 0.5`, `sig <- 2`, and `alpha <- 0.05`.
- **Panel layout.** For Figure 2, run varying test sizes with Cluster in the top row and Sparse in the bottom row. Power is on the left and FDR on the right. Supplement Figures 7–9 use the dimension block for Equi, AR, and IAR, with `rho <- 0.3` above `rho <- 0.5` in each figure. Supplement Figures 10–12 use the null-proportion block for those same structures and row settings. Supplement Figure 13 uses the null-proportion block for Cluster and Sparse.

### Methods and plot keys for Settings 1 and 2

Let $R$ be the correlation matrix of the Gaussian vector or of the regression coefficient estimates, and let $\tau_i = 1/(R^{-1})_{ii}$. The six GSBH variants use a common shift $s$. They divide the squared test statistic by $s$ and evaluate the corresponding $\chi^2_1$ or $F_{1,n-d}$ survival function. The step-up cutoffs are $r c$, where $c$ is the first cutoff calibrated to the target FDR. In terms of the tail transform $G_s(u) = S(s S^{-1}(u))$, the calibration sums $G_s(c)$ over coordinates with $s \leq \tau_i$, and $G_{\tau_i}(G_{s/\tau_i}(dc)/d)$ over the remaining coordinates, and sets the sum to `alpha`. SBH1 uses the coordinate-specific shifts $\tau_i$ with calibration $\sum_i G_{\tau_i}(c)=\alpha$.

| Plot ID | Label | Shift or comparator | Point |
| --- | --- | --- | --- |
| 1 | SBH1 | Coordinate-specific shifts | Black circle |
| 2 | SBH2 | Common eigenvalue shift | Red upward triangle |
| 3 | M1 | Minimum of $\tau_i$ | Green plus |
| 4 | M2 | Maximum of $\tau_i$ | Blue cross |
| 5 | M3 | Median of $\tau_i$ | Light-blue diamond |
| 6 | M4 | Arithmetic mean of $\tau_i$ | Purple downward triangle |
| 7 | M5 | Geometric mean of $\tau_i$ | Yellow square with cross |
| 8 | M6 | Harmonic mean of $\tau_i$ | Gray star |
| 9 | BH | Benjamini–Hochberg | Black diamond with plus |
| 10 | BY | Benjamini–Yekutieli | Red circle with plus |
| 11 | dBH | Dependence-adjusted BH | Green up/down triangles |
| 12 | dBY | Dependence-adjusted BY | Blue square with plus |

Internally, M1–M6 are numbered `SBH3`–`SBH8`. The `dbh` comparators use `dBH_mvgauss` in Setting 1 and `dBH_lm` in Setting 2, with `gamma = 1` for dBH and `gamma = NULL` for dBY.

The correlation-scale SBH2 shift is the smallest eigenvalue of $R$, as used in Setting 1. The regression script retains its implementation-specific SBH2 comparator, which takes the smallest eigenvalue of the inverse raw, unnormalized Gram matrix. For a regression design $Z$, the correlation-scale eigenvalue would instead come from `cov2cor(solve(crossprod(Z)))`. The six M1–M6 choices already use correlation-scale conditional variances.

## Setting 3: unknown correlation and known unit variances

Use the two figure-producing **parallel** blocks. In both, `fdr <- 0.05`, and `cb` is the simultaneous miscoverage probability $\beta$, with `0 < cb < fdr`. Use `cb <- 0.01` or `cb <- 0.0001`, corresponding to confidence levels 0.99 and 0.9999. Within each replicate, the Gaussian vector and Wishart matrix are generated independently. The plotted confidence-bound shifted BH method (`SLBH-Bon`) uses Bonferroni allocation `cb / d`, with first cutoff calibrated at `fdr - cb`. The other curves are ordinary BH (black circle) and BY (blue upward triangle). `SLBH-Bon` is the orange square.

| Parallel block | What varies | Configuration and seeds |
| --- | --- | --- |
| **Varying Test Sizes** after `Parallel Computation` | `relative_d_size = 100, 150, ..., 500`, with Wishart degrees of freedom `n = 1000` | At each `d`, hold the correlation matrix and the 10% signal locations fixed across replications. Nonnull means are 2. The setup seed is `1000L + scenario_id`, and the parallel replication seed is `100000L + scenario_id`. |
| **Varying Sample Sizes** | `relative_n_size = 400, 600, ..., 2000`, with `d = 200` | Hold the correlation matrix and the 10% signal locations fixed as `n` varies. Nonnull means are `2 * sqrt(n / mean(relative_n_size))`. The setup seed is `1000L`. The parallel seed `100000L` is reused across `n` to pair the Monte Carlo streams. |

Here `n` denotes Wishart degrees of freedom. Keep `n >= d` for every point. The earlier serial block explores additional confidence allocations.

- **Figure 3.** Use the parallel varying-test-size block with `rho <- 0.5` and `cb <- 0.01`. The columns are Equi, AR, and IAR. The top row is power and the bottom row is FDR.
- **Supplement Figures 14–18.** For each listed scenario, run both parallel blocks. In each row use power against `d` on the left, FDR against `d` in the middle, and power against `n` on the right. Figure 14 uses Equi/AR/IAR with `rho <- 0.3` and `cb <- 0.01`. Figure 15 uses Cluster/Sparse with `cb <- 0.01`. Figures 16 and 17 use Equi/AR/IAR with `rho <- 0.3` and `rho <- 0.5`, respectively, at `cb <- 0.0001`. Figure 18 uses Cluster/Sparse at `cb <- 0.0001`.

## Deterministic comparison of BH bounds

Run `bh_fdr_bound_comparison.R` in a separate R session. This calculation uses `alpha <- 0.05` and `dimension_grid <- c(50, 100, 250, 500)`. It sums the correlation-dependent terms $G_{\tau_i}(G_{\tau_i}^{-1}(\alpha)/d)$ over all coordinates and compares the result with the Benjamini–Yekutieli bound $\alpha\sum_{r=1}^d 1/r$. No Monte Carlo replications are used for this comparison.

| Supplement Figure 1 panel | Plot object | Settings |
| --- | --- | --- |
| (a) | `plot_AR` | AR(1), correlations 0.10, 0.25, 0.40, and 0.50 |
| (b) | `plot_Equi` | Compound symmetry, correlations 0.01, 0.05, 0.10, and 0.20 |
| (c) | `plot_block` | Block size/correlation pairs (5, 0.20), (10, 0.20), (10, 0.40), and (20, 0.40) |

The table in `results` has one row per dimension and correlation structure. Use `ggplot2::ggsave()` with the corresponding plot object to export each panel.

In these comparisons, weak dependence generally yields a lower correlation-dependent bound than BY. At stronger dependence the ordering can reverse, for example with AR(1) correlation 0.50 at larger dimensions. The equicorrelation panel labeled `Equi_rho_020` evaluates `rho = 0.20`.
