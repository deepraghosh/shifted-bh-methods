# Generalized shifted Benjamini–Hochberg methods

R code for the simulations, analytic FDR-bound comparisons, and real-data analysis in our work on two-sided Gaussian mean testing and Gaussian regression.

| Folder | Contents |
| --- | --- |
| [simulations](simulations/README.md) | Three Gaussian simulation settings, a deterministic comparison of the ordinary BH FDR bounds, and the parameters for the figures. |
| [data-analysis](data-analysis/README.md) | Protease-inhibitor analysis, input sources, preprocessing, and commands for the two nominal levels. |

## Generalized shifted BH

The generalized shifted Benjamini–Hochberg (GSBH) method tests many two-sided hypotheses at a target false discovery rate (FDR). Let $R$ be the correlation matrix for the Gaussian test vector or regression coefficient estimators. For coordinate $i$, the conditional variance on the correlation scale is $\tau_i = 1/(R^{-1})_{ii} = 1-R_i^2$, where $R_i^2$ is the squared multiple correlation with the other coordinates.

The six common-shift versions use one scalar $\tau$ for all hypotheses. If $P_i$ is the marginal two-sided $p$-value, write $G_s(u)=\bar F(s\,\bar F^{-1}(u))$, where $\bar F$ is the survival function for the squared marginal test statistic on its chosen scale. The shifted value is $\widetilde P_i=G_\tau^{-1}(P_i)$. Equivalently, apply the same marginal survival function to the squared test statistic divided by $\tau$. The procedure sorts the shifted values and uses linear cutoffs $r c$, where $r$ is the rejection rank and $c$ is calibrated for the target $\alpha$ using the $\tau_i$'s. If $\tau\leq\min_i\tau_i$, then $c=G_\tau^{-1}(\alpha/d)$ for $d$ tests. Positive tail dependence under the null gives the FDR contribution bound used in the calibration.

| Label in the work | Common shift $\tau$ | Internal script label |
| --- | --- | --- |
| M1 | Minimum of the $\tau_i$'s | SBH3 |
| M2 | Maximum | SBH4 |
| M3 | Median | SBH5 |
| M4 | Arithmetic mean | SBH6 |
| M5 | Geometric mean | SBH7 |
| M6 | Harmonic mean | SBH8 |

SBH1 uses coordinate-specific shifts $\tau_i$. The SBH2 comparator uses a common spectral shift. See the [simulation guide](simulations/README.md) for the benchmark implementation inherited by the regression scripts. The other comparisons in Settings 1 and 2 and in the application are BH, Benjamini–Yekutieli (BY), dependence-adjusted BH (dBH), and dependence-adjusted BY (dBY).

In Setting 3, the correlation matrix is unknown, the marginal variances are one, and an independent Wishart matrix supplies simultaneous lower bounds $L_i$ on the conditional variances. The confidence-bound shifted rule uses those coordinate-specific $L_i$'s to shift and calibrate the tests. It spends part of $\alpha$ on the possibility that one or more confidence bounds fail to cover. It is compared with BH and BY.

## Start here

1. Install the R packages listed in the folder guides. The scripts were checked using R 4.5.1. The benchmark calls use the [dbh R package](https://github.com/lihualei71/dbh).
2. For a simulation, run the function definitions and the scenario block specified in the [simulation guide](simulations/README.md). Set the replication count to **500** for each configuration and export its plot objects before moving to the next scenario.
3. For the deterministic bound plots, run `Rscript simulations/bh_fdr_bound_comparison.R` from the root. It compares the correlation-dependent bound for ordinary BH with the dependence-free BY bound.
4. For the real-data analysis, follow the input and run commands in the [data analysis guide](data-analysis/README.md).

The simulation line charts display empirical power and FDR as the number of hypotheses, null proportion, or independent Wishart degrees of freedom varies. Fresh random draws can move individual points. The representative checks showed similar power patterns, with more variability in empirical FDR. Exact random seeds were not recorded for the original unseeded runs. The available seeded Setting 3 blocks retain their explicit seeds. The analytic bound comparisons are deterministic. The real-data bars count selected positions on and off an external reference panel.
