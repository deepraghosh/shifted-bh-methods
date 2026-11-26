# HIV-1 protease inhibitor analysis

`real_data.R` compares SBH1, SBH2, M1–M6, BH, BY, dBH, and dBY separately for APV, ATV, IDV, LPV, NFV, RTV, and SQV. Run the analysis at both nominal FDR levels, 0.05 and 0.01.

Use R and the `dbh` package. The script was checked with R 4.5.1 and `dbh` 0.1.0 at commit `58c25fa17da4db67f4dd1ed9d13f1f8677d88db8`. One installation option, if the package is unavailable locally, is:

```r
install.packages("remotes")
remotes::install_github("lihualei71/dbh@58c25fa17da4db67f4dd1ed9d13f1f8677d88db8")
```

Download the two official Stanford HIVDB files and save them under the names below. The script reads local paths, and this repository does not include the data.

| Save as | Source |
|---|---|
| `inputs/PI_DATA.txt` | [Protease inhibitor genotype and phenotype data](https://hivdb.stanford.edu/_wrapper/pages/published_analysis/genophenoPNAS2006/DATA/PI_DATA.txt) |
| `inputs/PI_NP_TSM.tsv` | [PI-class treatment-selected mutation panel](https://hivdb.stanford.edu/_wrapper/pages/published_analysis/genophenoPNAS2006/MUTATIONLISTS/NP_TSM/PI) |

From the repository root, run:

```sh
Rscript data-analysis/real_data.R 0.05 inputs/PI_DATA.txt inputs/PI_NP_TSM.tsv results/real-data
Rscript data-analysis/real_data.R 0.01 inputs/PI_DATA.txt inputs/PI_NP_TSM.tsv results/real-data
```

Each command creates a CSV and a seven-page PDF named `pi_resistance_alpha_0.05.*` or `pi_resistance_alpha_0.01.*`. The CSV reports the sample size, number of tested features, and number of selected features for each method and drug. It also reports counts of distinct selected protease positions on and off the PI-class treatment-selected mutation (TSM) panel. Multiple selected features can map to the same position. The panel is an external benchmark based on treatment history across a class of drugs. Its membership does not determine the truth of an individual drug's regression hypotheses, so the on-panel and off-panel counts describe agreement with the panel.

| Figure in the work | Nominal FDR | Panels in order |
| --- | --- | --- |
| Main Figure 4 | 0.05 | APV, NFV, SQV, IDV |
| Supplement Figure 19 | 0.05 | ATV, LPV, RTV |
| Supplement Figure 20 | 0.01 | APV, NFV, SQV, IDV |
| Supplement Figure 21 | 0.01 | ATV, LPV, RTV |

The plotting command produces one page per drug. Select and arrange the pages in the order shown above when assembling a multipanel figure. In the checked APV run at 0.05, `n = 484` and `p = 164`.

The analysis follows the drug-by-drug preprocessing described in [Barber and Candès (2015), Section 4](https://doi.org/10.1214/15-AOS1337). For each drug, it drops samples without a measured response, takes the log of the fold-increase in resistance, represents distinct position and mutation pairs as binary predictors, and retains predictors present in at least three of the drug's samples. The implementation screens the raw genotype fields for the expected format before making the design. Within each drug, it drops all columns in a duplicate or near-duplicate group as defined by a correlation within `1e-4` of 1, then normalizes the remaining columns to unit Euclidean norm.

To reproduce this analysis, the script retains its historical SBH2 shift: the smallest eigenvalue of the inverse Gram matrix of the drug's filtered, unnormalized design. This differs from the shift defined as the smallest eigenvalue of the coefficient correlation matrix. The dBH and dBY calls retain the `dbh` intercept convention. The shifted, BH, and BY procedures use the original no-intercept regression calculations, with the original harmonic-number approximation in the BY comparison.
