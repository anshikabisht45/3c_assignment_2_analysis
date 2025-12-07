# Cell Count Dose-Response Analysis

This project summarizes a small cell-count experiment and demonstrates how to compute common statistical summaries and inference tests in Python (`pandas`, `scipy`, `statsmodels`). All measurements are in thousands of cells.

## Dataset
- 4 experimental groups: Control, 0.1 mg/mL, 0.5 mg/mL, 1.0 mg/mL
- 5 replicates per group (balanced design)
- Stored directly in `3c.py` as Python lists.

## Running the Notebook-Style Script
```bash
python 3c.py
```
The script prints the dataset and the results of each analysis block.

## Statistical Concepts Covered

### 1. Descriptive Statistics
`pandas.DataFrame.describe()` plus explicit medians and ranges summarize:
- **Central tendency** (`mean`, `median`)
- **Dispersion** (`std`, `min`, `max`, `range`)
- **Quartiles** (25%, 50%, 75%)
These give a quick sense of how each treatment changes the cell counts before performing formal tests.

### 2. One-Way ANOVA
We test whether the four dose groups have equal means using `scipy.stats.f_oneway`.
- **Null hypothesis (H0):** all group means are equal.
- **Alternative (H1):** at least one group mean differs.
- **F-statistic:** ratio of between-group to within-group variance.
- **p-value:** probability of observing an F at least this large if H0 is true.
When the p-value < 0.05 we reject H0, concluding the dose matters.

### 3. Tukey HSD Post-Hoc Test
If the one-way ANOVA is significant, Tukey’s Honest Significant Difference test compares every pair of groups while controlling the family-wise error rate.
- Reports mean differences, adjusted p-values, and whether to **reject** equality.
- Interpretation lines list which specific dose pairs differ.

### 4. Two-Way ANOVA (Group × Replicate)
A linear model (`statsmodels` OLS + `anova_lm`) treats:
- **Factor A:** Group (dose)
- **Factor B:** Replicate index (blocks)
This checks whether replicate-specific noise systematically affects counts alongside treatment. The Type-II ANOVA table shows sum of squares, degrees of freedom, F, and p-values for each factor.

### 5. Non-Parametric Kruskal–Wallis Test
Because ANOVA assumes normality/homoscedasticity, we also run `scipy.stats.kruskal` on the same groups.
- Rank-based test comparing median distributions.
- Useful as a robustness check when normality is doubtful or sample sizes are tiny (as here with n=5).
- Output includes the H statistic and p-value with interpretation.

### 6. Central Limit Theorem Demonstration
To illustrate how sample means approach normality, we:
1. Pool all observations.
2. Draw bootstrap samples (with replacement) of sizes 2, 3, and 5.
3. Record the distribution of sample means for 1,000 draws each.
`describe()` and `skew()` show that, as sample size increases, the sampling distribution becomes tighter and more symmetric, highlighting the CLT intuition.

## Dependencies
- Python 3.11+
- pandas
- numpy
- scipy
- statsmodels

Install them with:
```bash
pip install pandas numpy scipy statsmodels
```

## Extending the Analysis
- Replace the hard-coded lists with CSV import for larger studies.
- Add visualization (boxplots, QQ-plots) to inspect assumptions.
- Increase bootstrap draws or include confidence intervals for effect sizes.

