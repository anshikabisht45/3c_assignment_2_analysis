import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm
from statsmodels.stats.multicomp import pairwise_tukeyhsd

# Cell counts in thousands
control = [35, 33, 34, 36, 35]
dose_0_1 = [40, 42, 41, 39, 40]
dose_0_5 = [45, 44, 46, 45, 47]
dose_1_0 = [50, 52, 51, 53, 54]

# Create DataFrame
df = pd.DataFrame({
	"Control": control,
	"0.1 mg/mL": dose_0_1,
	"0.5 mg/mL": dose_0_5,
	"1.0 mg/mL": dose_1_0
})

df_with_rep = df.copy()
df_with_rep["Replicate"] = np.arange(1, len(df_with_rep) + 1)
long_df = df_with_rep.melt(id_vars="Replicate", var_name="Group", value_name="CellCount")

print("Dataset:")
print(df)
# Multiply "=" by 60 to draw a simple divider line for readability.
print("\n" + "="*60)
print("Descriptive Statistics:")
print(df.describe())

# Another divider for the next block of statistics.
print("\n" + "="*60)
print("Median:")
print(df.median())

# Divider before showing ranges per group.
print("\n" + "="*60)
print("Range:")
print(df.max() - df.min())

# ---- One-way ANOVA across dose groups ----
print("\n" + "="*60)
print("One-way ANOVA (Group effect):")
f_stat, p_val = stats.f_oneway(
	df["Control"],
	df["0.1 mg/mL"],
	df["0.5 mg/mL"],
	df["1.0 mg/mL"],
)
print(f"F = {f_stat:.3f}, p-value = {p_val:.4f}")

if p_val < 0.05:
	print("\nPost-hoc Tukey HSD (alpha = 0.05):")
	tukey = pairwise_tukeyhsd(endog=long_df["CellCount"], groups=long_df["Group"], alpha=0.05)
	print(tukey.summary())
	result_df = pd.DataFrame(tukey.summary().data[1:], columns=tukey.summary().data[0])
	significant_pairs = result_df[result_df["reject"] == "True"]
	if not significant_pairs.empty:
		print("\nInterpretation: the following group pairs differ significantly ->")
		for _, row in significant_pairs.iterrows():
			print(f" - {row['group1']} vs {row['group2']} (p-adj={row['p-adj']})")
	else:
		print("\nTukey test did not flag any specific pair despite overall ANOVA significance.")
else:
	print("\nANOVA not significant; skipping post-hoc tests.")

# ---- Two-way ANOVA: group and replicate effects ----
model = ols("CellCount ~ C(Group) + C(Replicate)", data=long_df).fit()
anova_results = anova_lm(model, typ=2)

print("\n" + "="*60)
print("Two-way ANOVA (Group & Replicate):")
print(anova_results)

# ---- Non-parametric test (Kruskal-Wallis) ----
print("\n" + "="*60)
print("Kruskal-Wallis (non-parametric group comparison):")
h_stat, p_kw = stats.kruskal(
	df["Control"],
	df["0.1 mg/mL"],
	df["0.5 mg/mL"],
	df["1.0 mg/mL"],
)
print(f"H = {h_stat:.3f}, p-value = {p_kw:.4f}")
if p_kw < 0.05:
	print("Interpretation: reject equal medians; at least one group differs without assuming normality.")
else:
	print("Interpretation: fail to reject equal medians under the rank-based test.")

# ---- Central Limit Theorem demonstration ----
all_counts = df.to_numpy().ravel()

def sample_mean_distribution(sample_size: int, draws: int = 1000) -> pd.Series:
	"""Return the sampling distribution of the mean via bootstrap draws."""
	samples = np.random.choice(all_counts, size=(draws, sample_size), replace=True)
	return pd.Series(samples.mean(axis=1))

for n in (2, 3, 5):
	print("\n" + "="*60)
	print(f"CLT demo (sample size = {n}):")
	dist = sample_mean_distribution(n)
	print(dist.describe())
	print("Skewness approximately:", dist.skew())
