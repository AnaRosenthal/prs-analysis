import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

run_folder = sys.argv[1]  # results folder of one pipeline run
score_id = sys.argv[2]    # only used to name the figure
scores_file = (run_folder +
               "/pgsc_calc/results/normal-cohort/score/aggregated_scores.txt.gz")
out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "output")
os.makedirs(out_dir, exist_ok=True)

# Read the scores and standardise within the cohort (z-score)
df = pd.read_csv(scores_file, sep=r"\s+")
raw = df["SUM"].to_numpy()
z = (raw - raw.mean()) / raw.std(ddof=1)

# Print aggregate statistics only
print("n samples:", len(raw))
print("raw SUM: mean %.4f  sd %.4f  min %.4f  max %.4f"
      % (raw.mean(), raw.std(ddof=1), raw.min(), raw.max()))
print("z: min %.2f  max %.2f" % (z.min(), z.max()))
print("skewness %.3f  excess kurtosis %.3f" % (stats.skew(z), stats.kurtosis(z)))
w, p = stats.shapiro(z)
print("Shapiro-Wilk W %.4f  p %.3f" % (w, p))
print("samples with |z| > 2:", int((abs(z) > 2).sum()),
      " |z| > 3:", int((abs(z) > 3).sum()))

# Figure: histogram with normal curve (left) and Q-Q plot (right)
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))

lo = min(-4, z.min() - 0.5)
hi = max(4, z.max() + 0.5)
x = np.linspace(lo, hi, 200)
axes[0].hist(z, bins=12, density=True, color="#9ecae1", edgecolor="white")
axes[0].plot(x, stats.norm.pdf(x), color="black", linewidth=1.5)
axes[0].set_xlim(lo, hi)
axes[0].set_xlabel("PRS (z-score)")
axes[0].set_ylabel("Density")

stats.probplot(z, dist="norm", plot=axes[1])
axes[1].set_title("")
axes[1].set_xlabel("Theoretical quantiles")
axes[1].set_ylabel("Observed z-scores")

for ax in axes:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

fig.tight_layout()
fig.savefig(out_dir + "/prs_normality_" + score_id + ".png", dpi=300)

# Observed vs expected number of samples per interval of z
edges = [-np.inf, -2, -1.5, -1, -0.5, 0, 0.5, 1, 1.5, 2, 3, np.inf]
observed, _ = np.histogram(z, bins=edges)
expected = len(z) * np.diff(stats.norm.cdf(edges))
print("interval        observed  expected")
for i in range(len(observed)):
    print("%5s to %-5s %8d %9.1f" % (edges[i], edges[i + 1], observed[i], expected[i]))

# Sensitivity: same shape statistics without the highest value
trimmed = np.sort(raw)[:-1]
w2, p2 = stats.shapiro(trimmed)
print("without the highest value: n %d  skewness %.3f  excess kurtosis %.3f  Shapiro p %.3f"
      % (len(trimmed), stats.skew(trimmed), stats.kurtosis(trimmed), p2))
