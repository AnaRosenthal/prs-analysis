"""Descriptive PRS analysis: distribution and case/control comparison.

Prints only aggregated numbers. Individual values appear only inside the figures.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # save figures to files, no window
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

RESULTS = Path(sys.argv[1])  # folder with one sub-folder per pipeline run
META = Path(sys.argv[2])     # file with the case/control groups
OUT = Path(__file__).resolve().parent / "output"
OUT.mkdir(parents=True, exist_ok=True)

RUNS = [
    "depression-cohort_PGS003333_r2-0.3",  # primary analysis, fixed before looking at cases and controls
    "depression-cohort_PGS003333_r2-0.8",
    "depression-cohort_PGS002759_r2-0.3",
    "depression-cohort_PGS002759_r2-0.8",
]
PRIMARY = RUNS[0]
N_BOOT = 5000
N_PERM = 20000
rng = np.random.default_rng(2026)

# 1. Case and control labels
meta = pd.read_csv(META)
assert meta.shape[1] == 2, f"Expected 2 columns, found {meta.shape[1]}"
case_col = [c for c in meta.columns if c.strip().lower().startswith("depression")]
control_col = [c for c in meta.columns if c.strip().lower().startswith("control")]
assert len(case_col) == 1 and len(control_col) == 1, "Could not identify the case and control columns"
cases = set(meta[case_col[0]].dropna().astype(str).str.strip())
controls = set(meta[control_col[0]].dropna().astype(str).str.strip())
assert not (cases & controls), "Some samples are in both lists"
print(f"Metadata file: {len(cases)} cases, {len(controls)} controls")

# 2. Scores of each run (column 3 = sample id, column 5 = SUM, as in the earlier checks)
def read_scores(run):
    path = RESULTS / run / "pgsc_calc/results/depression-cohort/score/aggregated_scores.txt.gz"
    df = pd.read_csv(path, sep="\t", usecols=[2, 4])
    df.columns = ["IID", "SUM"]
    df["IID"] = df["IID"].astype(str).str.strip()
    assert df["IID"].is_unique, f"Repeated sample ids in {run}"
    return df.set_index("IID")["SUM"]

scores = {run: read_scores(run) for run in RUNS}
ids = sorted(set.intersection(*[set(s.index) for s in scores.values()]))
n_cases = sum(i in cases for i in ids)
n_controls = sum(i in controls for i in ids)
print(f"Scored samples: {len(ids)} ({n_cases} cases, {n_controls} controls, "
      f"{len(ids) - n_cases - n_controls} in neither list)")
assert len(ids) == n_cases + n_controls, "Some scored samples are not in the metadata file"

y = np.array([1 if i in cases else 0 for i in ids])  # 1 = case, 0 = control
z = {}  # PRS as z-score within the cohort
for run, s in scores.items():
    s = s.loc[ids]
    z[run] = ((s - s.mean()) / s.std(ddof=1)).to_numpy()

# 3. Statistics
def auc(a, b):
    """Probability that a random case scores higher than a random control."""
    diff = a[:, None] - b[None, :]
    return np.mean((diff > 0) + 0.5 * (diff == 0))

def cohen_d(a, b):
    pooled = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (a.mean() - b.mean()) / pooled

def bootstrap_ci(stat, a, b):
    values = [stat(rng.choice(a, len(a)), rng.choice(b, len(b))) for _ in range(N_BOOT)]
    return np.percentile(values, [2.5, 97.5])

print()
print("run: mean z cases / controls | Cohen d [95% CI] | AUC [95% CI]")
for run in RUNS:
    a, b = z[run][y == 1], z[run][y == 0]
    d_lo, d_hi = bootstrap_ci(cohen_d, a, b)
    u_lo, u_hi = bootstrap_ci(auc, a, b)
    print(f"{run.replace('depression-cohort_', '')}: {a.mean():.2f} / {b.mean():.2f} | "
          f"{cohen_d(a, b):.2f} [{d_lo:.2f}, {d_hi:.2f}] | {auc(a, b):.2f} [{u_lo:.2f}, {u_hi:.2f}]")

# Permutation test, primary analysis only
a, b = z[PRIMARY][y == 1], z[PRIMARY][y == 0]
observed = abs(auc(a, b) - 0.5)
pool = z[PRIMARY].copy()
extreme = 0
for _ in range(N_PERM):
    rng.shuffle(pool)
    extreme += abs(auc(pool[:len(a)], pool[len(a):]) - 0.5) >= observed - 1e-12
p_value = (extreme + 1) / (N_PERM + 1)
print(f"\nPrimary analysis ({PRIMARY.replace('depression-cohort_', '')}): "
      f"AUC = {auc(a, b):.2f}, permutation p-value (two-sided) = {p_value:.3f}")

# 4. Figures (dot plots with mean and SD, ROC curves; one file per score, plus one comparing the two scores)
try:
    from scipy import stats
except ImportError:
    stats = None
    print("\nscipy is not installed: t-tests skipped")

p_welch = {}
if stats is not None:
    print("\nWelch t-test, cases vs controls:")
    for run in RUNS:
        a, b = z[run][y == 1], z[run][y == 0]
        p_welch[run] = stats.ttest_ind(a, b, equal_var=False).pvalue
        print(f"{run.replace('depression-cohort_', '')}: p = {p_welch[run]:.3f}")

def roc_points(a, b):
    thresholds = np.sort(np.unique(np.concatenate([a, b])))[::-1]
    fpr = [0.0] + [np.mean(b >= t) for t in thresholds]
    tpr = [0.0] + [np.mean(a >= t) for t in thresholds]
    return fpr, tpr

all_z = np.concatenate(list(z.values()))
top = all_z.max()  # the means and the p-value bracket are drawn above the highest point

for score in ["PGS003333", "PGS002759"]:
    fig, axes = plt.subplots(2, 2, figsize=(10, 9))
    for column, r2 in enumerate(["0.3", "0.8"]):
        run = f"depression-cohort_{score}_r2-{r2}"
        a, b = z[run][y == 1], z[run][y == 0]

        ax = axes[0, column]  # dots = samples, black line = group mean, bars = +/- 1 SD
        for position, values, color in [(0, b, "tab:blue"), (1, a, "tab:orange")]:
            ax.scatter(position + rng.uniform(-0.15, 0.15, len(values)), values, color=color,
                       alpha=0.75, s=30, edgecolor="white", linewidth=0.5, zorder=2)
            ax.hlines(values.mean(), position - 0.25, position + 0.25, color="black", linewidth=2.5, zorder=3)
            ax.errorbar(position, values.mean(), yerr=values.std(ddof=1), fmt="none",
                        ecolor="black", capsize=6, linewidth=1.5, zorder=3)
            ax.text(position, top + 0.1, f"{values.mean():.2f}", ha="center", va="bottom")
        if run in p_welch:
            label = "n.s." if p_welch[run] >= 0.05 else "p < 0.05"
            bracket = top + 0.75
            ax.plot([0, 0, 1, 1], [bracket - 0.1, bracket, bracket, bracket - 0.1], color="black", linewidth=1)
            ax.text(0.5, bracket + 0.05, f"Welch t-test p = {p_welch[run]:.2f} ({label})", ha="center", va="bottom")
        ax.axhline(0, color="lightgrey", linestyle=":", zorder=0)
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylim(all_z.min() - 0.3, top + 1.5)
        ax.set_xticks([0, 1])
        ax.set_xticklabels([f"controls (n = {len(b)})", f"depression (n = {len(a)})"])
        ax.set_ylabel("PRS (z-score within the cohort)")
        ax.set_title(f"{score}, R2 threshold {r2}")
        ax.spines[["top", "right"]].set_visible(False)

        ax = axes[1, column]  # ROC curve
        fpr, tpr = roc_points(a, b)
        ax.plot(fpr, tpr)
        ax.plot([0, 1], [0, 1], linestyle="--", color="grey")
        ax.set_xlabel("False positive rate (controls)")
        ax.set_ylabel("True positive rate (depression)")
        ax.set_title(f"ROC curve, AUC = {auc(a, b):.2f}")
        ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / f"prs_{score}.png", dpi=200)

x_values, other_values = z[RUNS[0]], z[RUNS[2]]
fig, ax = plt.subplots(figsize=(5, 5))
ax.scatter(x_values, other_values, s=30, alpha=0.75)
ax.set_xlabel("PGS003333 (z-score)")
ax.set_ylabel("PGS002759 (z-score)")
ax.set_title(f"R2 0.3, Pearson r = {np.corrcoef(x_values, other_values)[0, 1]:.3f}")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
fig.savefig(OUT / "prs_score_vs_score.png", dpi=200)
print(f"\nFigures saved in {OUT}")
