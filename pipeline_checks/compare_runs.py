"""Compare the PRS of two runs of the pipeline on the same data.

Usage: python3 compare_runs.py RUN_A RUN_B SAMPLESET
  RUN_A, RUN_B: results folders of the two runs
  SAMPLESET:    cohort name in the samplesheet (for example depression-cohort)
Only aggregate numbers are printed.
"""
import sys
import numpy as np
import pandas as pd

run_a, run_b, sampleset = sys.argv[1], sys.argv[2], sys.argv[3]
tail = "/pgsc_calc/results/" + sampleset + "/score/aggregated_scores.txt.gz"
old = pd.read_csv(run_a + tail, sep=r"\s+")
new = pd.read_csv(run_b + tail, sep=r"\s+")

# Match samples by IID and compare the raw scores
both = old.merge(new, on="IID", suffixes=("_old", "_new"))
diff = (both["SUM_old"] - both["SUM_new"]).abs()
print("samples in A / B / matched by IID:", len(old), len(new), len(both))
print("max absolute difference in SUM: %.3g" % diff.max())
print("Pearson correlation: %.6f" % np.corrcoef(both["SUM_old"], both["SUM_new"])[0, 1])
print("identical SUM values:", int((diff == 0).sum()))
