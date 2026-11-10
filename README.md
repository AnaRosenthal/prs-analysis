# prs-analysis

Analysis scripts for the polygenic risk score (PRS) results produced by the pipeline
[prs-mendel-nf](https://github.com/AnaRosenthal/prs-mendel-nf). They were written for a master's thesis in bioinformatics and cover what happens after the pipeline: the distribution of the PRS, the comparison
between groups and some checks of the pipeline runs.

The genotype data and the results of the real cohorts are confidential (genetic and health data) and are
**not** included in this repository. The scripts print only aggregated numbers. The figures show one point
per sample, so the `output/` folders are ignored by git and the figures are not published.

## Contents

    environment.yml             conda environment (Python 3.12 and pinned library versions)
    depression_cohort/
        prs_analysis.py         depression group vs controls: statistics and figures
    workforce_cohort/
        prs_normality.py        distribution of the PRS in a population sample without selection
    pipeline_checks/
        compare_runs.py         checks that two runs of the pipeline give the same PRS
        genotype_composition.sh genotype composition of genotyped and imputed variants (SNPs)
        resources_summary.py    memory and time per process type from a Nextflow trace

## Environment

    conda env create -f environment.yml
    conda activate prs-analysis

The scripts were tested with Python 3.12.

## Usage

Every script takes its inputs as arguments and writes its figures to an `output/` folder next to the script.
They read the PRS from `pgsc_calc/results/<sampleset>/score/aggregated_scores.txt.gz` inside the results folder
of each pipeline run.

### depression_cohort/prs_analysis.py

    python3 depression_cohort/prs_analysis.py RESULTS_DIR CASE_CONTROL_FILE

- `RESULTS_DIR`: folder with one sub-folder per pipeline run. The script expects these runs:
  `depression-cohort_PGS003333_r2-0.3` (primary analysis, fixed before looking at the groups),
  `depression-cohort_PGS003333_r2-0.8` (sensitivity analysis). The script also reads the runs
  `depression-cohort_PGS002759_r2-0.3` and `depression-cohort_PGS002759_r2-0.8`, which were preliminary
  and are not used in the thesis.
- `CASE_CONTROL_FILE`: CSV file with two columns, `controls` and `depression`, with one sample ID per row
  (the columns can have different lengths).

The PRS is converted to a z-score within the cohort. The script reports the difference between groups
(Cohen's d and Welch t-test), the AUC with a bootstrap 95% confidence interval and, for the primary
analysis, a permutation p-value. The figures show the individual samples with the group mean and
standard deviation, and the ROC curves.

### workforce_cohort/prs_normality.py

    python3 workforce_cohort/prs_normality.py RUN_FOLDER SCORE_ID

- `RUN_FOLDER`: results folder of one pipeline run on the population sample (for example
  `results/normal-cohort_PGS003333_r2-0.3`).
- `SCORE_ID`: name of the score (for example `PGS003333`), only used to name the figure.

It checks whether the PRS follows a normal distribution: histogram with the normal curve, Q-Q plot,
skewness, kurtosis, Shapiro-Wilk test, observed and expected number of samples per interval of the z-score,
and the same statistics without the highest value.

### pipeline_checks/

    python3 pipeline_checks/compare_runs.py RUN_A RUN_B SAMPLESET
    python3 pipeline_checks/resources_summary.py TRACE_FILE
    bash pipeline_checks/genotype_composition.sh IMPUTED_FILTERED_VCF

- `compare_runs.py` compares the PRS of two runs on the same data (`RUN_A` and `RUN_B` are their results
  folders, `SAMPLESET` is the cohort name of the samplesheet). Two clean runs must give identical scores.
- `resources_summary.py` summarises a Nextflow trace file: number of tasks, maximum memory and time per
  process type. It also works with the trace of the child pgsc_calc pipeline.
- `genotype_composition.sh` compares the genotype composition of genotyped and imputed variants in the
  imputed and filtered VCF file of a results folder (`IMPUTED_FILTERED_VCF`). It reports counts and percentages
  for all variants and for SNPs only, plus the mean imputation R2 of the imputed variants. With indels
  included, `bcftools stats` counted fewer genotypes than records multiplied by samples, so the SNP-only
  figures are the ones to use. Only aggregated values are printed. Requires `bcftools`.
- The results folders of the workforce cohort still use the prefix `normal-cohort`, the name used when the
  analyses were run; they were not renamed.

## Licence

MIT licence, see the file `LICENSE`.
