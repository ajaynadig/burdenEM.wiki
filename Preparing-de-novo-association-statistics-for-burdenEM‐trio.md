### Overview

burdenEM-trio operates on gene-wise de novo burden association statistics, and expects the following columns:

`case_count`: The observed number of mutations

`case_rate`: The mutation rate

`N`: The sample size (number of trios, not the number of individuals)

Briefly, burdenEM uses `case_rate` and `N` to estimate the expected number of mutations, uses this expectation to compute a rate ratio, and then estimates the distribution of rate ratios across genes.

### Mutation rates

Calibration of burdenEM estimates crucially depends on calibration of mutation rates. Gene-wise mutation rates can be computed from many sources, including [gnomAD](https://gnomad.broadinstitute.org/). For a given burden mask, the mutation rate is equal to the sum of variant-wise mutation rates for all variants included in the burden mask. 

Mutation rates may be miscalibrated due to technical reasons (mismatch in burden mask definition between variant calling and mutation rate estimation, issues with variant calling, etc) as well as biological reasons (clonal expansion in sperm). A simple way to rule out most sources of miscalibration is running burdenEM on synonymous variants and confirming that the mutational variance is close to 0. This analysis does not account for effects that are specific to non-synonymous variants, such as PTVs that cause clonal expansions in sperm; this can be addressed by running burdenEM in controls and confirming that the mutational variance is close to 0.

