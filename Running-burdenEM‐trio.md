# Overview

burdenEM estimates the distribution of de novo association statistics (rate ratios) across genes.

Sample command:

```
burdenEM_output <- burdenEM(input_data = input_df,
                     features = features
                     prevalence = 0.023)
```

## Additional inputs

### `features`

(Matrix; default = NULL) A matrix of mutually exclusive binary gene annotations. The burdenEM-trio analysis is stratified by these annotations. **It is *essential* to include the annotations in the table provided in `example/baseline_model.txt`, which contains six annotations based on constraint (loss-of-function observed over expected upper fraction, LOEUF, from gnomAD v4) and mutation rate (based on cumulative mutation rates across all variant classes in the ASC data, with a mutation rate correction factor applied as described in the burdenEM-trio manuscript)**. At present, burdenEM-trio cannot accommodate overlapping annotations.

### `component_endpoints`

(Numeric vector; default = NULL) burdenEM-trio fits a mixture model where the components are uniform distributions with one extremum at zero; `component_endpoints` specifies the other extremum for the mixture components, in units of log rate ratio. By default, burdenEM-trio will choose component extrema that are logarithmically spaced between zero and the reciprocal of the prevalence, which is the theoretical maximum of the rate ratio. You may consider specifying different component endpoints, particularly if you believe the specified prevalence may be overestimated (in which case you can include component endpoints greater than the reciprocal of the prevalence), or if you would like to model protective effects (in which case you would include components with negative endpoints).

### `no_cpts`

(Numeric; default = 10) The number of components included in the burdenEM-trio mixture distribution. Increasing this number may improve model fit, and will increase runtime.

### `grid_size`

(Numeric; default = 10) At various points, burdenEM-trio integrates a function over the uniform mixture components using a grid approximation. `grid_size` specifies the number of points in this grid, with larger numbers corresponding to a more fine-grained approximation.

### `mutvar_est`

(Logical; default = TRUE) Whether to estimate mutational variances.

### `max_iter`

(Numeric; default = 10000) The maximum number of iterations in the main EM algorithm. This is the number of iterations that will be run if the convergence criterion set by `tol` is not met.

### `#max_iter_boot`

(Numeric; default = 1000) The maximum number of iterations in the bootstrap EM algorithm. This is the number of iterations that will be run if the convergence criterion set by `tol` is not met. This number is chosen to be smaller than `max_iter` by default because the bootstrap EM algorithm is initialized at the main EM algorithm estimate.

### `tol`

(Numeric; default = 1e-6) When the proportional change in log likelihood is less than `tol`, the EM algorithm will stop.

### `prevalence`

(Numeric; default = NULL) The prevalence of the phenotype. The prevalence is used to choose default component endpoints, estimate mutational variance, and estimate effective penetrance.

### `bootstrap`

(logical; default = TRUE) Whether to bootstrap the burdenEM-trio model, as well as downstream estimates such as mutational variance.

### `n_boot`

(Numeric; default = 100) The number of bootstrap iterations.

### `bootstrap_samples`

(Matrix; default = NULL) User specified indices for bootstrap samples, a matrix with `n_boot` columns and number of rows equal to the number of genes, where each column contains indices resampled with replacement. This argument can be useful when you want to preserve bootstrap samples across analyses of several burden masks.

### `null_sim`

(logical; default = TRUE) If `TRUE`, burdenEM-trio samples counts from the null model (i.e. based on mutation rate and N) and fits the burdenEM-trio model to this simulated data. This is useful for assessing the calibration of the burdenEM-trio method, and can be used to generate empirical null distributions for features of interest.

### `n_null`

(logical; default = 100) The number of null simulations to run.

### `return_likelihood` 

(logical; default = TRUE) Whether to return the likelihood of the data under the fitted burdenEM model.

### `estimate_posteriors`

(logical; default = FALSE) Whether to compute posterior rate ratio estimates, as well as the posterior probability that the rate ratio is less than or equal to 1.

### `estimate_effective_penetrance`

(logical; default = TRUE) Whether to compute effective penetrance. 


# burdenEM-trio output

### `delta`

A matrix where the number of columns is the number of components, the rows are annotations, and the entries are mixture weights fit by burdenEM-trio.

### `mutvar_output`

Output related to mutational variance

* `total_mutvar`: Estimate of the mutational variance summed across annotations
* `annot_mutvar`: Estimate of the mutational variance for each annotation
* `frac_mutvar`: Fraction of the overall mutational variance in each annotation
* `frac_expected`: Fraction of expected mutations in each annotation (for computation of enrichments)
* `enrichment`: Enrichment of mutational variance in each annotation
* `mutvar_CI`: 95% confidence interval for the mutational variance summed across annotations (*if `bootstrap` = `TRUE`*)
* `annot_mutvar_CI`: 95% confidence interval for the mutational variance in each annotations (*if `bootstrap` = `TRUE`*)
* `fracmutvar_CI`: 95% confidence interval for the fraction of the overall mutational variance in each annotation (*if `bootstrap` = `TRUE`*)
* `enrich_CI`: 95% confidence interval for the enrichment of mutational variance in each annotation (*if `bootstrap` = `TRUE`*)
* `null_mutvar_ests`: Estimates of the mutational variance summed across annotations for each null simulation (*if `null_sim` = `TRUE`*)
* `null_mutvar_p`: An empirical p-value for `total_mutvar` using the null simulation estimates (*if `null_sim` = `TRUE`*)

### `bootstrap_output`

Output from the bootstrap analysis if `bootstrap` = `TRUE`

* `bootstrap_delta`: Similar to `delta` above, for each bootstrap iteration
* `bootstrap_samples`: Matrix with indices of bootstrap samples.

### `null_delta`

Similar to `delta` above, for each null simulation, returned if `null_sim` = `TRUE`

### `penetrance`

Returned if `estimate_effective_penetrance` = `TRUE`. See manuscript for details.

* `effective_penetrance`: Estimate of the effective penetrance.
* `effective_penetrance_CI`: 95% confidence interval for the effective penetrance, returned if `bootstrap` = `TRUE`

### `ll`

The log likelihood of the observed mutation counts under the fitted burdenEM-trio mode, returned if `return_likelihood` = `TRUE`

### `posterior_gene_estimates`

A table of gene-wise posterior estimates, returned if `estimate_posteriors` = `TRUE`

* `Case_Count`: Identical to the input mutation counts
* `Expected_Count`: The expected number of counts based on `case_rate` and `N`
* `Estimate`: The observed rate ratio
* `Estimate_Poisson_P`: A p-value from a simple poisson test of the observed count against a Pois(`Expected_Count`) null distribution
* `Posterior_Mean`: The posterior mean rate ratio, i.e. an Empirical Bayes estimate that is shrunken towards the inferred burdenEM effect size distribution
* `Posterior_ProbLessEqualZero`: The posterior probability that the gene effect size is less than or equal to zero

### `conditional_likelihood`

A matrix where the number of columns is the number of mixture components, the number of rows is the number of genes, and the entries are the likelihoods of the observed mutation count conditional on gene membership in each mixture component. 


# Other utilities in burdenEM-trio

Below are secondary analysis functions that may be of interest to some users.

### `get_fraccase`

Estimates the fraction of cases with a mutation in a gene with some minimum effect size.

```
get_fraccase(model, # burdenEM output
             genetic_data, # similar to burdenEM input, with additional column `expected_count` equal to 2 * `case_rate` * `N`
             RR_thresh, # Minimum effect size 
             gamma_scaling_factor = 1) # Scaling factor to be applied to effect sizes
```


### `count_genes_by_effectsize`

```
count_genes_by_effectsize <- function(model, # burdenEM output
                                       genetic_data, # similar to burdenEM input, with additional column `expected_count` equal to 2 * `case_rate` * `N`
                                       genes_to_analyze = NULL, # set of genes to analyze, all genes if `NULL`
                                       effsize_range =  c(2,5,10,20)) # Effect size thresholds
```

Estimates the number of genes with effect sizes greater than thresholds in `effectsize_range`

