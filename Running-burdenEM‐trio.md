# Overview

burdenEM estimates the distribution of de novo association statistics (rate ratios) across genes.

Sample command:

```
burdenEM_output <- burdenEM(input_data = input_df,
                     features = features
                     prevalence = 0.023)
```

## Additional inputs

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

(logical; default = TRUE) If TRUE, burdenEM-trio samples counts from the null model (i.e. based on mutation rate and N) and fits the burdenEM-trio model to this simulated data. This is useful for assessing the calibration of the burdenEM-trio method, and can be used to generate empirical null distributions for features of interest.

### `n_null`

(logical; default = 100) The number of null simulations to run.

### `return_likelihood` 

(logical; default = TRUE) Whether to return the likelihood of the data under the fitted burdenEM model.

### `estimate_posteriors`

(logical; default = FALSE) Whether to compute posterior rate ratio estimates, as well as the posterior probability that the rate ratio is less than or equal to 1.

### `estimate_effective_penetrance`

(logical; default = TRUE) Whether to compute effective penetrance. 


# burdenEM-trio output



