Below are secondary analysis functions that may be of interest to some users.

## `get_fraccase``

Estimates the fraction of cases with a mutation in a gene with some minimum effect size.

```
get_fraccase(model, # burdenEM output
             genetic_data, # similar to burdenEM input, with additional column `expected_count` equal to 2 * `case_rate` * `N`
             RR_thresh, # Minimum effect size 
             gamma_scaling_factor = 1) # Scaling factor to be applied to effect sizes
```


## `count_genes_by_effectsize`

```
count_genes_by_effectsize <- function(model, # burdenEM output
                                       genetic_data, # similar to burdenEM input, with additional column `expected_count` equal to 2 * `case_rate` * `N`
                                       genes_to_analyze = NULL, # set of genes to analyze, all genes if `NULL`
                                       effsize_range =  c(2,5,10,20)) # Effect size thresholds
```

Estimates the number of genes with effect sizes greater than thresholds in `effectsize_range`

