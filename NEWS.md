# BUCM (development version)

* Negative binomial models now use dispersion `c` with variance
  `mu + c * mu^2`, matching the manuscript. The JAGS and R size parameter
  is `1 / c`; two-sample models use the corresponding `c1` and `c2`.
  Priors are placed directly on these dispersion parameters.
* `urc_mcmc()` and `urc_two_mcmc()` now omit absent validation data,
  including validation pairs with both counts set to `NA`, from the JAGS
  model and WAIC/PSIS-LOO scoring. No placeholder validation records are created.
