# BUCM (development version)

* Negative binomial models now use dispersion `c` with variance
  `mu + c * mu^2`, matching the manuscript. The JAGS and R size parameter
  is `1 / c`; two-sample models use the corresponding `c1` and `c2`.
  Priors are placed directly on these dispersion parameters.
* The negative binomial data generator uses the same dispersion convention.
  Earlier versions treated `c` as the size parameter. NB fits, simulations,
  and model comparisons involving an NB candidate must be rerun under the
  new convention.
