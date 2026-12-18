# Compare Models Using Paretho-Smoothed Importance Sampling Leave-One-Out
# Calculates the PSIS-LOO for multiple
# Bayesian models fit using JAGS and returns a comparison table.
loo_comparison <- function(models, thresh) {
  model_names <- names(models)
  if (is.null(model_names)) model_names <- c("poisson", "zip", "negbinom")
  loo_values <- furrr::future_map2_dbl(
    models, model_names, function(model, model_name) {
      loglik <- as.matrix(model$BUGSoutput$sims.list$loglik)
      result <- with_model_warnings(loo::loo(loglik), model_name, "PSIS-LOO")
      result$estimates["looic", "Estimate"]
    }
  )
  data.frame(
    model_names = model_names,
    loo = loo_values
  )
}
