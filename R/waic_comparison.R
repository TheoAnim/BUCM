# Compare Models Using WAIC
# Calculates the Widely Applicable Information Criterion (WAIC) for multiple
# Bayesian models fit using JAGS and returns a comparison table.

waic_comparison <- function(models, thresh) {
  model_names <- names(models)
  if (is.null(model_names)) model_names <- c("poisson", "zip", "negbinom")
  waic_values <- furrr::future_map2_dbl(
    models, model_names, function(model, model_name) {
      loglik <- as.matrix(model$BUGSoutput$sims.list$loglik)
      result <- with_model_warnings(loo::waic(loglik), model_name, "WAIC")
      result$estimates["waic", "Estimate"]
    }
  )
  data.frame(
    model_names = model_names,
    waic = waic_values
  )
}
