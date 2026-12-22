test_that("invalid model subsets and criterion options fail before fitting", {
  x <- list(yobs = c(0, 1, 2))
  for (models in list(character(), "unknown", c("negbinom", "negbinom"), NA_character_, 1)) {
    expect_error(urc_mcmc(x, models = models), "distinct names")
  }
  for (value in list(NA, 1, logical(), c(TRUE, FALSE))) {
    expect_error(urc_mcmc(x, compute_criteria = value), "TRUE or FALSE")
  }
})

test_that("NB-only parameter fitting skips other models and all criteria", {
  skip_if_not_installed("R2jags")
  # These must never be invoked during parameter-only fitting.
  local_mocked_bindings(
    waic_comparison = function(...) stop("WAIC unexpectedly computed"),
    loo_comparison = function(...) stop("LOO unexpectedly computed")
  )
  requested_inits <- list(list(lambda = 3, c = 2, p = 0.6),
                          list(lambda = 8, c = 5, p = 0.3))
  real_jags <- R2jags::jags
  calls <- 0L
  local_mocked_bindings(jags = function(...) {
    args <- list(...)
    calls <<- calls + 1L
    expect_identical(args$inits, requested_inits)
    expect_false(args$DIC)
    expect_false("loglik" %in% args$parameters.to.save)
    real_jags(...)
  }, .package = "R2jags")
  fit <- urc_mcmc(
    list(yobs = c(0, 1, 2, 3, 0, 4), ystar = c(0, 3, 5), yval = c(0, 2, 3)),
    models = "negbinom", compute_criteria = FALSE,
    prior_lambda = "dgamma(2, 1)", prior_c = "dgamma(2, 1)",
    inits = requested_inits, n_iter = 100, n_burnin = 50, n_chains = 2
  )
  expect_equal(calls, 1L)
  expect_named(fit$models, "negbinom")
  expect_setequal(names(fit$models$negbinom$BUGSoutput$sims.list), c("lambda", "c", "p"))
  expect_null(fit$dics)
  expect_null(fit$waics)
  expect_null(fit$loos)
  expect_null(fit$dic_best)
  expect_null(fit$waic_best)
  expect_null(fit$loo_best)
})

test_that("a selected model still supports criterion computation", {
  skip_if_not_installed("R2jags")
  fit <- suppressWarnings(urc_mcmc(
    list(yobs = c(0, 1, 2, 3, 0, 4), ystar = c(0, 3, 5), yval = c(0, 2, 3)),
    models = "negbinom", prior_lambda = "dgamma(2, 1)", prior_c = "dgamma(2, 1)",
    n_iter = 100, n_burnin = 50, n_chains = 2
  ))
  expect_named(fit$models, "negbinom")
  expect_identical(fit$dics$model_names, "negbinom")
  expect_identical(fit$waics$model_names, "negbinom")
  expect_identical(fit$loos$model_names, "negbinom")
  expect_identical(fit$dic_best, "negbinom")
  expect_identical(fit$waic_best, "negbinom")
  expect_identical(fit$loo_best, "negbinom")
})
