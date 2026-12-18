validation_template <- function(name) {
  readLines(test_path("..", "..", "inst", "jags", name))
}

# Evaluate only the index expressions in the actual JAGS templates. Every
# observed record must appear exactly once, with no holes or extra columns.
validation_scoring_indices <- function(lines, prepared, two_sample = FALSE) {
  scoring_lines <- grep("loglik[", lines, fixed = TRUE, value = TRUE)
  indices <- integer()
  for (line in scoring_lines) {
    expression <- sub(".*loglik\\[([^]]+)\\].*", "\\1", line)
    env <- list2env(prepared$data, parent = baseenv())
    if (two_sample) {
      if (grepl("ystar1[", line, fixed = TRUE)) {
        env$v <- seq_len(prepared$data$nv1)
      } else if (grepl("ystar2[", line, fixed = TRUE)) {
        env$v <- seq_len(prepared$data$nv2)
      } else if (grepl("yobs1[", line, fixed = TRUE)) {
        env$i <- seq_len(prepared$data$n1)
      } else {
        env$i <- seq_len(prepared$data$n2)
      }
    } else {
      env$i <- seq_len(prepared$data$n_obs)
      if (!is.null(prepared$data$n_valdata)) {
        env$j <- seq_len(prepared$data$n_valdata)
      }
    }
    indices <- c(indices, eval(parse(text = expression), env))
  }
  as.integer(indices)
}

test_that("absent validation creates no JAGS data fields or score records", {
  for (absent in list(NULL, numeric(0), NA, c(NA, NA))) {
    prepared <- prepare_validation_data(list(
      yobs = c(0, 1, 2), ystar = absent, yval = absent,
      n_valdata = 99L
    ))
    expect_identical(prepared$present, FALSE)
    expect_equal(prepared$n_scored, 3L)
    expect_setequal(names(prepared$data), c("yobs", "n_obs"))
  }
  expect_false(prepare_validation_data(list(yobs = 1:3))$present)
})

test_that("observed zero pairs survive and wholly missing pairs are omitted", {
  x <- list(yobs = c(0, 1), ystar = c(0, NA, 5), yval = c(0, NA, 3))
  prepared <- prepare_validation_data(x)
  expect_identical(prepared$data$ystar, c(0, 5))
  expect_identical(prepared$data$yval, c(0, 3))
  expect_equal(prepared$data$n_valdata, 2L)
  expect_equal(prepared$n_scored, 4L)
  expect_identical(x$ystar, c(0, NA, 5))
})

test_that("incomplete and invalid counts fail before model fitting", {
  expect_error(validation_pair(c(1, 2), 1), "equal lengths")
  expect_error(validation_pair(c(1, NA), c(1, 0)), "Partially observed")
  expect_error(validation_pair(c(1, 0), c(1, NA)), "Partially observed")
  expect_error(validation_pair(1, 2), "Logical error")
  expect_error(validation_pair(1.5, 1), "integer counts")
  expect_error(validation_pair(1, -1), "integer counts")
  expect_error(prepare_validation_data(list(yobs = c(1, NA))), "observed")
  expect_error(prepare_validation_data(list(yobs = numeric(0))), "observed")
  expect_error(prepare_validation_data(list(yobs1 = 1:3), TRUE), "yobs2")
})

test_that("one-sample templates score only actual records for every model", {
  files <- c("underreported_poisson.jags", "underreported_zip.jags", "underreported_nb.jags")
  for (has_validation in c(FALSE, TRUE)) {
    x <- list(yobs = c(0, 1, 2))
    if (has_validation) {
      x$ystar <- c(0, 5)
      x$yval <- c(0, 3)
    }
    prepared <- prepare_validation_data(x)
    for (file in files) {
      original <- validation_template(file)
      lines <- configure_validation_model(original, prepared$present)
      expect_identical(
        sort(validation_scoring_indices(lines, prepared)),
        seq_len(prepared$n_scored),
        info = file
      )
      if (has_validation) {
        expect_identical(lines, original)
      } else {
        code <- paste(sub("#.*$", "", lines), collapse = "\n")
        expect_false(grepl("\\b(ystar|yval|n_valdata)\\b", code, perl = TRUE))
      }
    }
  }
})

test_that("all two-sample validation combinations have contiguous scores", {
  files <- c("two_sample_poisson.jags", "two_sample_zip.jags", "two_sample_nb.jags")
  for (first in c(FALSE, TRUE)) {
    for (second in c(FALSE, TRUE)) {
      x <- list(
        yobs1 = c(0, 1, 2), yobs2 = c(0, 2, 4, 6),
        ystar1 = if (first) c(0, 5) else NA,
        yval1 = if (first) c(0, 3) else NA,
        ystar2 = if (second) c(0, 4, 8) else NA,
        yval2 = if (second) c(0, 2, 6) else NA
      )
      prepared <- prepare_validation_data(x, two_sample = TRUE)
      expect_identical(prepared$present, c(first, second))
      expect_equal(prepared$n_scored, 7L + 2L * first + 3L * second)
      if (!first) expect_false(any(c("ystar1", "yval1", "nv1") %in% names(prepared$data)))
      if (!second) expect_false(any(c("ystar2", "yval2", "nv2") %in% names(prepared$data)))

      for (file in files) {
        original <- validation_template(file)
        lines <- configure_validation_model(original, prepared$present, TRUE)
        expect_identical(
          sort(validation_scoring_indices(lines, prepared, TRUE)),
          seq_len(prepared$n_scored),
          info = file
        )
        code <- paste(sub("#.*$", "", lines), collapse = "\n")
        if (!first) expect_false(grepl("\\b(ystar1|yval1|nv1)\\b", code, perl = TRUE))
        if (!second) expect_false(grepl("\\b(ystar2|yval2|nv2)\\b", code, perl = TRUE))
        if (first && second) expect_identical(lines, original)
      }
    }
  }
})

test_that("likelihood dimension and model-template guards fail clearly", {
  fit <- list(BUGSoutput = list(sims.list = list(loglik = matrix(1:12, ncol = 3))))
  expect_no_error(check_loglik_columns(fit, 3L))
  expect_error(check_loglik_columns(fit, 2L), "likelihood contributions")
  expect_error(check_loglik_columns(list(), 3L), "likelihood contributions")
  expect_error(remove_validation_loop("model { }", "nv1"), "Cannot identify")
  expect_error(
    remove_validation_loop(c("for (v in 1:nv1) {", "ystar1[v] ~ dpois(lambda1)"), "nv1"),
    "Unclosed"
  )
})

test_that("comparison functions accept a single observed likelihood column", {
  lambda <- seq(0.5, 3, length.out = 120)
  logliks <- list(
    poisson = stats::dpois(2, lambda, log = TRUE),
    zip = stats::dpois(2, lambda * 0.9, log = TRUE),
    negbinom = stats::dnbinom(2, size = 3, mu = lambda, log = TRUE)
  )
  models <- lapply(logliks, function(ll) {
    list(BUGSoutput = list(sims.list = list(loglik = ll)))
  })
  waics <- suppressWarnings(waic_comparison(models))
  loos <- suppressWarnings(loo_comparison(models))
  expected_waic <- vapply(logliks, function(ll) {
    suppressWarnings(loo::waic(as.matrix(ll)))$estimates["waic", "Estimate"]
  }, numeric(1))
  expected_loo <- vapply(logliks, function(ll) {
    suppressWarnings(loo::loo(as.matrix(ll)))$estimates["looic", "Estimate"]
  }, numeric(1))
  expect_equal(waics$waic, unname(expected_waic))
  expect_equal(loos$loo, unname(expected_loo))
})

test_that("one-sample fits without validation have only observed scores", {
  if (!requireNamespace("R2jags", quietly = TRUE)) skip("JAGS runtime unavailable")
  result <- suppressWarnings(urc_mcmc(
    x = list(yobs = c(0, 1, 2, 3, 2, 1, 0, 4, 2, 1)),
    prior_lambda = "dgamma(2, 1)", prior_c = "dgamma(2, 1)",
    prior_p = "dbeta(7, 3)", n_iter = 100, n_burnin = 50,
    n_chains = 2, parallel = FALSE
  ))
  for (fit in result$models) {
    expect_equal(ncol(as.matrix(fit$BUGSoutput$sims.list$loglik)), 10L)
  }
})

test_that("two-sample fits score actual records in every validation configuration", {
  if (!requireNamespace("R2jags", quietly = TRUE)) skip("JAGS runtime unavailable")
  for (first in c(FALSE, TRUE)) {
    for (second in c(FALSE, TRUE)) {
      result <- suppressWarnings(urc_two_mcmc(
        x = list(
          yobs1 = c(0, 1, 2, 3, 2, 1, 0, 4, 2, 1),
          yobs2 = c(1, 0, 2, 1, 3, 2, 0, 1),
          ystar1 = if (first) c(0, 2, 5) else NULL,
          yval1 = if (first) c(0, 1, 3) else NULL,
          ystar2 = if (second) c(0, 3, 4) else NULL,
          yval2 = if (second) c(0, 2, 3) else NULL
        ),
        prior_lambda1 = "dgamma(2, 1)", prior_lambda2 = "dgamma(2, 1)",
        prior_c1 = "dgamma(2, 1)", prior_c2 = "dgamma(2, 1)",
        prior_p1 = "dbeta(7, 3)", prior_p2 = "dbeta(7, 3)",
        n_iter = 100, n_burnin = 50, n_chains = 2, parallel = FALSE
      ))
      expected <- 18L + 3L * first + 3L * second
      for (fit in result$models) {
        expect_equal(ncol(as.matrix(fit$BUGSoutput$sims.list$loglik)), expected)
      }
    }
  }
})
