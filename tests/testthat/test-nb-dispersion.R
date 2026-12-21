# Independent reference from manuscript equations (5) and (6).
nb_manuscript_logpmf <- function(y, mu, dispersion) {
  lgamma(y + 1 / dispersion) - lgamma(1 / dispersion) - lgamma(y + 1) +
    y * (log(dispersion * mu) - log1p(dispersion * mu)) -
    log1p(dispersion * mu) / dispersion
}

nb_template <- function(filename, present = NULL, two_sample = FALSE) {
  lines <- readLines(test_path("..", "..", "inst", "jags", filename))
  if (!is.null(present)) {
    lines <- configure_validation_model(lines, present, two_sample)
  }
  lines
}

nb_check_likelihood <- function(filename, present = NULL, two_sample = FALSE) {
  # Fix parameters to check the actual JAGS likelihood independently of MCMC.
  lines <- nb_template(filename, present, two_sample)
  lines <- lines[!grepl("~\\s*prior_", lines)]

  if (two_sample) {
    data <- list(
      yobs1 = c(0, 2, 4), yobs2 = c(1, 3), n1 = 3L, n2 = 2L,
      lambda1 = 5, lambda2 = 8, c1 = 3, c2 = 0.4
    )
    reporting <- if (is.null(present)) c(1, 1) else c(0.7, 0.6)
    if (!is.null(present)) {
      data$p1 <- reporting[1]
      data$p2 <- reporting[2]
    }
    expected <- c(
      nb_manuscript_logpmf(data$yobs1, data$lambda1 * reporting[1], data$c1),
      nb_manuscript_logpmf(data$yobs2, data$lambda2 * reporting[2], data$c2)
    )
    if (!is.null(present)) {
      for (g in 1:2) {
        if (present[g]) {
          data[[paste0("ystar", g)]] <- c(0, 2, 5)
          data[[paste0("yval", g)]] <- c(0, 1, 3)
          data[[paste0("nv", g)]] <- 3L
          expected <- c(expected,
            nb_manuscript_logpmf(
              c(0, 2, 5), data[[paste0("lambda", g)]], data[[paste0("c", g)]]
            ) + stats::dbinom(c(0, 1, 3), c(0, 2, 5), reporting[g], log = TRUE)
          )
        }
      }
    }
  } else {
    data <- list(yobs = c(0, 2, 4), n_obs = 3L, lambda = 5, c = 3)
    reporting <- if (is.null(present)) 1 else 0.7
    if (!is.null(present)) data$p <- reporting
    expected <- nb_manuscript_logpmf(data$yobs, data$lambda * reporting, data$c)
    if (!is.null(present) && present) {
      data$ystar <- c(0, 2, 5)
      data$yval <- c(0, 1, 3)
      data$n_valdata <- 3L
      expected <- c(expected,
        nb_manuscript_logpmf(data$ystar, data$lambda, data$c) +
          stats::dbinom(data$yval, data$ystar, data$p, log = TRUE)
      )
    }
  }

  connection <- textConnection(lines)
  on.exit(close(connection))
  model <- rjags::jags.model(
    connection, data = data, n.chains = 1, n.adapt = 0, quiet = TRUE
  )
  actual <- as.numeric(rjags::jags.samples(model, "loglik", n.iter = 1)$loglik)
  expect_equal(actual, expected, tolerance = 1e-10, info = filename)
}

test_that("all NB likelihoods follow the manuscript dispersion convention", {
  skip_if_not_installed("rjags")
  for (present in c(FALSE, TRUE)) {
    nb_check_likelihood("underreported_nb.jags", present)
  }
  for (first in c(FALSE, TRUE)) {
    for (second in c(FALSE, TRUE)) {
      nb_check_likelihood("two_sample_nb.jags", c(first, second), TRUE)
    }
  }
  nb_check_likelihood("naive_nb.jags")
  nb_check_likelihood("two_sample_nb_naive.jags", two_sample = TRUE)
})

test_that("NB priors are applied directly to dispersion in every model", {
  skip_if_not_installed("rjags")
  cases <- list(
    list(file = "underreported_nb.jags", present = FALSE, two = FALSE),
    list(file = "two_sample_nb.jags", present = c(FALSE, FALSE), two = TRUE),
    list(file = "naive_nb.jags", present = NULL, two = FALSE),
    list(file = "two_sample_nb_naive.jags", present = NULL, two = TRUE)
  )
  for (case in cases) {
    lines <- nb_template(case$file, case$present, case$two)
    priors <- c(
      prior_lambda1 = "dgamma(2, 1)", prior_lambda2 = "dgamma(2, 1)",
      prior_lambda = "dgamma(2, 1)",
      prior_c1 = "dgamma(3, 2)", prior_c2 = "dgamma(5, 1)",
      prior_c = "dgamma(3, 2)",
      prior_p1 = "dbeta(7, 3)", prior_p2 = "dbeta(7, 3)",
      prior_p = "dbeta(7, 3)"
    )
    for (name in names(priors)) {
      lines <- gsub(name, priors[[name]], lines, fixed = TRUE)
    }

    # Empty observation loops isolate the priors; no zero-valued counts
    # or artificial validation records are inserted into the model.
    data <- if (case$two) list(n1 = 0L, n2 = 0L) else list(n_obs = 0L)
    parameters <- if (case$two) c("c1", "c2") else "c"
    connection <- textConnection(lines)
    model <- tryCatch(
      rjags::jags.model(
        connection, data = data,
        inits = list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 9281),
        n.chains = 1, n.adapt = 0, quiet = TRUE
      ),
      finally = close(connection)
    )
    draws <- rjags::jags.samples(model, parameters, n.iter = 10000)
    for (parameter in parameters) {
      shape <- if (parameter == "c2") 5 else 3
      rate <- if (parameter == "c2") 1 else 2
      # The probability integral transform must be uniform if the requested
      # Gamma prior is on c itself, rather than its reciprocal.
      probabilities <- stats::pgamma(as.numeric(draws[[parameter]]), shape, rate)
      empirical_cdf <- vapply(c(0.1, 0.5, 0.9), function(q) {
        mean(probabilities <= q)
      }, numeric(1))
      expect_true(max(abs(empirical_cdf - c(0.1, 0.5, 0.9))) < 0.03,
                  info = paste(case$file, parameter))
    }
  }
})

test_that("NB generated counts have variance mu plus c times mu squared", {
  set.seed(3871)
  lambda <- 5
  reporting <- 0.7
  for (dispersion in c(0.4, 3)) {
    generated <- urcdata_gen(
      lambda = lambda, p = reporting, c = dispersion,
      nobs = 50000, nv = 50000, fun = "rnegbin"
    )
    for (name in c("ystar", "yval", "yobs")) {
      mu <- if (name == "ystar") lambda else lambda * reporting
      expected_variance <- mu + dispersion * mu^2
      expect_lt(abs(mean(generated[[name]]) - mu) / mu, 0.03)
      expect_lt(abs(stats::var(generated[[name]]) - expected_variance) /
                  expected_variance, 0.08)
    }
    expect_true(all(generated$yval <= generated$ystar))
  }
  absent <- urcdata_gen(lambda, reporting, c = 3, nobs = 10, nv = 0, fun = "rnegbin")
  expect_length(absent$ystar, 0L)
  expect_length(absent$yval, 0L)
})
