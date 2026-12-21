#' @title Fit Two-Sample Underreported Count Models via JAGS
#'
#' @description
#' Fits Poisson, zero-inflated Poisson (ZIP), and negative binomial (NB) models
#' for two independent underreported count samples using JAGS. Model selection
#' is performed using the Deviance Information Criterion (DIC), Watanabe-Akaike
#' Information Criterion (WAIC), and Pareto-smoothed importance sampling
#' leave-one-out cross-validation (PSIS-LOO). For each criterion, the function
#' applies a parsimony rule that favors the underreported Poisson model when its
#' criterion value is within a specified threshold of the minimum value across
#' the candidate models; otherwise, the model with the minimum criterion value
#' is selected.
#'
#' @param x A named list containing \code{yobs1} and \code{yobs2}
#'   (observed counts subject to underreporting). For each group, optionally
#'   supply paired true and reported validation counts as \code{ystar1},
#'   \code{yval1} or \code{ystar2}, \code{yval2}. When a group has no validation
#'   data, omit both components or set both to \code{NULL}. Empty vectors and
#'   pairs with both values \code{NA} are also treated as absent. Complete
#'   zero-count pairs are retained; partially observed pairs are rejected.
#'   Validation data may be available for either, both, or neither group.
#'   Absent records are omitted from the JAGS model and from WAIC and PSIS-LOO
#'   scoring.
#'
#' @param thresh Numeric. The threshold used for the parsimony rule. If the
#' underreported Poisson model is within \code{thresh} units of the minimum
#' value of a model-selection criterion, the Poisson model is selected as the
#' preferred model; otherwise, the model with the minimum value of the
#' criterion is selected. Applied separately to DIC, WAIC, and PSIS-LOO. Default is 2.
#'
#' @param prior_lambda1 Prior for lambda (sample 1, Poisson/NB)
#'
#' @param prior_lambda2 Prior for lambda (sample 2, Poisson/NB)
#'
#' @param prior_p1 Prior for reporting probability (sample 1)
#'
#' @param prior_p2 Prior for reporting probability (sample 2)
#'
#' @param prior_pi1 Prior for zero-inflation probability (sample 1, ZIP only)
#'
#' @param prior_pi2 Prior for zero-inflation probability (sample 2, ZIP only)
#'
#' @param prior_c1 Prior placed directly on the positive NB dispersion
#'   \code{c1} in sample 1. A count with mean \code{mu1} has variance
#'   \code{mu1 + c1 * mu1^2}; the NB size parameter is \code{1 / c1}.
#'
#' @param prior_c2 Prior placed directly on the positive NB dispersion
#'   \code{c2} in sample 2. A count with mean \code{mu2} has variance
#'   \code{mu2 + c2 * mu2^2}; the NB size parameter is \code{1 / c2}.
#'
#' @param n_iter Total number of MCMC iterations per chain.
#'
#' @param n_chains Number of MCMC chains.
#'
#' @param n_burnin Number of burn-in iterations.
#'
#' @param inits Optional initial values (function or list).
#'
#' @param seed Random seed for reproducibility.
#'
#' @param parallel Logical.
#'   If `TRUE`, model fitting is performed in parallel using the
#'   \pkg{future} and \pkg{furrr} frameworks.
#'   This enables simultaneous fitting of the Poisson, zero-inflated Poisson,
#'   and negative binomial models across multiple workers.
#'   If `FALSE`, the models are fitted sequentially.
#'
#' @return A named list containing:
#' \describe{
#'   \item{models}{A named list of fitted \code{rjags} model objects.}
#'   \item{dics}{A data frame containing the DIC value for each fitted model.}
#'   \item{waics}{A data frame containing the WAIC value for each fitted model.}
#'   \item{loos}{A data frame containing the PSIS-LOO value for each fitted model.}
#'   \item{dic_best}{The preferred model selected using the DIC-based parsimony rule.}
#'   \item{waic_best}{The preferred model selected using the WAIC-based parsimony rule.}
#'   \item{loo_best}{The preferred model selected using the PSIS-LOO-based parsimony rule.}
#' }
#'
#' @export
urc_two_mcmc <- function(x,
                         thresh = 2,
                         prior_lambda1 = "dgamma(0.1,0.1)",
                         prior_lambda2 = "dgamma(0.1,0.1)",
                         prior_p1 = "dbeta(1,1)",
                         prior_p2 = "dbeta(1,1)",
                         prior_pi1 = "dbeta(1,1)",
                         prior_pi2 = "dbeta(1,1)",
                         prior_c1 = "dgamma(0.1,0.1)",
                         prior_c2 = "dgamma(0.1,0.1)",
                         n_iter = 8e3,
                         n_chains = 2,
                         n_burnin = 4e3,
                         inits = NULL,
                         seed = 123,
                         parallel = FALSE) {
  # --- observed counts and optional validation data ---
  prepared <- prepare_validation_data(x, two_sample = TRUE)

  # --- parameters for each model ---
  parameters_poisson <- c("lambda1", "lambda2", "rates_ratio", "p1", "p2", "loglik")
  parameters_zip <- c("lambda1", "lambda2", "rates_ratio", "p1", "p2", "pi1", "pi2", "loglik")
  parameters_nb <- c("lambda1", "lambda2", "rates_ratio", "p1", "p2", "c1", "c2", "loglik")

  # --- function to fit a single model ---
  fit_model <- function(file_name, parameters) {
    file_path <- system.file(file.path("jags", file_name),
      package = "BUCM",
      mustWork = TRUE
    )
    lines <- configure_validation_model(
      readLines(file_path), prepared$present,
      two_sample = TRUE
    )

    # replace priors
    if (grepl("nb", file_name)) {
      lines <- gsub("prior_c1", prior_c1, lines, fixed = TRUE)
      lines <- gsub("prior_c2", prior_c2, lines, fixed = TRUE)
    }
    if (grepl("zip", file_name)) {
      lines <- gsub("prior_pi1", prior_pi1, lines, fixed = TRUE)
      lines <- gsub("prior_pi2", prior_pi2, lines, fixed = TRUE)
    }
    lines <- gsub("prior_lambda1",
      prior_lambda1,
      fixed = TRUE,
      x = lines
    )
    lines <- gsub("prior_lambda2",
      prior_lambda2,
      fixed = TRUE,
      x = lines
    )
    lines <- gsub("prior_p1", prior_p1, fixed = TRUE, x = lines)
    lines <- gsub("prior_p2", prior_p2, fixed = TRUE, x = lines)

    temp <- tempfile(fileext = ".jags")
    on.exit(unlink(temp, force = TRUE))
    writeLines(lines, temp)

    fit <- R2jags::jags(
      model.file = temp,
      data = prepared$data,
      parameters.to.save = parameters,
      n.chains = n_chains,
      n.iter = n_iter,
      n.burnin = n_burnin,
      inits = inits,
      DIC = TRUE,
      quiet = TRUE,
      RNGname = "Wichmann-Hill",
      jags.seed = seed
    )
    check_loglik_columns(fit, prepared$n_scored)
    fit
  }

  # --- JAGS files ---
  model_files <- c(
    "two_sample_poisson.jags",
    "two_sample_zip.jags",
    "two_sample_nb.jags"
  )
  model_params <- list(parameters_poisson, parameters_zip, parameters_nb)

  # --- fit models in parallel --
  if (parallel) {
    model_outputs <- furrr::future_map2(model_files,
      model_params,
      fit_model,
      .options = furrr::furrr_options(seed = seed)
    )
  } else {
    model_outputs <- purrr::map2(model_files, model_params, fit_model)
  }
  model_names <- c("poisson", "zip", "negbinom")
  models <- rlang::set_names(model_outputs, model_names)


  # # --- dic table ---
  dics <- data.frame(
    model_names = model_names,
    DIC = c(
      models$poisson$BUGSoutput$DIC,
      models$zip$BUGSoutput$DIC,
      models$negbinom$BUGSoutput$DIC
    )
  )
  waics <- waic_comparison(models) # creates a df with waic for each model
  loos <- loo_comparison(models)

  rownames(dics) <- NULL
  rownames(waics) <- NULL
  rownames(loos) <- NULL

  list(
    models = models,
    dics = dics,
    waics = waics,
    loos = loos,
    dic_best = dic_choice(dics, thresh = thresh),
    waic_best = waic_choice(waics, thresh = thresh),
    loo_best = loo_choice(loos, thresh = thresh)
  )
}
