#' @title Fit Models for Underreported Count Data Using JAGS
#'
#' @description
#' Fits selected Poisson, zero-inflated Poisson (ZIP), and negative binomial (NB)
#' models for underreported count data using JAGS. By default, all three models
#' are fitted and model selection is performed using the Deviance Information
#' Criterion (DIC), Watanabe-Akaike
#' Information Criterion (WAIC), and Pareto-smoothed importance sampling
#' leave-one-out cross-validation (PSIS-LOO). For each criterion, the function
#' applies a parsimony rule that favors the underreported Poisson model when its
#' criterion value is within a specified threshold of the minimum value across
#' the candidate models; otherwise, the model with the minimum criterion value
#' is selected.
#'
#' @param x A named list containing:
#'   \describe{
#'     \item{yobs}{A numeric vector of observed counts subject to underreporting}
#'     \item{ystar}{A numeric vector of true counts for the validation data.}
#'     \item{yval}{A numeric vector of validated counts corresponding to
#'     \code{ystar}.}
#'   }
#'   When validation data are absent, omit both \code{ystar} and \code{yval}
#'   or set both to \code{NULL}. Empty vectors and pairs with both values
#'   \code{NA} are also treated as absent. Complete zero-count pairs are
#'   retained. Partially observed pairs are rejected. Absent validation records
#'   are omitted from the JAGS model and from WAIC and PSIS-LOO scoring.
#'
#' @param thresh Numeric. The threshold used for the parsimony rule. If the
#' underreported Poisson model is within \code{thresh} units of the minimum
#' value of a model-selection criterion, the Poisson model is selected as the
#' preferred model; otherwise, the model with the minimum value of the
#' criterion is selected. Applied separately to DIC, WAIC, and PSIS-LOO. Default is 2.
#'
#' @param prior_lambda A prior distribution for the Poisson or ZIP rate parameter \code{lambda}.
#'
#' @param prior_p A prior distribution for the reporting probability \code{p}.
#'
#' @param prior_pi A prior distribution for the zero-inflation probability \code{pi} (ZIP only).
#'
#' @param prior_c A prior distribution placed directly on the positive NB
#'   dispersion parameter \code{c}, where a count with mean \code{mu} has
#'   variance \code{mu + c * mu^2}. The NB size parameter is \code{1 / c}.
#'
#' @param n_iter Integer. Total number of MCMC iterations per chain.
#'
#' @param n_chains Integer. Number of MCMC chains.
#'
#' @param n_burnin Integer. Number of burn-in iterations to discard.
#'
#' @param inits Optional. A function or list specifying initial values for the MCMC.
#'
#' @param seed Integer. Random seed for reproducibility.
#'
#' @param parallel Logical.
#'   If `TRUE`, model fitting is performed in parallel using the
#'   \pkg{future} and \pkg{furrr} frameworks.
#'   This enables simultaneous fitting of the Poisson, zero-inflated Poisson,
#'   and negative binomial models across multiple workers.
#'   If `FALSE`, the models are fitted sequentially.
#' @param models Character vector specifying the models to fit.
#'   Allowed values are \code{"poisson"}, \code{"zip"}, and
#'   \code{"negbinom"}. Defaults to all three models.
#' @param compute_criteria Logical; defaults to \code{TRUE}.
#'   Whether to compute DIC, WAIC, and PSIS-LOO for the models
#'   specified by \code{models} and select a preferred model under
#'   each criterion using \code{thresh}. If \code{FALSE}, model
#'   fitting proceeds without criterion computation or model
#'   selection; pointwise log-likelihood draws are not retained,
#'   and criterion tables and preferred-model fields are \code{NULL}.
#' @return A named list with the following components:
#' \describe{
#'   \item{models}{A named list of the selected fitted model objects (class \code{rjags}).}
#'   \item{dics}{A named numeric vector of DIC values for each model.}
#'   \item{waics}{A named numeric vector of WAIC values for each model.}
#'   \item{loos}{A named numeric vector of LOO values for each model.}
#'   \item{dic_best}{The parsimonous or the model with the lowest DIC.}
#'   \item{waic_best}{The parsimonous or the model with the lowest WAIC}
#'   \item{loo_best}{The parsimonous or the model with the lowest PSIS-LOO}
#' }
#' \code{vignette("vignette", package = "BUCM")}.
#' @export

urc_mcmc <- function(x,
                     thresh = 2,
                     prior_lambda = "dgamma(0.1, 0.1)",
                     prior_c = "dgamma(0.1, 0.1)",
                     prior_p = "dbeta(1, 1)",
                     prior_pi = "dbeta(1, 1)",
                     n_iter = 8e3,
                     n_chains = 2,
                     n_burnin = floor(n_iter / 2),
                     seed = 123,
                     inits = NULL,
                     parallel = FALSE,
                     quiet = TRUE,
                     models = c("poisson", "zip", "negbinom"),
                     compute_criteria = TRUE,
                     ...) {
  # ---Input Validation ---
  available_models <- c("poisson", "zip", "negbinom")
  if (!is.character(models) || !length(models) || anyNA(models) ||
      anyDuplicated(models) || any(!models %in% available_models)) {
    stop("'models' must contain distinct names from 'poisson', 'zip', and 'negbinom'.")
  }
  if (!is.logical(compute_criteria) || length(compute_criteria) != 1L ||
      is.na(compute_criteria)) {
    stop("'compute_criteria' must be TRUE or FALSE.")
  }
  selected_models <- models
  selected_indices <- match(selected_models, available_models)
  prepared <- prepare_validation_data(x, two_sample = FALSE)

  # Check parallel plan
  if (parallel && inherits(future::plan(), "sequential")) {
    warning("Parallel = TRUE but no plan set. Running sequentially. Run plan(multisession) first.")
  }

  # ---Setup Paths and Parameters ---
  model_filenames <- c("underreported_poisson.jags", "underreported_zip.jags", "underreported_nb.jags")[selected_indices]
  model_paths <- purrr::map_chr(model_filenames, ~ {
    path <- system.file("jags", .x, package = "BUCM")
    if (path == "") stop(paste("JAGS file not found:", .x))
    path
  })

  model_params <- list(
    c("mu", "lambda", "p", "loglik"),
    c("lambda", "p", "pi", "loglik"),
    c("lambda", "c", "p", "loglik")
  )[selected_indices]
  if (!compute_criteria) {
    model_params <- lapply(model_params, setdiff, y = "loglik")
  }

  # ---Internal Fit Function ---
  fit_model <- function(file_path, parameters) {
    data_list <- prepared$data
    lines <- configure_validation_model(
      readLines(file_path), prepared$present,
      two_sample = FALSE
    )

    # Priors by User
    if (grepl("nb", file_path)) {
      lines <- gsub("prior_c", prior_c, lines, fixed = TRUE)
    } else if (grepl("zip", file_path)) {
      lines <- gsub("prior_pi", prior_pi, lines, fixed = TRUE)
    }
    lines <- gsub("prior_lambda", prior_lambda, lines, fixed = TRUE)
    lines <- gsub("prior_p", prior_p, lines, fixed = TRUE)

    temp <- tempfile(fileext = ".jags")
    writeLines(lines, temp)
    on.exit(unlink(temp), add = TRUE)

    # Use modifyList to handle ellipsis (...) without double-argument errors
    jags_args <- list(
      model.file = temp,
      data = data_list,
      parameters.to.save = parameters,
      n.chains = n_chains,
      n.iter = n_iter,
      n.burnin = n_burnin,
      inits = inits,
      jags.seed = seed,
      quiet = quiet,
      DIC = compute_criteria
    )

    # Merges user ... into defaults; user choices override defaults
    final_args <- utils::modifyList(jags_args, list(...))

    fit <- do.call(R2jags::jags, final_args)
    if (compute_criteria) check_loglik_columns(fit, prepared$n_scored)
    fit
  }

  # ---Execution ---
  if (parallel) {
    model_outputs <- furrr::future_map2(
      model_paths, model_params, fit_model,
      .options = furrr::furrr_options(
        seed = seed,
        globals = TRUE,
        packages = c("R2jags", "BUCM")
      )
    )
  } else {
    model_outputs <- purrr::map2(model_paths, model_params, fit_model)
  }

  model_names <- selected_models
  models <- rlang::set_names(model_outputs, model_names)

  if (!compute_criteria) {
    return(list(
      models = models, dics = NULL, waics = NULL, loos = NULL,
      dic_best = NULL, waic_best = NULL, loo_best = NULL
    ))
  }

  # --- Metrics and Selection ---
  dics <- data.frame(
    model_names,
    DIC = purrr::map_dbl(models, ~ .x$BUGSoutput$DIC)
  )
  waics <- waic_comparison(models) # creates a df with waic for each model
  loos <- loo_comparison(models)

  rownames(dics) <- NULL
  rownames(waics) <- NULL
  rownames(loos) <- NULL
  # named list of jags model and metrics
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
