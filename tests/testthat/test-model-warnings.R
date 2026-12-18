# Load mapper dependencies before capturing criterion diagnostics.
invisible(suppressPackageStartupMessages(suppressWarnings(library(purrr))))

capture_model_warnings <- function(expr) {
  conditions <- list()
  value <- withCallingHandlers(
    force(expr),
    warning = function(w) {
      conditions[[length(conditions) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = conditions)
}

warning_test_models <- function() {
  base <- matrix(-3, nrow = 256, ncol = 5)
  zip <- base
  zip[, 1] <- seq(-5, -1, length.out = nrow(base))
  nb <- zip
  nb[, 2] <- rev(nb[, 1])
  lapply(list(poisson = base, zip = zip, negbinom = nb), function(ll) {
    list(BUGSoutput = list(sims.list = list(loglik = ll)))
  })
}

test_that("warning labels preserve condition details and do not duplicate warnings", {
  original <- warningCondition(
    "Original diagnostic", class = "test_model_warning", detail = "retained"
  )
  result <- capture_model_warnings(with_model_warnings({
    warning(original)
    warning("Second diagnostic")
    42
  }, "zip", "WAIC"))
  expect_identical(result$value, 42)
  expect_length(result$warnings, 2L)
  expect_s3_class(result$warnings[[1]], "test_model_warning")
  expect_identical(result$warnings[[1]]$detail, "retained")
  expect_identical(result$warnings[[1]]$model, "zip")
  expect_identical(result$warnings[[1]]$criterion, "WAIC")
  expect_identical(
    conditionMessage(result$warnings[[1]]),
    "[WAIC | model: zip] Original diagnostic"
  )
  expect_identical(
    conditionMessage(result$warnings[[2]]),
    "[WAIC | model: zip] Second diagnostic"
  )
})

test_that("WAIC diagnostics identify the actual named model and preserve scores", {
  models <- warning_test_models()[c("negbinom", "poisson", "zip")]
  result <- capture_model_warnings(waic_comparison(models))
  expect_identical(result$value$model_names, names(models))
  expect_length(result$warnings, 2L)
  expect_identical(
    vapply(result$warnings, function(w) w$model, character(1)),
    c("negbinom", "zip")
  )
  reference <- numeric(length(models))
  for (i in seq_along(models)) {
    direct <- capture_model_warnings(loo::waic(models[[i]]$BUGSoutput$sims.list$loglik))
    reference[i] <- direct$value$estimates["waic", "Estimate"]
    if (length(direct$warnings)) {
      tagged <- Filter(function(w) identical(w$model, names(models)[i]), result$warnings)
      expect_length(tagged, 1L)
      expect_identical(
        conditionMessage(tagged[[1]]),
        paste0(
          "[WAIC | model: ", names(models)[i], "] ",
          trimws(conditionMessage(direct$warnings[[1]]))
        )
      )
    }
  }
  expect_equal(result$value$waic, reference)
})

test_that("unnamed model lists retain the existing model order", {
  result <- capture_model_warnings(waic_comparison(unname(warning_test_models())))
  expect_identical(result$value$model_names, c("poisson", "zip", "negbinom"))
  expect_identical(
    vapply(result$warnings, function(w) w$model, character(1)),
    c("zip", "negbinom")
  )
})

test_that("PSIS-LOO diagnostics retain their text and model context", {
  ll <- matrix(seq(-1.1, -0.9, length.out = 256), nrow = 256, ncol = 2)
  ll[256, 1] <- -1000
  models <- lapply(c("poisson", "zip", "negbinom"), function(name) {
    list(BUGSoutput = list(sims.list = list(loglik = ll)))
  })
  names(models) <- c("poisson", "zip", "negbinom")
  reference <- capture_model_warnings(loo::loo(ll))
  expect_gt(length(reference$warnings), 0L)
  result <- capture_model_warnings(loo_comparison(models))
  expect_length(result$warnings, 3L * length(reference$warnings))
  for (name in names(models)) {
    tagged <- Filter(function(w) identical(w$model, name), result$warnings)
    expect_length(tagged, length(reference$warnings))
    expect_true(all(vapply(tagged, function(w) identical(w$criterion, "PSIS-LOO"), logical(1))))
    expect_identical(
      vapply(tagged, conditionMessage, character(1)),
      paste0(
        "[PSIS-LOO | model: ", name, "] ",
        vapply(reference$warnings, function(w) trimws(conditionMessage(w)), character(1))
      )
    )
  }
  expect_equal(result$value$loo, rep(reference$value$estimates["looic", "Estimate"], 3))
})

test_that("warning labels survive parallel comparison", {
  if (!parallelly::supportsMulticore()) skip("Multicore processing unavailable")
  local({
    previous <- future::plan()
    on.exit(future::plan(previous), add = TRUE)
    future::plan(future::multicore, workers = 2)
    result <- capture_model_warnings(waic_comparison(warning_test_models()))
    expect_length(result$warnings, 2L)
    expect_setequal(
      vapply(result$warnings, function(w) w$model, character(1)),
      c("zip", "negbinom")
    )
    expect_true(all(vapply(result$warnings, function(w) {
      grepl(paste0("[WAIC | model: ", w$model, "]"), conditionMessage(w), fixed = TRUE)
    }, logical(1))))
  })
})
