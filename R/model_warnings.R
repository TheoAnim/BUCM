# Keep model context when diagnostics are relayed from parallel workers.
with_model_warnings <- function(expr, model_name, criterion) {
  withCallingHandlers(
    force(expr),
    warning = function(w) {
      labelled <- w
      labelled$message <- paste0(
        "[", criterion, " | model: ", model_name, "] ",
        trimws(conditionMessage(w))
      )
      labelled$call <- NULL
      labelled$model <- model_name
      labelled$criterion <- criterion
      warning(labelled)
      invokeRestart("muffleWarning")
    }
  )
}
