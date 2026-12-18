# Internal helpers for optional validation data and observed-data scoring.

check_count_vector <- function(z, label) {
  if (!is.numeric(z) || !length(z) || anyNA(z) ||
    any(!is.finite(z)) || any(z < 0 | z != floor(z))) {
    stop(
      label, " must contain observed, non-negative integer counts.",
      call. = FALSE
    )
  }
}

validation_pair <- function(ystar, yval) {
  if (length(ystar) != length(yval)) {
    stop("Validation vectors must have equal lengths.", call. = FALSE)
  }

  if (any(xor(is.na(ystar), is.na(yval)))) {
    stop(
      "Partially observed validation pairs require explicit handling.",
      call. = FALSE
    )
  }

  keep <- !is.na(ystar)
  if (!any(keep)) {
    return(NULL)
  }

  ystar <- ystar[keep]
  yval <- yval[keep]
  check_count_vector(ystar, "ystar")
  check_count_vector(yval, "yval")

  if (any(yval > ystar)) {
    stop("Logical error: 'yval' cannot exceed 'ystar'.", call. = FALSE)
  }

  list(ystar = ystar, yval = yval)
}

prepare_validation_data <- function(x, two_sample = FALSE) {
  observed <- if (two_sample) c("yobs1", "yobs2") else "yobs"
  if (!is.list(x) || !all(observed %in% names(x))) {
    stop(
      "Argument 'x' must be a named list containing ",
      paste(observed, collapse = ", "), ".",
      call. = FALSE
    )
  }
  for (name in observed) check_count_vector(x[[name]], name)

  fields <- if (two_sample) {
    list(c("ystar1", "yval1", "nv1"), c("ystar2", "yval2", "nv2"))
  } else {
    list(c("ystar", "yval", "n_valdata"))
  }

  if (two_sample) {
    x$n1 <- length(x$yobs1)
    x$n2 <- length(x$yobs2)
  } else {
    x$n_obs <- length(x$yobs)
  }

  present <- logical(length(fields))
  n_scored <- sum(vapply(x[observed], length, integer(1)))
  for (g in seq_along(fields)) {
    keys <- fields[[g]]
    pair <- validation_pair(x[[keys[1]]], x[[keys[2]]])

    # Absent validation fields, including their count, are omitted from JAGS.
    x[keys] <- NULL
    present[g] <- !is.null(pair)
    if (present[g]) {
      x[[keys[1]]] <- pair$ystar
      x[[keys[2]]] <- pair$yval
      x[[keys[3]]] <- length(pair$ystar)
      n_scored <- n_scored + length(pair$ystar)
    }
  }

  list(data = x, present = present, n_scored = n_scored)
}

remove_validation_loop <- function(lines, count_name) {
  code <- sub("#.*$", "", lines)
  pattern <- paste0(
    "for\\s*\\([^)]*\\bin\\s+1\\s*:\\s*", count_name, "\\s*\\)"
  )
  start <- grep(pattern, code, perl = TRUE)
  if (length(start) != 1L || !grepl("{", code[start], fixed = TRUE)) {
    stop(
      "Cannot identify validation loop for ", count_name, ".",
      call. = FALSE
    )
  }

  depth <- 0L
  for (i in seq.int(start, length(code))) {
    depth <- depth + nchar(gsub("[^{]", "", code[i])) -
      nchar(gsub("[^}]", "", code[i]))
    if (depth == 0L) {
      return(lines[-seq.int(start, i)])
    }
  }
  stop("Unclosed validation loop for ", count_name, ".", call. = FALSE)
}

configure_validation_model <- function(lines, present, two_sample = FALSE) {
  counts <- if (two_sample) c("nv1", "nv2") else "n_valdata"
  if (length(present) != length(counts)) {
    stop("Invalid validation configuration.", call. = FALSE)
  }

  for (g in seq_along(counts)) {
    if (!present[g]) {
      lines <- remove_validation_loop(lines, counts[g])
      derived <- if (two_sample) paste0("prob_ystar", g) else "prob_ystar"
      lines <- lines[
        !grepl(paste0("^\\s*", derived, "\\s*<-"), lines, perl = TRUE)
      ]
    }
  }

  # With no group 1 validation, group 2 starts after the observed counts.
  if (two_sample && !present[1]) {
    lines <- gsub("\\+\\s*nv1\\b", "", lines, perl = TRUE)
  }

  for (name in counts[!present]) {
    if (any(grepl(
      paste0("\\b", name, "\\b"), sub("#.*$", "", lines),
      perl = TRUE
    ))) {
      stop("Unexpected remaining reference to ", name, ".", call. = FALSE)
    }
  }
  lines
}

check_loglik_columns <- function(fit, expected) {
  loglik <- fit$BUGSoutput$sims.list$loglik
  if (is.null(loglik) || ncol(as.matrix(loglik)) != expected) {
    stop("The number of likelihood contributions is incorrect.", call. = FALSE)
  }
  invisible(NULL)
}
