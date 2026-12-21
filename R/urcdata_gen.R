# Function to generate data
# I made this function for my simulation
# But not that important to be exported
urcdata_gen <- function(lambda, p, pi = 0, c = 1, nobs = 100, nv = 0, fun) {
  if (fun == "rpois") {
    ystar <- stats::rpois(nv, lambda)
    yv <- stats::rbinom(nv, ystar, p)
    y <- stats::rpois(nobs, lambda * p)
  } else if (fun == "rzip") {
    ystar <- bizicount::rzip(nv, lambda, pi)
    yv <- stats::rbinom(nv, size = ystar, prob = p)
    y <- bizicount::rzip(nobs, lambda * p, pi)
  } else if (fun == "rnegbin") {
    # c is NB dispersion: variance = mean + c * mean^2.
    ystar <- stats::rnbinom(nv, mu = lambda, size = 1 / c)
    yv <- stats::rbinom(nv, size = ystar, prob = p)
    y <- stats::rnbinom(nobs, mu = lambda * p, size = 1 / c)
  } else {
    stop("fun must be rpois, rzip or rnegbin", call. = FALSE)
  }
  list(
    yval = yv,
    ystar = ystar,
    yobs = y
  )
  
}
