#' Invert Warping Function
#'
#' This function calculates the inverse of gamma
#'
#' The graph of `gam` is interpolated backwards on the uniform grid of
#' \eqn{[0, 1]} with a shape-preserving piecewise cubic (pchip, with MATLAB's
#' end-slope rule) and rescaled to start at 0 and end at 1. This matches
#' `invertGamma` in fdasrvf_MATLAB and fdasrsf_python.
#'
#' @param gam vector of \eqn{N} samples
#' @return Returns gamI inverted vector
#' @keywords srvf alignment
#' @references Srivastava, A., Wu, W., Kurtek, S., Klassen, E., Marron, J. S.,
#'  May 2011. Registration of functional data using fisher-rao metric,
#'  arXiv:1103.3817v2.
#' @references Tucker, J. D., Wu, W., Srivastava, A.,
#'  Generative Models for Function Data using Phase and Amplitude Separation,
#'  Computational Statistics and Data Analysis (2012), 10.1016/j.csda.2012.12.001.
#' @export
#' @examples
#' out <- invertGamma(simu_warp$warping_functions[, 1])
invertGamma <- function(gam) {
  N <- length(gam)
  x <- seq(0, 1, length.out = N)
  gamI <- pchip_interp(gam, x, x)
  (gamI - gamI[1]) / (gamI[N] - gamI[1])
}

# Shape-preserving piecewise cubic Hermite interpolation (Fritsch-Carlson), the
# same slopes as MATLAB's pchip and scipy's PchipInterpolator. Repeated x
# values are merged, taking the mean of their y values. Points outside the
# range of x are extrapolated with the end cubics, as MATLAB and scipy do.
pchip_interp <- function(x, y, xout) {
  if (is.unsorted(x)) {
    o <- order(x)
    x <- x[o]
    y <- y[o]
  }
  if (anyDuplicated(x)) {
    # Repeated values are adjacent now, so they are grouped on exact equality,
    # as MATLAB's `unique` and `accumarray` do. `tapply(y, x, mean)` would
    # instead group on the 15-significant-digit character form of `x`, which
    # can merge two values that `anyDuplicated()` sees as distinct and leave
    # `y` shorter than `x`.
    keep <- c(TRUE, diff(x) > 0)
    grp <- cumsum(keep)
    y <- as.numeric(rowsum(y, grp)) / tabulate(grp)
    x <- x[keep]
  }
  n <- length(x)
  if (n < 2) return(rep(y[1], length(xout)))
  h <- diff(x)
  d <- diff(y) / h
  s <- pchip_slopes(h, d)
  k <- findInterval(xout, x, all.inside = TRUE)
  t <- xout - x[k]
  hk <- h[k]
  # cubic Hermite on [x_k, x_{k+1}] in power form about x_k
  c2 <- (3 * d[k] - 2 * s[k] - s[k + 1]) / hk
  c3 <- (s[k] - 2 * d[k] + s[k + 1]) / hk^2
  y[k] + t * (s[k] + t * (c2 + t * c3))
}

pchip_slopes <- function(h, d) {
  n <- length(h) + 1
  if (n == 2) return(c(d, d))
  s <- numeric(n)
  k <- 2:(n - 1)
  w1 <- 2 * h[k] + h[k - 1]
  w2 <- h[k] + 2 * h[k - 1]
  same <- sign(d[k - 1]) * sign(d[k]) > 0
  s[k][same] <- ((w1 + w2) / (w1 / d[k - 1] + w2 / d[k]))[same]
  s[1] <- pchip_end(h[1], h[2], d[1], d[2])
  s[n] <- pchip_end(h[n - 1], h[n - 2], d[n - 1], d[n - 2])
  s
}

pchip_end <- function(h1, h2, d1, d2) {
  s <- ((2 * h1 + h2) * d1 - h1 * d2) / (h1 + h2)
  if (sign(s) != sign(d1)) {
    s <- 0
  } else if (sign(d1) != sign(d2) && abs(s) > abs(3 * d1)) {
    s <- 3 * d1
  }
  s
}
