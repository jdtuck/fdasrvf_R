#' Transformation to SRVF Space
#'
#' This function transforms functions in \eqn{R^1} from their original functional
#' space to the SRVF space.
#'
#' @param f Either a numeric vector of a numeric matrix or a numeric array
#'   specifying the functions that need to be transformed.
#'
#'   - If a vector, it must be of shape \eqn{M} and it is interpreted as a
#'   single \eqn{1}-dimensional curve observed on a grid of size \eqn{M}.
#'   - If a matrix, it must be of shape
#'   \eqn{M \times N}. In this case, it is interpreted as a sample of \eqn{N}
#'   curves observed on a grid of size \eqn{M}, unless \eqn{M = 1} in which case
#'   it is interpreted as a single \eqn{1}-dimensional curve observed on a grid
#'   of size \eqn{M}.
#' @param time A numeric vector of length \eqn{M} specifying the grid on which
#'   the functions are evaluated.
#' @param smooth A boolean specifying whether to differentiate a smoothing
#'   spline of `f` instead of the interpolating cubic spline. Defaults to
#'   `FALSE`. With `FALSE`, [srvf_to_f()] inverts this transformation with
#'   \eqn{O(h^4)} accuracy for smooth `f`. With `TRUE`, high-frequency content
#'   is removed on purpose and is not recovered by [srvf_to_f()].
#'
#' @return A numeric array of the same shape as the input array `f` storing the
#'   SRVFs of the original curves.
#'
#' @keywords srvf alignment
#'
#' @references Srivastava, A., Wu, W., Kurtek, S., Klassen, E., Marron, J. S.,
#'   May 2011. Registration of functional data using Fisher-Rao metric,
#'   arXiv:1103.3817v2.
#' @references Tucker, J. D., Wu, W., Srivastava, A., Generative models for
#'   functional data using phase and amplitude Separation, Computational
#'   Statistics and Data Analysis (2012), 10.1016/j.csda.2012.12.001.
#'
#' @export
#' @examples
#' q <- f_to_srvf(simu_data$f, simu_data$time)
f_to_srvf <- function(f, time, smooth = FALSE) {
  eps <- .Machine$double.eps
  if (is.null(dim(f))) {
    g <- spline_derivative(time, f, smooth)
  } else {
    dims <- dim(f)
    if (length(dims) > 2 && dims[1] > 1) {
      stop('wrong input dimensions of f')
    }
    # a 1 x M x N array is treated as an M x N matrix
    fm <- if (length(dims) > 2) matrix(f, dims[2], dims[3]) else f
    g <- apply(fm, 2, function(x) spline_derivative(time, x, smooth))
    g <- array(g, dim = dims)
  }

  g / sqrt(abs(g) + eps)
}

# Derivative of the interpolating cubic spline (or of a smoothing spline when
# `smooth = TRUE`) of `y` evaluated at the knots `time`. The interpolating
# spline has not-a-knot end conditions, as MATLAB's `spline`/`csapi` and
# scipy's `CubicSpline`, so the three ports give the same SRSF.
spline_derivative <- function(time, y, smooth = FALSE) {
  if (smooth) {
    sp <- stats::smooth.spline(time, y)
    return(as.numeric(stats::predict(sp, time, deriv = 1)$y))
  }
  as.numeric(nak_slopes(time, y))
}

# Integral from time[1] to each time point of the not-a-knot interpolating
# cubic spline of `y`. On each interval the spline is the cubic Hermite
# interpolant of the values and slopes at its ends, whose integral is exactly
# h (y_i + y_{i+1}) / 2 + h^2 (s_i - s_{i+1}) / 12. This is the integral that
# MATLAB's `fnint(csapi(...))` and scipy's `CubicSpline.antiderivative()` take.
spline_cumintegral <- function(time, y) {
  M <- length(time)
  h <- diff(time)
  s <- nak_slopes(time, y)
  c(0, cumsum(h * (y[-1] + y[-M]) / 2 + h^2 * (s[-M] - s[-1]) / 12))
}

# Slopes at the knots of the not-a-knot cubic spline interpolant of y (a vector,
# or a matrix with one column per function) at the increasing knots x. This
# solves the same tridiagonal system as MATLAB's spline.m. Two points give the
# line and three points the parabola through them, as in MATLAB.
nak_slopes <- function(x, y) {
  vec <- is.null(dim(y))
  Y <- as.matrix(y)
  n <- length(x)
  if (nrow(Y) != n) stop("x and y must have the same number of points")
  dx <- diff(x)
  d <- diff(Y) / dx
  if (n == 2) {
    S <- rbind(d, d)
  } else if (n == 3) {
    c2 <- (d[2, , drop = FALSE] - d[1, , drop = FALSE]) / (x[3] - x[1])
    S <- rbind(d[1, ] - c2 * dx[1], d[1, ] + c2 * dx[1],
               d[2, ] + c2 * dx[2])
  } else {
    x31 <- x[3] - x[1]
    xn <- x[n] - x[n - 2]
    # tridiagonal system: lower a, diagonal b, upper cc, right-hand side R
    a <- c(0, dx[2:(n - 1)], xn)
    b <- c(dx[2], 2 * (dx[2:(n - 1)] + dx[1:(n - 2)]), dx[n - 2])
    cc <- c(x31, dx[1:(n - 2)], 0)
    R <- matrix(0, n, ncol(Y))
    R[2:(n - 1), ] <- 3 * (dx[2:(n - 1)] * d[1:(n - 2), , drop = FALSE] +
                             dx[1:(n - 2)] * d[2:(n - 1), , drop = FALSE])
    R[1, ] <- ((dx[1] + 2 * x31) * dx[2] * d[1, ] + dx[1]^2 * d[2, ]) / x31
    R[n, ] <- (dx[n - 1]^2 * d[n - 2, ] +
                 (2 * xn + dx[n - 1]) * dx[n - 2] * d[n - 1, ]) / xn
    # Thomas algorithm, all columns at once
    for (i in 2:n) {
      w <- a[i] / b[i - 1]
      b[i] <- b[i] - w * cc[i - 1]
      R[i, ] <- R[i, ] - w * R[i - 1, ]
    }
    S <- R
    S[n, ] <- R[n, ] / b[n]
    for (i in (n - 1):1) {
      S[i, ] <- (R[i, ] - cc[i] * S[i + 1, ]) / b[i]
    }
  }
  if (vec) as.numeric(S) else S
}
