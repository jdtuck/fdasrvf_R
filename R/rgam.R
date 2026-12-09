#' Random Warping
#'
#' Generates random warping functions
#'
#' Each warp is built as in fdasrvf_MATLAB and fdasrsf_python. A tangent vector
#' at the identity is drawn as
#' \eqn{v(t) = \sqrt{2}(a_1 \sin(2\pi t) + a_2 \cos(2\pi t))}, with
#' \eqn{a_1, a_2} independent \eqn{N(0, \sigma^2)}. It is mapped to
#' \eqn{\psi} with the exponential map at \eqn{\psi = 1}, and
#' \eqn{\psi^2} is integrated to give the warp.
#'
#' @param N length of warping function
#' @param sigma standard deviation of the Fourier coefficients
#' @param num number of warping functions
#' @param center if `TRUE`, compose every warp with the inverse of the sample's
#'   Karcher mean so the sample is centred on the identity. This makes the warps
#'   dependent and is not done by the MATLAB or Python versions (default
#'   `FALSE`)
#' @return a `num` x `N` matrix of warping functions, one per row
#' @keywords warping function
#' @concept diffeomorphism
#' @references Srivastava, A., Wu, W., Kurtek, S., Klassen, E., Marron, J. S.,
#'  May 2011. Registration of functional data using fisher-rao metric,
#'  arXiv:1103.3817v2.
#' @references Tucker, J. D., Wu, W., Srivastava, A.,
#'  Generative Models for Function Data using Phase and Amplitude Separation,
#'  Computational Statistics and Data Analysis (2012), 10.1016/j.csda.2012.12.001.
#' @export
#' @examples
#' gam = rgam(N=101, sigma=.01, num=35)
rgam <- function(N, sigma, num, center = FALSE){

  gam <- matrix(0, num, N)
  time <- seq(0, 1, length.out = N)
  omega <- 2 * pi
  for (k in 1:num){
    v <- rep(0, N)
    cnt <- 1
    for (l in 2:3){
      alpha_i <- stats::rnorm(1, sd = sigma)
      if (l %% 2 != 0){ # odd
        v <- v + alpha_i * sqrt(2) * cos(cnt * omega * time)
        cnt <- cnt + 1
      }
      if (l %% 2 == 0) # even
        v <- v + alpha_i * sqrt(2) * sin(cnt * omega * time)
    }
    psi <- exp_map(rep(1, N), v)
    gam[k, ] <- cumtrapz(time, psi^2)
  }

  if (center) {
    gamI <- SqrtMeanInverse(t(gam))
    for (k in 1:num){
      gam0 <- stats::approx(time, gam[k, ], xout = gamI)$y
      gam[k, ] <- (gam0 - gam0[1]) / (gam0[N] - gam0[1])
    }
  }

  return(gam)
}
