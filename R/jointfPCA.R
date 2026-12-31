#' Joint Vertical and Horizontal Functional Principal Component Analysis
#'
#' This function calculates amplitude and phase joint  functional principal component
#' analysis on aligned data
#'
#' @param warp_data fdawarp object from [time_warping] of aligned data
#' @param no number of principal components to extract (default = 3)
#' @param var_exp compute no based on value percent variance explained (example: 0.95)
#'                will override `no`
#' @param id integration point for f0 (default = midpoint)
#' @param C balance value (default = NULL)
#' @param ci geodesic standard deviations (default = c(-1,0,1))
#' @param srvf use srvf (default = TRUE)
#' @param showplot show plots of principal directions (default = T)
#' @return Returns a list containing \item{q_pca}{srvf principal directions}
#' \item{f_pca}{f principal directions}
#' \item{latent}{latent values}
#' \item{coef}{coefficients}
#' \item{U}{eigenvectors}
#' \item{mu_psi}{mean psi function}
#' \item{mu_g}{mean g function}
#' \item{id}{point use for f(0)}
#' \item{C}{optimized phase amplitude ratio}
#' @keywords srvf alignment
#' @references Srivastava, A., Wu, W., Kurtek, S., Klassen, E., Marron, J. S.,
#'  May 2011. Registration of functional data using fisher-rao metric,
#'  arXiv:1103.3817v2.
#' @references Jung, S. L. a. S. (2016). "Combined Analysis of Amplitude and Phase Variations in Functional Data."
#'        	arXiv:1603.01775.
#' @references Tucker, J. D., Wu, W., Srivastava, A.,
#'  Generative Models for Function Data using Phase and Amplitude Separation,
#'  Computational Statistics and Data Analysis (2012), 10.1016/j.csda.2012.12.001.
#' @export
#' @examples
#' jfpca <- jointFPCA(simu_warp, no = 3)
jointFPCA <- function(warp_data,
                      no = 3,
                      var_exp = NULL,
                      id = round(length(warp_data$time) / 2),
                      C = NULL,
                      ci = c(-1, 0, 1),
                      srvf = TRUE,
                      showplot = TRUE) {
  fn <- warp_data$fn
  time <- warp_data$time
  qn <- warp_data$qn
  M <- nrow(qn)
  N <- ncol(qn)
  gam <- warp_data$warping_functions
  # Set up for fPCA in q-space
  if (srvf){
    mq_new <- rowMeans(qn)
    m_new <- sign(fn[id, ]) * sqrt(abs(fn[id, ]))  # scaled version
    mqn <- c(mq_new, mean(m_new))
    qn1 <- rbind(qn, m_new)
  } else {
    mqn <- rowMeans(fn)
    qn1 <- fn
  }


  # Calculate Vector Space of warping
  Tgam <- SqrtMean(gam)
  mu_psi <- Tgam$mu
  vec <- Tgam$vec

  # Joint fPCA --------------------------------------------------------------
  jointfPCAd <- function(qn, vec, C = 1, m = 3, srvf = TRUE) {
    N <- ncol(qn)
    g <- rbind(qn, C * vec)

    mu_g <- rowMeans(g)

    K <- stats::cov(t(g))
    out.K <- svd(K, nu = m, nv = m)
    s <- out.K$d
    U <- out.K$u

    a <- matrix(0, N, m)
    for (i in 1:N) {
      for (j in 1:m) {
        a[i, j] <- (g[, i] - mu_g) %*% U[, j]
      }
    }

    return(list(
      a = a,
      U = U[, 1:m],
      s = s[1:m],
      eigs = s,
      mu_g = mu_g,
      cov = K,
      g = g,
      srvf = srvf
    ))
  }


  # Find C ------------------------------------------------------------------
  m <- M
  if (is.null(C)) {
    C <- choose_joint_C(
      qn1, vec,
      no = if (is.null(var_exp)) no else NULL,
      var_exp = var_exp,
      time = time, id = id, srvf = srvf, mu_psi = mu_psi
    )
  }

  # Final PCA ---------------------------------------------------------------
  out.pca <- jointfPCAd(qn1, vec, C, m, srvf)

  if (!is.null(var_exp)) {
    cumm_coef <- cumsum(out.pca$s) / sum(out.pca$s)
    tmp = which(cumm_coef <= var_exp)
    no = tmp[length(tmp)]
  }

  # geodesic paths
  q_pca <- array(0, dim = c(M, length(ci), no))
  f_pca <- array(0, dim = c(M, length(ci), no))
  N1 <- nrow(out.pca$U)
  for (j in 1:no) {
    for (i in 1:length(ci)) {
      if (srvf){
        qhat <- mqn + out.pca$U[1:(M + 1), j] * ci[i] * sqrt(out.pca$s[j])
        vechat <- out.pca$U[(M + 2):N1, j] * (ci[i] * sqrt(out.pca$s[j])) / C
        psihat <- exp_map(mu_psi, vechat)
        gamhat <- cumtrapz(seq(0, 1, length.out = M), psihat * psihat)
        gamhat = (gamhat - min(gamhat)) / (max(gamhat) - min(gamhat))
        if (sum(vechat) == 0)
          gamhat <- seq(0, 1, length.out = M)
        # fn(t) = f(gam(t)), so the inverse maps back to f
        gamhat <- invertGamma(gamhat)
        if (id == 1)
          fhat <- spline_cumintegral(time, qhat[1:M] * abs(qhat[1:M])) + sign(qhat[M +
                                                                          1]) * (qhat[M + 1] ^ 2)
        else
          fhat <- cumtrapzmid(time, qhat[1:M] * abs(qhat[1:M]), sign(qhat[M +
                                                                            1]) * (qhat[M + 1] ^ 2), id)
        f_pca[, i, j] <- warp_f_gamma(fhat, seq(0, 1, length.out = M), gamhat)
        q_pca[, i, j] <- warp_q_gamma(qhat[1:M], seq(0, 1, length.out =
                                                      M), gamhat)
      }  else {
        qhat <- mqn + out.pca$U[1:M, j] * ci[i] * sqrt(out.pca$s[j])
        vechat <- out.pca$U[(M + 1):N1, j] * (ci[i] * sqrt(out.pca$s[j])) / C
        psihat <- exp_map(mu_psi, vechat)
        gamhat <- cumtrapz(seq(0, 1, length.out = M), psihat * psihat)
        gamhat = (gamhat - min(gamhat)) / (max(gamhat) - min(gamhat))
        if (sum(vechat) == 0)
          gamhat <- seq(0, 1, length.out = M)
        # fn(t) = f(gam(t)), so the inverse maps back to f
        gamhat <- invertGamma(gamhat)

        f_pca[, i, j] <- warp_f_gamma(qhat, seq(0, 1, length.out = M), gamhat)
        q_pca[, i, j] <- f_to_srvf(f_pca[, i, j], seq(0, 1, length.out=M))
      }
    }
  }

  jfpca <- list()
  jfpca$q_pca <- q_pca
  jfpca$f_pca <- f_pca
  jfpca$latent <- out.pca$s[1:no]
  jfpca$eigs <-  out.pca$eigs
  jfpca$coef <- out.pca$a[, 1:no]
  jfpca$U <- out.pca$U[, 1:no]
  jfpca$mu_psi <- mu_psi
  jfpca$mu_g <- out.pca$mu_g
  jfpca$id <- id
  jfpca$C <- C
  jfpca$stds <- ci
  jfpca$time <- time
  jfpca$g <- out.pca$g
  jfpca$cov <- out.pca$cov
  jfpca$srvf <- srvf
  jfpca$warp_data <- warp_data

  class(jfpca) <- "jfpca"

  if (showplot) {
    plot(jfpca)
  }

  return(jfpca)
}


#' Joint Vertical and Horizontal Functional Principal Component Analysis
#'
#' This function calculates amplitude and phase joint functional principal component
#' analysis on aligned data using the SRVF framework using MFPCA and h representation
#'
#' @param warp_data fdawarp object from [time_warping] of aligned data
#' @param var_exp compute no based on value percent variance explained (default: 0.99)
#'                will override `no`
#' @param id integration point for f0 (default = midpoint)
#' @param C balance value (default = NULL)
#' @param ci geodesic standard deviations (default = c(-1,0,1))
#' @param srvf use srvf (default = TRUE)
#' @param showplot show plots of principal directions (default = T)
#' @return Returns a list containing \item{q_pca}{srvf principal directions}
#' \item{f_pca}{f principal directions}
#' \item{latent}{latent values}
#' \item{coef}{coefficients}
#' \item{U}{eigenvectors}
#' \item{mu_psi}{mean psi function}
#' \item{mu_g}{mean g function}
#' \item{id}{point use for f(0)}
#' \item{C}{optimized phase amplitude ratio}
#' @keywords srvf alignment
#' @references Srivastava, A., Wu, W., Kurtek, S., Klassen, E., Marron, J. S.,
#'  May 2011. Registration of functional data using fisher-rao metric,
#'  arXiv:1103.3817v2.
#' @references Happ, C., Scheipl, F., Gabriel, A. & Greven, S. A general framework for multivariate functional principal component analysis of amplitude and phase variation. Stat 8, (2019).
#' @references Ma, Y., Zhou, X. & Wu, W. A stochastic process representation for time warping functions. Comput. Stat. Data Anal. 194, 107941 (2024).
#' @references Tucker, J. D., Wu, W., Srivastava, A.,
#'  Generative Models for Function Data using Phase and Amplitude Separation,
#'  Computational Statistics and Data Analysis (2012), 10.1016/j.csda.2012.12.001.
#' @export
#' @examples
#' jfpcah <- jointFPCAh(simu_warp)
jointFPCAh <- function(warp_data,
                       var_exp = 0.99,
                       id = round(length(warp_data$time) / 2),
                       C = NULL,
                       ci = c(-1, 0, 1),
                       srvf = TRUE,
                       showplot = TRUE) {
  fn <- warp_data$fn
  time <- warp_data$time
  qn <- warp_data$qn
  M <- nrow(qn)
  N <- ncol(qn)
  gam <- warp_data$warping_functions

  # Set up for fPCA in q-space
  if (srvf) {
    mq_new <- rowMeans(qn)
    m_new <- sign(fn[id, ]) * sqrt(abs(fn[id, ]))  # scaled version
    mqn <- c(mq_new, mean(m_new))
    qn1 <- rbind(qn, m_new)
  } else {
    mqn <- rowMeans(fn)
    qn1 <- fn
  }


  # Calculate Vector Space of warping
  h <- gam_to_h(gam, smooth=FALSE)

  # Joint fPCA --------------------------------------------------------------
  jointfPCAhd <- function(qn, h, C = 1, var_exp = NULL) {
    # Run Univariate fPCA
    # q space
    mqn <- rowMeans(qn)

    K <- stats::cov(t(qn))
    out.K <- svd(K)
    s <- out.K$d
    U <- out.K$u

    cumm_coef <- cumsum(s) / sum(s)
    tmp = which(cumm_coef <= var_exp)
    no_q = tmp[length(tmp)]
    if (cumm_coef [1] >  var_exp){
      no_q = 1
    }

    c.o = t(qn - mqn) %*% U
    c = c.o[, 1:no_q, drop = F]
    U = U[, 1:no_q, drop = F]

    if (no_q == 1){
      U = matrix(U)
      c = matrix(c)
    }

    # h space
    hc = C * h
    mh = rowMeans(hc)
    Kh = stats::cov(t(hc))

    out.Kh <- svd(Kh)
    sh <- out.Kh$d
    Uh <- out.Kh$u

    cumm_coef <- cumsum(sh) / sum(sh)
    tmp = which(cumm_coef <= var_exp)
    no_h = tmp[length(tmp)]
    if (cumm_coef [1] >  var_exp){
      no_h = 1
    }

    ch.o = t(hc - mh) %*% Uh
    ch = ch.o[, 1:no_h, drop = F]
    Uh = Uh[, 1:no_h, drop = F]

    # Run Multivariate fPCA
    Xi = cbind(c, ch)
    Xi.o = cbind(c.o, ch.o)
    Z = 1 / (nrow(Xi) - 1) * t(Xi) %*% Xi

    out.Z <- svd(Z)
    sz <- out.Z$d
    Uz <- out.Z$u

    Z.o = 1 / (nrow(Xi.o) - 1) * t(Xi.o) %*% Xi.o
    out.Zo <- svd(Z.o)

    cz = Xi %*% Uz

    if (no_q == 1){
      Psi_q = U %*% t(matrix(Uz[1:no_q, ]))
    } else {
      Psi_q = U %*% Uz[1:no_q, ]
    }

    Psi_h = Uh %*% Uz[(no_q + 1):nrow(Uz), ]

    return(
      list(
        cz = cz,
        Psi_q = Psi_q,
        Psi_h = Psi_h,
        sz = sz,
        eigs = out.Zo$d,
        srvf = srvf,
        U = U,
        Uh = Uh,
        Uz = Uz
      )
    )
  }


  # Find C ------------------------------------------------------------------
  if (is.null(C)) {
    C <- choose_joint_C(
      qn1, h,
      var_exp = var_exp,
      time = time, id = id, srvf = srvf
    )
  }

  # Final PCA ---------------------------------------------------------------
  out.pca <- jointfPCAhd(qn1, h, C, var_exp = var_exp)

  hc <- C * h
  mh = rowMeans(hc)

  # geodesic paths
  no = ncol(out.pca$cz)
  q_pca <- array(0, dim = c(M, length(ci), no))
  f_pca <- array(0, dim = c(M, length(ci), no))
  N1 <- nrow(out.pca$U)
  for (j in 1:no) {
    for (i in 1:length(ci)) {
      qhat <- mqn + out.pca$Psi_q[, j] * (ci[i] * sqrt(out.pca$sz[j]))
      hhat = (mh + out.pca$Psi_h[, j] * (ci[i] * sqrt(out.pca$sz[j]))) / C
      gamhat = h_to_gam(hhat)
      gamhat = (gamhat - min(gamhat)) / (max(gamhat) - min(gamhat))
      # fn(t) = f(gam(t)), so the inverse maps back to f
      gamhat <- invertGamma(gamhat)

      if (srvf) {
        if (id == 1)
          fhat <- spline_cumintegral(time, qhat[1:M] * abs(qhat[1:M])) + sign(qhat[M +
                                                                           1]) * (qhat[M + 1] ^ 2)
        else
          fhat <- cumtrapzmid(time, qhat[1:M] * abs(qhat[1:M]), sign(qhat[M +
                                                                            1]) * (qhat[M + 1] ^ 2), id)
        f_pca[, i, j] <- warp_f_gamma(fhat, seq(0, 1, length.out = M), gamhat)
        q_pca[, i, j] <- warp_q_gamma(qhat[1:M], seq(0, 1, length.out =
                                                       M), gamhat)
      } else {
        f_pca[, i, j] <- warp_f_gamma(qhat, seq(0, 1, length.out = M), gamhat)
        q_pca[, i, j] <- f_to_srvf(f_pca[, i, j], seq(0, 1, length.out = M))
      }

    }
  }

  jfpcah <- list()
  jfpcah$q_pca <- q_pca
  jfpcah$f_pca <- f_pca
  jfpcah$eigs <- out.pca$eigs
  jfpcah$latent <- out.pca$sz[1:no]
  jfpcah$coef <- out.pca$cz[, 1:no]
  jfpcah$U_q <- out.pca$Psi_q
  jfpcah$U_h <- out.pca$Psi_h
  jfpcah$id <- id
  jfpcah$C <- C
  jfpcah$stds <- ci
  jfpcah$time <- time
  jfpcah$h <- h
  jfpcah$qn1 <- qn1
  jfpcah$mqn <- mqn
  jfpcah$U <- out.pca$U
  jfpcah$U1 <- out.pca$Uh
  jfpcah$Uz <- out.pca$Uz
  jfpcah$mh <- mh
  jfpcah$srvf <- srvf
  jfpcah$warp_data <- warp_data

  class(jfpcah) <- "jfpcah"

  if (showplot) {
    plot(jfpcah)
  }

  return(jfpcah)
}

# Weight C of phase relative to amplitude in joint fPCA. It minimizes the error,
# in the original function space, of the reconstruction from a truncated joint
# basis. Without truncation the reconstruction does not depend on C.
#
# qn: amplitude representation, vec: phase representation, one function per
# column. no: number of components; if NULL it is chosen from var_exp.
choose_joint_C <- function(qn, vec, no = NULL, var_exp = 0.99, ...) {
  mq <- rowMeans(qn)
  mv <- rowMeans(vec)
  qc <- qn - mq
  vc <- vec - mv
  if (sum(qc^2) == 0 || sum(vc^2) <= .Machine$double.eps * length(vec)) {
    return(1) # no amplitude or no phase variability
  }

  # start from the weight giving amplitude and phase equal total variance
  C0 <- sqrt(sum(qc^2) / sum(vc^2))
  s2 <- svd(rbind(qc, C0 * vc), nu = 0, nv = 0)$d^2
  n_for <- function(p) which(cumsum(s2) >= p * sum(s2))[1]
  if (is.null(no)) {
    no <- n_for(var_exp)
  }
  if (is.na(no) || no >= ncol(qn) - 1) {
    # (nearly) untruncated, so the error would not identify C
    no <- n_for(0.99)
  }

  f <- joint_to_f(qn, vec, ...)
  idx <- seq_len(nrow(qn))
  k <- seq_len(no)
  trunc_err <- function(logC) {
    s <- svd(rbind(qc, exp(logC) * vc), nu = no, nv = no)
    g <- s$u %*% (s$d[k] * t(s$v))
    fhat <- joint_to_f(
      g[idx, , drop = FALSE] + mq,
      g[-idx, , drop = FALSE] / exp(logC) + mv,
      ...
    )
    mean((fhat - f)^2)
  }

  # the error can have several local minima: scan, then refine the best
  logC <- log(C0) + seq(-log(10), log(10), length.out = 9)
  err <- sapply(logC, trunc_err)
  j <- which.min(err)
  opt <- stats::optimize(trunc_err, logC[c(max(j - 1, 1), min(j + 1, 9))], tol = 0.02)
  exp(if (opt$objective <= err[j]) opt$minimum else logC[j])
}

# Functions before alignment from their amplitude (qn) and phase (vec)
# representations, one function per column. vec holds shooting vectors from
# mu_psi, or gam_to_h() of the warping functions if mu_psi is NULL.
joint_to_f <- function(qn, vec, time, id, srvf, mu_psi = NULL) {
  M <- length(time)
  t01 <- (time - time[1]) / (time[M] - time[1])
  f <- matrix(0, M, ncol(qn))
  for (i in seq_len(ncol(qn))) {
    fn <- qn[1:M, i]
    if (srvf) {
      fn <- cumtrapz(time, fn * abs(fn))
      fn <- fn - fn[id] + sign(qn[M + 1, i]) * qn[M + 1, i]^2
    }
    if (is.null(mu_psi)) {
      gam_dev <- exp(vec[, i] - max(vec[, i]))
    } else {
      gam_dev <- exp_map(mu_psi, vec[, i])^2
    }
    # keep the warping function strictly increasing, so it can be inverted
    gam_dev <- pmax(gam_dev, 1e-8 * max(gam_dev))
    gam <- c(0, cumsum((gam_dev[-1] + gam_dev[-M]) / 2))
    # fn(t) = f(gam(t)), so f is fn interpolated from the points gam(t)
    f[, i] <- stats::approx(gam / gam[M], fn, xout = t01, rule = 2)$y
  }
  f
}
