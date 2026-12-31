data <- simu_data
warp <- suppressMessages(time_warping(data$f, data$time))
M <- length(data$time)

# error of the functions rebuilt from the first k joint components
trunc_error <- function(vec, mu_psi, C, k) {
  g <- rbind(warp$fn, C * vec)
  mu <- rowMeans(g)
  s <- svd(g - mu, nu = k, nv = k)
  g <- s$u %*% (s$d[1:k] * t(s$v)) + mu
  t01 <- seq(0, 1, length.out = M)
  err <- sapply(seq_len(ncol(g)), function(i) {
    v <- g[-(1:M), i] / C
    if (is.null(mu_psi)) {
      gam <- h_to_gam(v)
    } else {
      gam <- cumtrapz(t01, exp_map(mu_psi, v)^2)
      gam <- gam / gam[M]
    }
    mean((warp_f_gamma(g[1:M, i], t01, invertGamma(gam)) - warp$f0[, i])^2)
  })
  mean(err)
}

test_that("`jointFPCA()` chooses a near-optimal balance value", {
  fit <- jointFPCA(warp, no = 3, srvf = FALSE, showplot = FALSE)
  vec <- fit$g[-(1:M), ] / fit$C
  best <- trunc_error(vec, fit$mu_psi, fit$C, 3)
  for (C in c(0.01, 0.1, 1, 10, 100, 1000)) {
    expect_lte(best, 1.05 * trunc_error(vec, fit$mu_psi, C, 3))
  }
})

test_that("`jointFPCAh()` chooses a near-optimal balance value", {
  fit <- jointFPCAh(warp, srvf = FALSE, showplot = FALSE)
  C0 <- sqrt(sum(apply(fit$qn1, 1, var)) / sum(apply(fit$h, 1, var)))
  s <- svd(cov(t(rbind(fit$qn1, C0 * fit$h))))$d
  k <- which(cumsum(s) >= 0.99 * sum(s))[1]
  best <- trunc_error(fit$h, NULL, fit$C, k)
  for (C in c(0.01, 0.1, 1, 10, 100, 1000)) {
    expect_lte(best, 1.05 * trunc_error(fit$h, NULL, C, k))
  }
})

test_that("the balance value does not depend on a vertical shift", {
  for (fpca in list(
    function(w) jointFPCA(w, no = 3, srvf = FALSE, showplot = FALSE),
    function(w) jointFPCAh(w, srvf = FALSE, showplot = FALSE)
  )) {
    C <- fpca(warp)$C
    for (shift in c(-100, 100)) {
      shifted <- warp
      shifted$f0 <- warp$f0 + shift
      shifted$fn <- warp$fn + shift
      expect_equal(fpca(shifted)$C, C, tolerance = 1e-3)
    }
  }
})

test_that("the balance value is identified without truncation and with srvfs", {
  Cs <- c(
    jointFPCA(warp, no = M, showplot = FALSE)$C,
    jointFPCA(warp, var_exp = 0.95, showplot = FALSE)$C,
    jointFPCAh(warp, showplot = FALSE)$C
  )
  expect_true(all(is.finite(Cs) & Cs > 0))
})

test_that("a supplied balance value is used as is", {
  expect_equal(jointFPCA(warp, C = 2, showplot = FALSE)$C, 2)
  expect_equal(jointFPCAh(warp, C = 2, showplot = FALSE)$C, 2)
})

test_that("principal directions move features the way the data do", {
  t <- seq(0, 1, length.out = 101)
  center <- 0.4 + 0.05 * as.vector(scale((1:15)^1.5))
  f <- sapply(center, function(m) exp(-(t - m)^2 / (2 * 0.08^2)))
  moving <- suppressMessages(time_warping(f, t))
  peak <- function(x) t[which.max(x)]
  for (fpca in list(jointFPCA, jointFPCAh)) {
    for (srvf in c(FALSE, TRUE)) {
      fit <- fpca(moving, srvf = srvf, showplot = FALSE)
      line <- stats::lm(center ~ as.matrix(fit$coef)[, 1])$coefficients
      expected <- line[1] + line[2] * c(-1, 0, 1) * sqrt(fit$latent[1])
      expect_lt(max(abs(apply(fit$f_pca[, , 1], 2, peak) - expected)), 0.02)
    }
  }
})

test_that("`joint_gauss_model()` samples keep the link between height and location", {
  t <- seq(0, 1, length.out = 101)
  center <- 0.4 + 0.05 * as.vector(scale((1:15)^1.5))
  # taller bumps sit further to the right
  f <- sapply(center, function(m) (1 + 4 * (m - 0.4)) * exp(-(t - m)^2 / (2 * 0.08^2)))
  moving <- suppressMessages(time_warping(f, t))
  set.seed(1)
  out <- joint_gauss_model(moving, n = 200)
  peak <- t[apply(out$ft, 2, which.max)]
  expect_gt(cor(peak, apply(out$ft, 2, max)), 0.9)
  # gams are warps from the original to the aligned samples: fs = ft(gams)
  fs <- sapply(1:200, function(i) warp_f_gamma(out$ft[, i], t, out$gams[, i]))
  expect_lt(max(abs(fs - out$fs)), 0.05)
})
