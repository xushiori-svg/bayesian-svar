library(tidyverse)
library(coda)

macro <- read_csv("data/macro_quarterly.csv", show_col_types = FALSE)

samples <- list(
  early = list(rate = "ffr", from = "1965-01-01", to = "2007-10-01"),
  recent = list(rate = "gs1", from = "1985-01-01", to = as.character(max(macro$date)))
)

covid_quarters <- as.Date(c("2020-04-01", "2020-07-01", "2020-10-01", "2021-01-01"))
p <- 4
H <- 20
n_iter <- 6000
burn <- 1000

lagmat <- function(Y, p) {
  do.call(cbind, lapply(1:p, function(l) Y[(p + 1 - l):(nrow(Y) - l), , drop = FALSE]))
}

estimate_svar <- function(spec) {
  set.seed(2026)
  dat <- macro %>%
    filter(date >= as.Date(spec$from) %m-% months(3 * p), date <= as.Date(spec$to)) %>%
    transmute(date, gdp, infl, rate = .data[[spec$rate]])
  vars <- c("gdp", "infl", "rate")
  Y_all <- as.matrix(dat[, vars])
  n <- length(vars)

  dates <- dat$date[(p + 1):nrow(dat)]
  in_sample <- covid_quarters[covid_quarters %in% dates]
  D <- outer(as.numeric(dates), as.numeric(in_sample), "==") * 1
  n_dummy <- ncol(D)

  Y <- Y_all[(p + 1):nrow(Y_all), ]
  X <- cbind(1, lagmat(Y_all, p), D)
  T_obs <- nrow(Y)
  k <- ncol(X)

  sigma_ar <- sapply(1:n, function(i) {
    x <- cbind(1, lagmat(Y_all[, i, drop = FALSE], p))
    sd(lm.fit(x, Y[, i])$residuals)
  })

  lambda1 <- 0.2
  lambda2 <- 0.5
  B0 <- matrix(0, k, n)
  V0 <- matrix(100^2, k, n)
  for (l in 1:p) {
    for (j in 1:n) {
      row <- 1 + (l - 1) * n + j
      for (i in 1:n) {
        V0[row, i] <- if (i == j) (lambda1 / l)^2 else (lambda1 * lambda2 * sigma_ar[i] / (l * sigma_ar[j]))^2
      }
    }
  }
  B0[2:(n + 1), ] <- diag(n)
  b0 <- as.vector(B0)
  V0_inv <- diag(1 / as.vector(V0))
  S0 <- diag(sigma_ar^2)
  nu0 <- n + 2
  XtX <- crossprod(X)
  XtY <- crossprod(X, Y)

  draw_B <- function(Sigma) {
    Sigma_inv <- solve(Sigma)
    V1 <- solve(V0_inv + kronecker(Sigma_inv, XtX))
    b1 <- V1 %*% (V0_inv %*% b0 + as.vector(XtY %*% Sigma_inv))
    matrix(b1 + t(chol(V1)) %*% rnorm(k * n), k, n)
  }

  draw_Sigma <- function(B) {
    E <- Y - X %*% B
    solve(rWishart(1, nu0 + T_obs, solve(S0 + crossprod(E)))[, , 1])
  }

  irf_draw <- function(B, Sigma) {
    A <- t(B[2:(n * p + 1), ])
    comp <- rbind(A, cbind(diag(n * (p - 1)), matrix(0, n * (p - 1), n)))
    P <- t(chol(Sigma))
    state <- c(P[, n] / P[n, n], rep(0, n * (p - 1)))
    out <- matrix(NA, H + 1, n)
    for (h in 0:H) {
      out[h + 1, ] <- state[1:n]
      state <- comp %*% state
    }
    out
  }

  run_chain <- function(Sigma) {
    keep <- n_iter - burn
    irf <- array(NA, c(keep, H + 1, n))
    mon <- matrix(NA, keep, 5)
    for (s in 1:n_iter) {
      B <- draw_B(Sigma)
      Sigma <- draw_Sigma(B)
      if (s > burn) {
        r <- irf_draw(B, Sigma)
        irf[s - burn, , ] <- r
        mon[s - burn, ] <- c(B[2, 1], B[4, 3], chol(Sigma)[n, n], r[9, 1], r[9, 2])
      }
    }
    colnames(mon) <- c("GDP own lag 1", "Rate own lag 1", "Policy shock size (pp)",
                       "GDP response after 8 quarters", "Inflation response after 8 quarters")
    list(irf = irf, monitor = mcmc(mon))
  }

  chains <- lapply(list(diag(sigma_ar^2), 10 * diag(sigma_ar^2)), run_chain)
  list(irfs = lapply(chains, `[[`, "irf"),
       monitor = mcmc.list(lapply(chains, `[[`, "monitor")),
       vars = vars, H = H, quarters = T_obs,
       period = paste(format(min(dates)), "to", format(max(dates))))
}

fits <- lapply(samples, estimate_svar)

diag_table <- imap_dfr(fits, function(f, name) {
  tibble(
    sample = name,
    parameter = varnames(f$monitor),
    r_hat = gelman.diag(f$monitor, autoburnin = FALSE, multivariate = FALSE)$psrf[, 1],
    effective_draws = effectiveSize(f$monitor)
  )
})

dir.create("results", showWarnings = FALSE)
write_csv(diag_table, "results/mcmc_diagnostics.csv")
saveRDS(fits, "results/posterior_draws.rds")
print(diag_table, n = Inf)
walk2(fits, names(fits), ~ cat(.y, ":", .x$quarters, "quarters,", .x$period, "\n"))
