library(tidyverse)
library(coda)

set.seed(2026)

macro <- read_csv("data/macro_quarterly.csv", show_col_types = FALSE)
vars <- c("gdp", "infl", "rate")
Y_all <- as.matrix(macro[, vars])
n <- length(vars)
p <- 4

lagmat <- function(Y, p) {
  do.call(cbind, lapply(1:p, function(l) Y[(p + 1 - l):(nrow(Y) - l), , drop = FALSE]))
}

covid_quarters <- as.Date(c("2020-04-01", "2020-07-01", "2020-10-01", "2021-01-01"))
dates <- macro$date[(p + 1):nrow(macro)]
D <- sapply(covid_quarters, function(q) as.numeric(dates == q))
Y <- Y_all[(p + 1):nrow(Y_all), ]
X <- cbind(1, lagmat(Y_all, p), D)
n_dummy <- ncol(D)
T_obs <- nrow(Y)
k <- ncol(X)

sigma_ar <- sapply(1:n, function(i) {
  y <- Y_all[(p + 1):nrow(Y_all), i]
  x <- cbind(1, lagmat(Y_all[, i, drop = FALSE], p))
  sd(lm.fit(x, y)$residuals)
})

lambda1 <- 0.2
lambda2 <- 0.5
B0 <- matrix(0, k, n)
V0 <- matrix(0, k, n)
V0[1, ] <- 100^2
V0[(k - n_dummy + 1):k, ] <- 100^2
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

run_chain <- function(n_iter, Sigma_start) {
  Sigma <- Sigma_start
  out_B <- array(NA, c(n_iter, k, n))
  out_S <- array(NA, c(n_iter, n, n))
  for (s in 1:n_iter) {
    B <- draw_B(Sigma)
    Sigma <- draw_Sigma(B)
    out_B[s, , ] <- B
    out_S[s, , ] <- Sigma
  }
  list(B = out_B, Sigma = out_S)
}

n_iter <- 6000
burn <- 1000
starts <- list(diag(sigma_ar^2), 10 * diag(sigma_ar^2))
chains <- lapply(starts, function(S) run_chain(n_iter, S))
chains <- lapply(chains, function(ch) list(B = ch$B[-(1:burn), , ], Sigma = ch$Sigma[-(1:burn), , ]))

irf_draw <- function(B, Sigma, H = 20) {
  A <- t(B[2:(n * p + 1), ])
  comp <- rbind(A, cbind(diag(n * (p - 1)), matrix(0, n * (p - 1), n)))
  P <- t(chol(Sigma))
  shock <- P[, n] / P[n, n]
  out <- matrix(NA, H + 1, n)
  state <- c(shock, rep(0, n * (p - 1)))
  for (h in 0:H) {
    out[h + 1, ] <- state[1:n]
    state <- comp %*% state
  }
  out
}

H <- 20
irfs <- lapply(chains, function(ch) {
  m <- dim(ch$B)[1]
  arr <- array(NA, c(m, H + 1, n))
  for (s in 1:m) arr[s, , ] <- irf_draw(ch$B[s, , ], ch$Sigma[s, , ], H)
  arr
})

monitor <- function(ch, irf) {
  cbind(
    `GDP own lag 1` = ch$B[, 2, 1],
    `Rate own lag 1` = ch$B[, 4, 3],
    `Policy shock size (pp)` = apply(ch$Sigma, 1, function(S) chol(S)[n, n]),
    `GDP response after 8 quarters` = irf[, 9, 1],
    `Inflation response after 8 quarters` = irf[, 9, 2]
  )
}

mc <- mcmc.list(lapply(1:2, function(c) mcmc(monitor(chains[[c]], irfs[[c]]))))
diag_table <- tibble(
  parameter = colnames(mc[[1]]),
  r_hat = gelman.diag(mc, autoburnin = FALSE, multivariate = FALSE)$psrf[, 1],
  effective_draws = effectiveSize(mc)
)

dir.create("results", showWarnings = FALSE)
write_csv(diag_table, "results/mcmc_diagnostics.csv")
saveRDS(list(irfs = irfs, monitor = mc, vars = vars, H = H), "results/posterior_draws.rds")
print(diag_table)
