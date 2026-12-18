###############################################################################
# Bayesian Data Analysis - Project, Part 2A (Questions 1-5)
# Interval-censored CPU chip thickness: Gamma(theta1, theta2) model,
# independent Metropolis-Hastings sampler.
# Packages: coda, ggplot2
###############################################################################

library(coda)
library(ggplot2)

# Data: interval [L_i, R_i] containing the true thickness of chip i
L <- c(4.124, 1.152, 0.112, 1.809, 4.058, 3.493, 3.017, 1.226, 1.655, 1.529,
       2.188, 3.866, 3.401, 2.199, 2.325, 3.138, 1.684, 0.231, 2.293, 6.247,
       5.807, 3.110, 5.756, 1.730, 2.853, 3.977, 2.342, 4.678, 4.443, 3.147)
R <- c(4.849, 2.779, 2.895, 4.107, 4.987, 6.474, 4.081, 4.862, 3.435, 4.097,
       2.754, 5.924, 5.748, 4.338, 3.047, 5.127, 4.415, 1.938, 4.949, 8.366,
       7.337, 5.457, 7.410, 3.144, 4.420, 5.005, 5.289, 5.586, 4.793, 3.952)


# ---- Q1: Log-likelihood ------------------------------------------------------
loglik <- function(theta) {
  prob <- pgamma(R, shape = theta[1], rate = theta[2]) -
          pgamma(L, shape = theta[1], rate = theta[2])
  if (any(!is.finite(prob)) || any(prob <= 0)) return(-Inf)
  sum(log(prob))
}


# ---- Q2: Priors theta_k ~ Gamma(a_k, b_k) ------------------------------------
prior <- c(a1 = 0.01, b1 = 0.01, a2 = 0.01, b2 = 0.01)


# ---- Q3: Independent Metropolis-Hastings -------------------------------------

# Log-posterior on phi = log(theta), including the log-Jacobian phi1 + phi2
log_post_phi <- function(phi) {
  theta <- exp(phi)
  ll <- loglik(theta)
  if (!is.finite(ll)) return(-Inf)
  ll + (prior["a1"] - 1) * phi[1] - prior["b1"] * theta[1] +
       (prior["a2"] - 1) * phi[2] - prior["b2"] * theta[2] +
       phi[1] + phi[2]
}

# Proposal location and scale: posterior mode and Laplace covariance,
# starting the optimiser at method-of-moments estimates from the midpoints
midpoints <- (L + R) / 2
theta_mom <- c(mean(midpoints)^2 / var(midpoints), mean(midpoints) / var(midpoints))
opt <- optim(log(theta_mom), function(phi) -as.numeric(log_post_phi(phi)),
             method = "BFGS", hessian = TRUE)
phi_mode <- opt$par
Sigma_L  <- solve(opt$hessian)

# Multivariate t log-density and generator (df = Inf gives the Gaussian)
dmvt_log <- function(x, mu, Sigma, df) {
  d <- length(mu); dev <- x - mu
  mahal  <- as.numeric(t(dev) %*% solve(Sigma, dev))
  logdet <- as.numeric(determinant(Sigma, logarithm = TRUE)$modulus)
  if (is.infinite(df)) return(-(d / 2) * log(2 * pi) - 0.5 * logdet - 0.5 * mahal)
  lgamma((df + d) / 2) - lgamma(df / 2) - (d / 2) * log(df * pi) -
    0.5 * logdet - ((df + d) / 2) * log(1 + mahal / df)
}
rmvt_one <- function(mu, Sigma, df) {
  z <- as.numeric(t(chol(Sigma)) %*% rnorm(length(mu)))
  if (is.infinite(df)) return(mu + z)
  mu + z / sqrt(rchisq(1, df) / df)
}

# Sampler: accept with probability min{1, w(candidate) / w(current)}, w = pi / q
run_imh <- function(n_iter, init_theta, mu_prop, Sigma_prop, df = 5) {
  draws  <- matrix(NA_real_, n_iter, 2, dimnames = list(NULL, c("theta1", "theta2")))
  phi    <- log(init_theta)
  lp     <- log_post_phi(phi)
  lq     <- dmvt_log(phi, mu_prop, Sigma_prop, df)
  accept <- logical(n_iter)
  for (m in seq_len(n_iter)) {
    phi_star <- rmvt_one(mu_prop, Sigma_prop, df)
    lp_star  <- log_post_phi(phi_star)
    lq_star  <- dmvt_log(phi_star, mu_prop, Sigma_prop, df)
    log_alpha <- (lp_star - lp) + (lq - lq_star)
    if (is.finite(log_alpha) && log(runif(1)) < log_alpha) {
      phi <- phi_star; lp <- lp_star; lq <- lq_star
      accept[m] <- TRUE
    }
    draws[m, ] <- exp(phi)
  }
  list(draws = draws, accept_rate = mean(accept),
       first_accept = which(accept)[1], init_theta = init_theta)
}

# Mean and SD of thickness for each draw (used in Q3 tuning and Q5)
derive <- function(m) cbind(theta1 = m[, "theta1"], theta2 = m[, "theta2"],
                            mu    = m[, "theta1"] / m[, "theta2"],
                            sigma = sqrt(m[, "theta1"]) / m[, "theta2"])

# Three chains, t_5 proposal with scale 1.2 * Sigma_L
set.seed(2026)
n_iter  <- 20000
burn_in <- 2000
df_prop <- 5
inflate <- 1.2
Sigma_prop <- inflate * Sigma_L
inits <- list(c(1, 1), c(20, 2), c(3, 0.3))

chains_raw <- lapply(inits, function(init)
  run_imh(n_iter, init, phi_mode, Sigma_prop, df = df_prop))
keep <- (burn_in + 1):n_iter
mcmc_chains <- mcmc.list(lapply(chains_raw, function(ch) mcmc(ch$draws[keep, ])))

# Starting values and acceptance rates (Table 1)
start_tab <- data.frame(
  chain            = seq_along(chains_raw),
  init_theta1      = sapply(chains_raw, function(ch) ch$init_theta[1]),
  init_theta2      = sapply(chains_raw, function(ch) ch$init_theta[2]),
  first_acceptance = sapply(chains_raw, `[[`, "first_accept"),
  acceptance_pct   = round(100 * sapply(chains_raw, `[[`, "accept_rate"), 2))

# Tuning comparison: one chain per (df, inflation) setting
tune_grid <- expand.grid(inflate = c(1, 1.2, 1.5), df = c(3, 5, 10, Inf))
tune_tab <- do.call(rbind, lapply(seq_len(nrow(tune_grid)), function(j) {
  set.seed(11)
  ch <- run_imh(n_iter, theta_mom, phi_mode, tune_grid$inflate[j] * Sigma_L,
                df = tune_grid$df[j])
  m <- derive(ch$draws[keep, ])
  data.frame(df = tune_grid$df[j], inflate = tune_grid$inflate[j],
             acceptance_pct = round(100 * ch$accept_rate, 1),
             ESS_mu = round(effectiveSize(m[, "mu"])),
             mu = round(mean(m[, "mu"]), 3), sigma = round(mean(m[, "sigma"]), 3),
             row.names = NULL)
}))

# Importance weights w = pi / q on 50,000 draws from the proposal
set.seed(1)
n_iw  <- 50000
phi_q <- t(replicate(n_iw, rmvt_one(phi_mode, Sigma_prop, df_prop)))
log_w <- apply(phi_q, 1, log_post_phi) -
         apply(phi_q, 1, dmvt_log, mu = phi_mode, Sigma = Sigma_prop, df = df_prop)
w <- exp(log_w - max(log_w))
iw_max_over_mean <- max(w) / mean(w)
iw_efficiency    <- sum(w)^2 / sum(w^2) / n_iw

# Figure 1: target vs proposal on the log scale
g1 <- seq(phi_mode[1] - 5 * sqrt(Sigma_L[1, 1]), phi_mode[1] + 5 * sqrt(Sigma_L[1, 1]), length = 150)
g2 <- seq(phi_mode[2] - 5 * sqrt(Sigma_L[2, 2]), phi_mode[2] + 5 * sqrt(Sigma_L[2, 2]), length = 150)
grid_phi <- expand.grid(phi1 = g1, phi2 = g2)
lp_grid  <- apply(grid_phi, 1, log_post_phi)
cell     <- diff(g1[1:2]) * diff(g2[1:2])
grid_phi$target   <- exp(lp_grid - max(lp_grid)) / sum(exp(lp_grid - max(lp_grid)) * cell)
grid_phi$proposal <- exp(apply(grid_phi[, 1:2], 1, dmvt_log,
                               mu = phi_mode, Sigma = Sigma_prop, df = df_prop))
theta_mat <- as.matrix(mcmc_chains)
thin_idx  <- seq(1, nrow(theta_mat), length.out = 2000)
lev <- max(grid_phi$target) * c(0.01, 0.1, 0.3, 0.6, 0.9)

p_contour <- ggplot(grid_phi, aes(phi1, phi2)) +
  geom_point(data = data.frame(phi1 = log(theta_mat[thin_idx, "theta1"]),
                               phi2 = log(theta_mat[thin_idx, "theta2"])),
             colour = "grey60", size = 0.4, alpha = 0.6) +
  geom_contour(aes(z = target), breaks = lev, colour = "steelblue4", linewidth = 0.6) +
  geom_contour(aes(z = proposal), breaks = lev, colour = "darkorange2",
               linetype = "dashed", linewidth = 0.6) +
  labs(x = expression(phi[1] == log(theta[1])), y = expression(phi[2] == log(theta[2]))) +
  theme_bw(base_size = 10)
print(p_contour)


# ---- Q4: Convergence and mixing diagnostics ----------------------------------

# Figure 2: trace plots, one panel per chain
df_tr <- do.call(rbind, lapply(seq_along(mcmc_chains), function(i) {
  m <- as.matrix(mcmc_chains[[i]])
  data.frame(Iteration = keep, Chain = paste("Chain", i),
             theta1 = m[, "theta1"], theta2 = m[, "theta2"])
}))
trace_plot <- function(var, lab) ggplot(df_tr, aes(Iteration, .data[[var]])) +
  geom_line(linewidth = 0.15, colour = "grey25") +
  facet_wrap(~Chain, ncol = 1) + labs(y = lab) + theme_bw(base_size = 9)
p_trace1 <- trace_plot("theta1", expression(theta[1]))
p_trace2 <- trace_plot("theta2", expression(theta[2]))
print(p_trace1)
print(p_trace2)

# Figure 3: autocorrelation, lags 1-20
df_acf <- do.call(rbind, lapply(seq_along(mcmc_chains), function(i) {
  a <- autocorr(mcmc_chains[[i]], lags = 1:20)
  data.frame(Lag = rep(1:20, 2), Chain = factor(i),
             Parameter = rep(c("theta1", "theta2"), each = 20),
             ACF = c(a[, "theta1", "theta1"], a[, "theta2", "theta2"]))
}))
acf_plot <- function(var, lab) ggplot(subset(df_acf, Parameter == var),
                                      aes(Lag, ACF, fill = Chain)) +
  geom_col(position = "dodge", width = 0.8) + labs(title = lab) +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
p_acf1 <- acf_plot("theta1", expression(theta[1]))
p_acf2 <- acf_plot("theta2", expression(theta[2]))
print(p_acf1)
print(p_acf2)

# Gelman-Rubin R-hat, effective sample size, Geweke Z, lag-1 autocorrelation (coda)
bgr_diag <- gelman.diag(mcmc_chains, autoburnin = FALSE, multivariate = TRUE)
ess_vals <- effectiveSize(mcmc_chains)
geweke_z <- sapply(mcmc_chains, function(ch) geweke.diag(ch)$z)
dimnames(geweke_z) <- list(c("theta1", "theta2"), paste("Chain", 1:3))
acf_lag1 <- sapply(mcmc_chains, function(ch) diag(autocorr(ch, lags = 1)[1, , ]))
dimnames(acf_lag1) <- dimnames(geweke_z)


# ---- Q5: Posterior mean and SD of thickness ----------------------------------
derived_chains <- mcmc.list(lapply(mcmc_chains, function(ch) mcmc(derive(as.matrix(ch)))))
post_mat    <- as.matrix(derived_chains)[, c("mu", "sigma")]
ess_derived <- effectiveSize(derived_chains)[c("mu", "sigma")]

summary_q5 <- data.frame(
  quantity  = c("mu", "sigma"),
  post_mean = colMeans(post_mat),
  post_sd   = apply(post_mat, 2, sd),
  mcse      = apply(post_mat, 2, sd) / sqrt(ess_derived),
  q2.5      = apply(post_mat, 2, quantile, 0.025),
  median    = apply(post_mat, 2, median),
  q97.5     = apply(post_mat, 2, quantile, 0.975),
  row.names = NULL)

# Figure 4: posterior histograms with mean (solid) and 95% CI (dashed)
hist_plot <- function(x, lab, col) {
  ggplot(data.frame(x = x), aes(x)) +
    geom_histogram(aes(y = after_stat(density)), bins = 50, fill = col, alpha = 0.8) +
    geom_vline(xintercept = mean(x), colour = "darkred", linewidth = 0.8) +
    geom_vline(xintercept = quantile(x, c(0.025, 0.975)), colour = "darkred", linetype = "dashed") +
    labs(x = lab, y = "Posterior density") + theme_bw(base_size = 9)
}
p_hist_mu  <- hist_plot(post_mat[, "mu"], expression(mu == theta[1] / theta[2]), "steelblue")
p_hist_sig <- hist_plot(post_mat[, "sigma"], expression(sigma == sqrt(theta[1]) / theta[2]), "darkorange2")
print(p_hist_mu)
print(p_hist_sig)


# ---- Results -----------------------------------------------------------------
print(start_tab)                                       # Q3: starting values, acceptance
print(tune_tab)                                        # Q3: tuning comparison
print(c(max_over_mean = iw_max_over_mean,
        efficiency_pct = 100 * iw_efficiency))         # Q3: importance weights
print(bgr_diag)                                        # Q4: Gelman-Rubin
print(ess_vals)                                        # Q4: effective sample size
print(geweke_z)                                        # Q4: Geweke Z
print(acf_lag1)                                        # Q4: lag-1 autocorrelation
print(summary_q5, digits = 4)                          # Q5: posterior summaries
