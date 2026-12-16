#======================Part2:Random-walk Metropolis algorithm=================
#=========Q4===========
y <- c(4,1,5,14,3,19,7,6)
t <- c(95,16,63,126,6,32,16,19)
n <- length(y)
alpha <- 1.8
gamma <- 0.01
delta <- 1

# Gradient 
grad_log <- function(theta) {
  lamda_tilde  <- theta[1:n]
  beta_tilde   <- theta[n+1]
  exp_lam   <- exp(lamda_tilde)
  exp_beta  <- exp(beta_tilde)
  grad_lam  <- (y + alpha) - exp_lam *(t + exp_beta)
  grad_beta <- (n *alpha + gamma) - exp_beta *(delta + sum(exp_lam))
  
  return(c(grad_lam, grad_beta))
}

# Hessian 
hess_log <- function(theta){
  lamda_tilde  <- theta[1:n]
  beta_tilde   <- theta[n+1]
  exp_lam   <- exp(lamda_tilde)
  exp_beta  <- exp(beta_tilde)
  H <- matrix(0, nrow = n + 1, ncol = n + 1)
  diag(H)[1:n] <- -exp_lam * (t + exp_beta)
  H[1:n, n+1]  <- -exp_beta*exp_lam
  H[n+1, 1:n]  <- -exp_beta*exp_lam
  H[n+1, n+1]  <- -exp_beta * (delta +sum(exp_lam))
  
  return(H)
}

# NR algorithm
theta <- rep(0, n + 1)
tolerance <- 1e-8
N <- 100

for(i in 1:N){
  g <- grad_log(theta)
  H <- hess_log(theta)
  step <- solve(H, g)
  theta_new <- theta - step
  if(max(abs(step))< tolerance) {
    theta <- theta_new
    break
  }
  theta <- theta_new
}
theta_NR <- round(theta, 5)
print(theta_NR)

#=========Q5===========
H_star <- hess_log(theta_NR)

# Covariance matrix of the Laplace approximation
Sigma_star <- round(solve(-H_star), 5)
print(Sigma_star)

#=========Q6===========
library(mvtnorm)
# Log-posterior density function (from Q2)
log_post <- function(theta) {
  lam_tilde  <- theta[1:n]
  beta_tilde <- theta[n + 1]
  
  (n * alpha + gamma) * beta_tilde + 
    sum((y + alpha) * lam_tilde - exp(lam_tilde) * (t + exp(beta_tilde))) - 
    delta * exp(beta_tilde)
}
# Random-Walk Metropolis
M       <- 35000
burn_in <- 5000
rwm <- function(c){
  set.seed(1995)
  sigma_tilde <- c * Sigma_star
  theta_chain      <- matrix(0, nrow = M, ncol = n +1)
  theta_current    <- theta_NR
  log_post_current <- log_post(theta_current)
  theta_chain[1, ] <- theta_current

  n_accept <- 0

  for (m in 2:M) {
  theta_new <- rmvnorm(1, mean = theta_current, sigma = sigma_tilde)[1, ]
  log_post_new <- log_post(theta_new)
  
  if (log(runif(1)) < (log_post_new - log_post_current)) {
    theta_current    <- theta_new
    log_post_current <- log_post_new
    if (m > burn_in) {
      n_accept <- n_accept + 1
    }
  }
  
  theta_chain[m, ] <- theta_current
}

  list(chain = theta_chain, acc_rate = n_accept / (M - burn_in))
}

# Tune c 
c_val <- c(0.60, 0.65, 0.70, 0.75, 0.76, 0.77, 0.78, 0.79, 0.80)
rates  <- sapply(c_val, function(c) rwm(c)$acc_rate)

c <- c_val[which.min(abs(rates - 0.23))]

# Final chain and acceptance rate
final_res   <- rwm(c)
theta_chain <- final_res$chain
acc_rate    <- final_res$acc_rate

data.frame(c = c_val, acc_rate = round(rates, 5))
c
acc_rate

#=========Q7===========
post_chain <- theta_chain[(burn_in + 1):M, ]
y4 <- 126 * exp(post_chain[, 4])
mean_y4 <- mean(y4)
y4_ci   <- quantile(y4, probs = c(0.025, 0.975))
round(mean_y4)
round(y4_ci)

#=========Q8===========
lambda4 <- exp(post_chain[, 4])
prob_lambda4 <- mean(lambda4 > 0.11)
prob_lambda4






#==============================Part 1==============================
library(dplyr)
library(rjags)
library(coda)
library(ggplot2)
library(lme4)
library(xtable)
load.module("glm")


#====================Preprocess Data================================
df <- readRDS("GSPS.RData")

glimpse(df)
df <- inner_join(df,
  df |>
    group_by(id) |>
    summarize(birth_cohort = round(median(year - age)), .groups = "drop"),
  by = "id"
)

mean_age <- mean(df$age)
mean_bc  <- mean(df$birth_cohort)

df <- df |>
  mutate(
    age_c          = age - mean_age,
    age_c2          = age_c^2,
    birth_cohort_c = birth_cohort - mean_bc,
    birth_cohort_c2 = birth_cohort_c^2,
    id_idx         = as.integer(factor(id))
  )

N         <- nrow(df)
N_patient <- length(unique(df$id))

jags_data <- list(
  N              = N,
  N_patient      = N_patient,
  docvis         = df$docvis,
  id             = df$id_idx,
  age_c           = df$age_c,
  age_c2          = df$age_c2,
  birth_cohort_c  = df$birth_cohort_c,
  birth_cohort_c2 = df$birth_cohort_c2
)

#========================== JAGS Models =============================
#== Model 1
model1 <- "
model {
  for (j in 1:N) {
    docvis[j] ~ dpois(lamda[j])
    log(lamda[j]) <- beta0 + beta1 * age_c[j] + beta2 * age_c2[j] + b[id[j]]
  }
  for (i in 1:N_patient) {
  b[i] ~ dnorm(0, tau_b)
  }
  
  beta0   ~ dnorm(0, 0.1)
  beta1   ~ dnorm(0, 0.1)
  beta2   ~ dnorm(0, 0.1)
  sigma_b ~ dnorm(0, 1) T(0, )
  tau_b   <- 1 / (sigma_b * sigma_b)
}
"

#== Model 2 
model2 <- "
model {
  for (j in 1:N) {
    docvis[j] ~ dpois(lambda[j])
    log(lambda[j]) <- beta0 + beta1 * age_c[j] + beta2 * age_c2[j] +
                      gamma1 * birth_cohort_c[j] + gamma2 * birth_cohort_c2[j] +
                      b[id[j]]
  }
  for (i in 1:N_patient) {
    b[i] ~ dnorm(0, tau_b)
  }

  beta0   ~ dnorm(0, 0.1)
  beta1   ~ dnorm(0, 0.1)
  beta2   ~ dnorm(0, 0.1)
  gamma1  ~ dnorm(0, 0.1)
  gamma2  ~ dnorm(0, 0.1)
  sigma_b ~ dnorm(0, 1) T(0, )
  tau_b   <- 1 / (sigma_b * sigma_b)
}
"
#===============================Fit models via MCMC ==============
set.seed(123)

inits1 <- function() {
  list(
    beta0   = rnorm(1, 0, 0.2),
    beta1   = 0,
    beta2   = 0,
    sigma_b = runif(1, 0.5, 1.2)
  )
}

inits2 <- function() {
  list(
    beta0   = rnorm(1, 0, 0.2),
    beta1   = 0,
    beta2   = 0,
    gamma1  = 0,
    gamma2  = 0,
    sigma_b = runif(1, 0.5, 1.2)
  )
}


#== Fit Model 1
jm1 <- jags.model(
  textConnection(model1),
  data     = jags_data,
  inits    = inits1,
  n.chains = 3,
  n.adapt  = 1000
)
update(jm1, 2000) 
sample_m1 <- coda.samples(
  jm1,
  variable.names = c("beta0", "beta1", "beta2", "sigma_b"),
  n.iter         = 6000,
  thin           = 3
)

#== Fit Model 2
jm2 <- jags.model(
  textConnection(model2),
  data     = jags_data,
  inits    = inits2,
  n.chains = 3,
  n.adapt  = 1000
)
update(jm2, 2000)
sample_m2 <- coda.samples(
  jm2,
  variable.names = c("beta0", "beta1", "beta2", "gamma1", "gamma2", "sigma_b"),
  n.iter         = 6000,
  thin           = 3
)


saveRDS(sample_m1, "sample_m1.rds")
saveRDS(sample_m2, "sample_m2.rds")
#================ Summaries & Convergence diagnostics =====================
#=== Model 1 === 
# Trace plots
plot(sample_m1, trace = TRUE, density = FALSE)
plot(sample_m1[[1]], trace = TRUE, density = FALSE)
plot(sample_m1[[2]], trace = TRUE, density = FALSE)
plot(sample_m1[[3]], trace = TRUE, density = FALSE)

# Density plots
plot(sample_m1, trace = FALSE, density = TRUE)

# Comparison against GLMM
model1_c <- glmer(
  docvis ~ age_c + age_c2 + (1 | id),
  data = df,
  family = poisson(link = "log")
)
summary(model1_c)

# Effective Sample Size
effectiveSize(sample_m1)

# Summary of model
summ1 <- summary(sample_m1)
summ1


# 5% MCSE against posterior SD ratio
sd_vals   <- summ1$statistics[, "SD"]
mcse_vals <- summ1$statistics[, "Time-series SE"]
mcse_vals / sd_vals # <= 5%

# Autocorrelation plot
acfplot(sample_m1)

# Cross correlation plot
crosscorr.plot(sample_m1)

# Gelman plot and diagnostic
gelman.plot(sample_m1, ask = FALSE)
gelman.diag(sample_m1)

# Geweke plot and diagnostic
geweke.diag(sample_m1)
geweke.plot(sample_m1[[1]], ask = FALSE)
geweke.plot(sample_m1[[2]], ask = FALSE)
geweke.plot(sample_m1[[3]], ask = FALSE)


#=== Model 2 ====

# Trace plots
plot(sample_m2, trace = TRUE, density = FALSE)
plot(sample_m2[[1]], trace = TRUE, density = FALSE)
plot(sample_m2[[2]], trace = TRUE, density = FALSE)
plot(sample_m2[[3]], trace = TRUE, density = FALSE)

# Density plots
plot(sample_m2, trace = FALSE, density = TRUE)

# Comparison against GLMM
model2_c <- glmer(
  docvis ~ age_c + age_c2 + birth_cohort_c + birth_cohort_c2 + (1 | id),
  data = df,
  family = poisson(link = "log")
)
summary(model2_c)

# Effective Sample Size
effectiveSize(sample_m2)

# Summary of model
summ2 <- summary(sample_m2)
summ2
xtable(summ2$statistics, digits = 5)
xtable(summ2$quantiles, digits = 5)

# 5% MCSE against posterior SD ratio
sd_vals   <- summ2$statistics[, "SD"]
mcse_vals <- summ2$statistics[, "Time-series SE"]
mcse_vals / sd_vals # <= 5%

# Autocorrelation plot
acfplot(sample_m2)

# Cross correlation plot
crosscorr.plot(sample_m2)

# Gelman plot and diagnostic
gelman.plot(sample_m2, ask = FALSE)
gelman.diag(sample_m2)

# Geweke plot and diagnostic
geweke.diag(sample_m2)
geweke.plot(sample_m2[[1]], ask = FALSE)
geweke.plot(sample_m2[[2]], ask = FALSE)
geweke.plot(sample_m2[[3]], ask = FALSE)


mat1 <- as.matrix(sample_m1)
mat2 <- as.matrix(sample_m2)

age_grid   <- seq(min(df$age), max(df$age), length.out = 100)
age_c_grid <- age_grid - mean_age

mu_age1 <- exp(outer(mat1[, "beta0"], rep(1, 100)) + outer(mat1[, "beta1"], age_c_grid) + outer(mat1[, "beta2"], age_c_grid^2))
mu_age2 <- exp(outer(mat2[, "beta0"], rep(1, 100)) + outer(mat2[, "beta1"], age_c_grid) + outer(mat2[, "beta2"], age_c_grid^2))

df_age <- bind_rows(
  data.frame(Model = "Model 1", age = age_grid, median = apply(mu_age1, 2, median),
             lower = apply(mu_age1, 2, quantile, 0.025), upper = apply(mu_age1, 2, quantile, 0.975)),
  data.frame(Model = "Model 2", age = age_grid, median = apply(mu_age2, 2, median),
             lower = apply(mu_age2, 2, quantile, 0.025), upper = apply(mu_age2, 2, quantile, 0.975))
)

ggplot(df_age, aes(x = age, y = median, color = Model, fill = Model)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1) +
  labs(title = "Estimated Age Curve (at mean birth cohort, b_i = 0)", x = "Age", y = "Expected Doctor Visits") +
  theme_minimal()

bc_grid   <- seq(min(df$birth_cohort), max(df$birth_cohort), length.out = 100)
bc_c_grid <- bc_grid - mean_bc

mu_bc2 <- exp(outer(mat2[, "beta0"], rep(1, 100)) + outer(mat2[, "gamma1"], bc_c_grid) + outer(mat2[, "gamma2"], bc_c_grid^2))

df_bc <- data.frame(
  birth_cohort = bc_grid,
  median = apply(mu_bc2, 2, median),
  lower  = apply(mu_bc2, 2, quantile, 0.025),
  upper  = apply(mu_bc2, 2, quantile, 0.975)
)

ggplot(df_bc, aes(x = birth_cohort, y = median)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#d93025", alpha = 0.2) +
  geom_line(color = "#d93025", linewidth = 1) +
  labs(title = "Estimated Birth Cohort Curve (Model 2, at mean age, b_i = 0)", x = "Birth Cohort", y = "Expected Doctor Visits") +
  theme_minimal()


