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






