#=========Q11===========
set.seed(2025)

# Data and prior parameters
y <- c(4, 1, 5, 14, 3, 19, 7, 6)
t <- c(95, 16, 63, 126, 6, 32, 16, 19)

n <- length(y)
alpha <- 1.8
gamma <- 0.01
delta <- 1

M <- 35000
burn_in <- 5000

# Initial values
lambda <- (y + alpha) / (t + 1)
beta <- (n * alpha + gamma) / (delta + sum(lambda))

# Store samples
samples <- matrix(0, nrow = M, ncol = n + 1)
colnames(samples) <- c(paste0("lambda", 1:n), "beta")

# Gibbs sampling
for (m in 1:M) {
  
  lambda <- rgamma(n, shape = y + alpha,
                   rate = t + beta)
  
  beta <- rgamma(1, shape = n * alpha + gamma,
                 rate = delta + sum(lambda))
  
  samples[m, ] <- c(lambda, beta)
}

# Remove burn-in
post_chain <- samples[(burn_in + 1):M, ]

# Acceptance rate
acceptance_rate <- 1
acceptance_rate


#=========Q12===========
library(coda)

chain <- mcmc(post_chain)

# Geweke convergence diagnostic
geweke.diag(chain)

# Heidelberger-Welch diagnostic
heidel.diag(chain)


#=========Q13===========

y6 <- 32 * post_chain[, "lambda6"]

mean_y6 <- mean(y6)
y6_ci <- quantile(y6, probs = c(0.025, 0.975))

round(mean_y6)
round(y6_ci)


#=========Q14===========

lambda6 <- post_chain[, "lambda6"]

prob_lambda6 <- mean(lambda6 > 0.53)
prob_lambda6
