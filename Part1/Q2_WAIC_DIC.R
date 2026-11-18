##### Packages #####

library("rjags")
library(coda)
library(tidyverse)
library(lme4)
library(statmod)
library(xtable)

##### Reading data #####

# Loading and modifying GSPS data
GSPS = readRDS("Part1/Rdata/GSPS.RData")
GSPS = inner_join(GSPS, GSPS %>% group_by(id) %>% summarize(birth_cohort = round(median(year-age))))
GSPS = GSPS %>% mutate(age_c = age - mean(age), birth_cohort_c = birth_cohort - mean(birth_cohort))
N = nrow(GSPS)
N_patient = length(unique(GSPS$id)) # Amount of patients

# Indices of all observations belonging to each patient
patient_indices = split(seq_len(nrow(GSPS)), factor(GSPS$id))


# Loading model 1 samples
load(file ="Part1/Rdata/model1_samples.RData")

# Loading model 2 samples
load(file ="Part1/Rdata/model2_samples.RData")


##### Calculation of log(sum (exp(x))) using helper function ####

log_sum_exp = function(x) {
  m = max(x)
  m + log(sum(exp(x - m)))
}

#### Function for calculating patient marginal likelihood for S samples under model1 #####

calc_log_lik_patient_model1 = function(MCMC_samples = GSPS.sim1, S = 100, Q = 20, seed = 108) {
  
  # Posterior samples
  samples = as.matrix(MCMC_samples)
  beta0 = samples[, "beta[1]"]
  beta1 = samples[, "beta[2]"]
  beta2 = samples[, "beta[3]"]
  sigma_b = samples[, "sigma_b"]
  
  # Initializing gaussian quadrature
  gh = gauss.quad.prob(Q, dist = "normal")
  nodes = gh$nodes
  weights = gh$weights
  log_weights = log(weights)
  
  set.seed(seed)
  # Randomly select S posterior draws
  draw_idx = sample(seq_along(beta0), S)
  
  # Store patient-level marginal log-likelihoods
  # Dimensions: posterior draws x patients
  log_lik_patient_mat = matrix(NA_real_, nrow = S, ncol = N_patient)
  
  for (s in seq_len(S)) {
    
    # Taking a single posterior draw
    b0 = beta0[draw_idx[s]]
    b1 = beta1[draw_idx[s]]
    b2 = beta2[draw_idx[s]]
    sig_b = sigma_b[draw_idx[s]]
    
    # Linear predictor excluding random intercept for each observation (27326)
    eta0 = b0 + b1 * GSPS$age_c + b2 * GSPS$age_c^2
    
    
    for (i in seq_len(N_patient)) {
      
      # Vector of indices about patient i
      idx = patient_indices[[i]]
      
      # Vector y_i = (y_i1,y_i2,...y_it,...,y_in_i) 
      y_i = GSPS$docvis[idx]
      
      # Vector log_lambda_i = (log_lambda_i1,log_lambda_i2,...log_lambda_it,...,log_lambda_in_i) 
      log_lambda_i = eta0[idx]
      
      # Random intercept integration nodes
      b_nodes = sig_b * nodes
      
      # Applying  the Q (gaussian nodes) random intercepts to each log_lambda_it
      # -> Q x n_i matrix
      log_lambda_i_mat = outer(b_nodes, log_lambda_i,"+")
      
      # Per column (corresponds to y_it value) calculate
      # log(P(Y_it = y_it | lambda_it^(Q))), i.e. the individual log likelihood of
      # one observation, with lambda_it^(Q) being lambda_it
      # with a random intercept b = sigma_b * nodes[Q].
      # Then taking the sum of the log likelihoods (sum over the observations)
      # for each random intercept b
      ll_nodes = rowSums(dpois(y_i, lambda = exp(log_lambda_i_mat), log = TRUE))
      
      # Calculating the marginal log likelihood of patient i under sample s
      # using gaussian quadrature to circumvent integrating over the random intercept.
      # log_lik_patient is now an S x N_patient matrix
      log_lik_patient_mat[s, i] = log_sum_exp(log_weights + ll_nodes)
    }
    
    if (s %% 100 == 0) {
      cat("Completed draw", s, "of", S, "\n")
    }
  }
  return (log_lik_patient_mat)
}

#### Function for calculating patient marginal likelihood for S samples under model 2 #####

calc_log_lik_patient_model2 = function(MCMC_samples = GSPS.sim2, S = 100, Q = 20, seed = 108) {
  
  # Posterior samples
  samples = as.matrix(MCMC_samples)
  beta0 = samples[, "beta[1]"]
  beta1 = samples[, "beta[2]"]
  beta2 = samples[, "beta[3]"]
  gamma1 = samples[, "gamma[1]"]
  gamma2 = samples[, "gamma[2]"]
  sigma_b = samples[, "sigma_b"]
  
  # Initializing gaussian quadrature
  gh = gauss.quad.prob(Q, dist = "normal")
  nodes = gh$nodes
  weights = gh$weights
  log_weights = log(weights)
  
  set.seed(seed)
  # Randomly select S posterior draws
  draw_idx = sample(seq_along(beta0), S)
  
  # Store patient-level marginal log-likelihoods
  # Dimensions: posterior draws x patients
  log_lik_patient_mat = matrix(NA_real_, nrow = S, ncol = N_patient)
  
  for (s in seq_len(S)) {
    
    # Taking a single posterior draw
    b0 = beta0[draw_idx[s]]
    b1 = beta1[draw_idx[s]]
    b2 = beta2[draw_idx[s]]
    g1 = gamma1[draw_idx[s]]
    g2 = gamma2[draw_idx[s]]
    sig_b = sigma_b[draw_idx[s]]
    
    # Linear predictor excluding random intercept for each observation (27326)
    eta0 = b0 + b1 * GSPS$age_c + b2 * GSPS$age_c^2 +
      g1 * GSPS$birth_cohort_c + g2 * GSPS$birth_cohort_c^2
    
    
    for (i in seq_len(N_patient)) {
      
      # Vector of indices about patient i
      idx = patient_indices[[i]]
      
      # Vector y_i = (y_i1,y_i2,...y_it,...,y_in_i) 
      y_i = GSPS$docvis[idx]
      
      # Vector log_lambda_i = (log_lambda_i1,log_lambda_i2,...log_lambda_it,...,log_lambda_in_i) 
      log_lambda_i = eta0[idx]
      
      # Random intercept integration nodes
      b_nodes = sig_b * nodes
      
      # Applying  the Q (gaussian nodes) random intercepts to each log_lambda_it
      # -> Q x n_i matrix
      log_lambda_i_mat = outer(b_nodes, log_lambda_i,"+")
      
      # Per column (corresponds to y_it value) calculate
      # log(P(Y_it = y_it | lambda_it^(Q))), i.e. the individual log likelihood of
      # one observation, with lambda_it^(Q) being lambda_it
      # with a random intercept b = sigma_b * nodes[Q].
      # Then taking the sum of the log likelihoods (sum over the observations)
      # for each random intercept b
      ll_nodes = rowSums(dpois(y_i, lambda = exp(log_lambda_i_mat), log = TRUE))
      
      # Calculating the marginal log likelihood of patient i under sample s
      # using gaussian quadrature to circumvent integrating over the random intercept.
      # log_lik_patient is now an S x N_patient matrix
      log_lik_patient_mat[s, i] = log_sum_exp(log_weights + ll_nodes)
    }
    
    if (s %% 100 == 0) {
      cat("Completed draw", s, "of", S, "\n")
    }
  }
  return (log_lik_patient_mat)
}

# Function for calculating log pointwise predictive density
calc_lppd = function(log_lik_patient_mat) {
  lppd_patient = apply(log_lik_patient_mat, 2,
                 function(x) {
                   log_sum_exp(x) - log(length(x))
                 })
  return (sum(lppd_patient))
  
}

# Function for calculating p_WAIC
calc_p_WAIC = function(log_lik_patient_mat) {
  sum(apply(log_lik_patient_mat, 2, var)) 
}

#### Calculating marginal WAIC for model 1 ####

# Marginal log likelihood for each patient for each sample s
log_lik_patient_model1 = calc_log_lik_patient_model1(GSPS.sim1,100,40,108)

# Calculating lppd
lppd_model1 = calc_lppd(log_lik_patient_model1)

# Calculating p_WAIC
p_WAIC_model1 = calc_p_WAIC(log_lik_patient_model1)

# Calculating WAIC
WAIC_model1 = -2 * sum(lppd_model1 - p_WAIC_model1)

# Results
cat("Marginal WAIC:", WAIC_model1, "\n")
cat("Effective parameters:", p_WAIC_model1, "\n")

#### Calculating marginal WAIC for model 2 ####

# Marginal log likelihood for each patient for each sample s
log_lik_patient_model2 = calc_log_lik_patient_model2(GSPS.sim2,100,40,108)

# Calculating lppd
lppd_model2 = calc_lppd(log_lik_patient_model2)

# Calculating p_WAIC
p_WAIC_model2 = calc_p_WAIC(log_lik_patient_model2)

# Calculating WAIC
WAIC_model2 = -2 * sum(lppd_model1 - p_WAIC_model2)

# Results
cat("Marginal WAIC:", WAIC_model2, "\n")
cat("Effective parameters:", p_WAIC_model2, "\n")








