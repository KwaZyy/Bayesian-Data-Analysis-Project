##### Packages #####

library(rjags)
library(tidyverse)
library(statmod)
library(xtable)

##### Read and prepare data #####

GSPS = readRDS("Part1/Rdata/GSPS.RData")
GSPS = inner_join(GSPS, GSPS %>% group_by(id) %>% summarize(birth_cohort = round(median(year-age))))
GSPS = GSPS %>% mutate(age_c = age - mean(age), birth_cohort_c = birth_cohort - mean(birth_cohort))

# Indices of observations belonging to each patient
patient_indices = split(seq_len(nrow(GSPS)), GSPS$id)
N_patient = length(patient_indices)

##### Load posterior samples #####

# model 1
load("Part1/Rdata/model1_samples.RData")

# model 2
load("Part1/Rdata/model2_samples.RData")

##### Helper functions #####

log_sum_exp = function(x) {
  m = max(x)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(x - m)))
}

##### Patient-level marginal log-likelihood #####

calc_log_lik_patient = function(MCMC_samples, model2 = FALSE, S = 5000, Q = 40, seed = 108) {
  
  samples = as.matrix(MCMC_samples)
  
  # Check that enough posterior draws are available
  S = min(S, nrow(samples))
  
  # Extract posterior parameters
  beta0 = samples[, "beta[1]"]
  beta1 = samples[, "beta[2]"]
  beta2 = samples[, "beta[3]"]
  sigma_b = samples[, "sigma_b"]
  
  if (model2) {
    gamma1 = samples[, "gamma[1]"]
    gamma2 = samples[, "gamma[2]"]
  }
  
  # Gaussian quadrature nodes and weights
  gh = gauss.quad.prob(Q, dist = "normal")
  nodes = gh$nodes
  log_weights = log(gh$weights)
  
  # Randomly select posterior draws
  set.seed(seed)
  draw_idx = sample.int(nrow(samples), S)
  
  # Store patient-level marginal log-likelihoods
  log_lik = matrix(NA_real_, nrow = S, ncol = N_patient)
  
  for (s in seq_len(S)) {
    
    j = draw_idx[s]
    
    # Linear predictor, excluding random intercept
    eta0 = beta0[j] +
      beta1[j] * GSPS$age_c +
      beta2[j] * GSPS$age_c^2
    
    if (model2) {
      eta0 = eta0 +
        gamma1[j] * GSPS$birth_cohort_c +
        gamma2[j] * GSPS$birth_cohort_c^2
    }
    
    # Random-intercept SD for this posterior draw
    b_nodes = sigma_b[j] * nodes
    
    for (i in seq_len(N_patient)) {
      
      idx = patient_indices[[i]]
      
      y_i = GSPS$docvis[idx]
      log_lambda_i = eta0[idx]
      
      # Q quadrature nodes x observations for patient i
      log_lambda_mat = outer(b_nodes, log_lambda_i, "+")
      
      # Conditional log-likelihood at each quadrature node
      y_mat = matrix(rep(y_i, each = Q), nrow = Q)
      
      ll_matrix = dpois(
        y_mat,
        lambda = exp(log_lambda_mat),
        log = TRUE
      )
      
      ll_nodes = rowSums(ll_matrix)
      
      # Integrate out the patient random intercept
      log_lik[s, i] = log_sum_exp(log_weights + ll_nodes)
    }
    
    if (s %% 100 == 0) {
      cat("Completed draw", s, "of", S, "\n")
    }
  }
  
  log_lik
}

##### WAIC #####

calc_WAIC = function(log_lik) {
  
  # Log pointwise predictive density
  lppd = sum(apply(log_lik, 2, function(x) {
    log_sum_exp(x) - log(length(x))
  }))
  
  # Effective number of parameters
  p_WAIC = sum(apply(log_lik, 2, var))
  
  WAIC = -2 * (lppd - p_WAIC)
  
  list(lppd = lppd, p_WAIC = p_WAIC, WAIC = WAIC)
}

##### Marginal DIC #####

calc_DIC = function(log_lik, log_lik_at_mean) {
  
  # Deviance for each posterior draw
  deviance_draws = -2 * rowSums(log_lik)
  
  # Mean posterior deviance
  D_bar = mean(deviance_draws)
  
  # Deviance evaluated at posterior mean parameters
  D_at_mean = -2 * sum(log_lik_at_mean)
  
  # Effective number of parameters
  p_D = D_bar - D_at_mean
  
  # DIC
  DIC = D_bar + p_D
  
  list(D_bar = D_bar, D_at_mean = D_at_mean, p_D = p_D, DIC = DIC)
}

##### Calculate WAIC and DIC for each model #####

calculate_model_criteria = function(MCMC_samples, model2 = FALSE, S = 5000, Q = 40, seed = 108) {
  
  samples = as.matrix(MCMC_samples)
  
  # Marginal log-likelihoods for posterior draws
  log_lik = calc_log_lik_patient(MCMC_samples = samples, model2 = model2, S = S, Q = Q, seed = seed)
  
  # WAIC
  waic_results = calc_WAIC(log_lik)
  
  # Posterior mean of each parameter
  mean_parameters = matrix(colMeans(samples), nrow = 1, dimnames = list(NULL, colnames(samples)))
  
  # Marginal log-likelihood at posterior mean parameters
  log_lik_at_mean = calc_log_lik_patient(MCMC_samples = mean_parameters, model2 = model2, S = 1, Q = Q, seed = seed)
  
  # DIC
  dic_results = calc_DIC(log_lik, log_lik_at_mean)
  
  list(WAIC = waic_results, DIC = dic_results)
}

##### Model 1 #####


samples1 = as.matrix(as.mcmc.list(GSPS.sim1))

# Skip to line 218 if you do not want to wait for this to finish running
results_model1 = calculate_model_criteria(
  MCMC_samples = samples1,
  model2 = FALSE,
  S = 5000,
  Q = 300,
  seed = 850
)

##### Model 2 #####

samples2 = as.matrix(as.mcmc.list(GSPS.sim2))

# Skip to line 218 if you do not want to wait for this to finish running
results_model2 = calculate_model_criteria(
  MCMC_samples = samples2,
  model2 = TRUE,
  S = 5000,
  Q = 300,
  seed = 103
)

##### Results #####

results_table = data.frame(
  Model = c("Model 1", "Model 2"),
  WAIC = c(results_model1$WAIC$WAIC, results_model2$WAIC$WAIC),
  p_WAIC = c(results_model1$WAIC$p_WAIC, results_model2$WAIC$p_WAIC),
  DIC = c(results_model1$DIC$DIC, results_model2$DIC$DIC),
  p_D = c(results_model1$DIC$p_D, results_model2$DIC$p_D))


save(results_model1, results_model2, results_table, file = "Part1/Rdata/Q2_results.RData")
load(file ="Part1/Rdata/Q2_results.RData")

print(results_table)
xtable(results_table)

# Additional DIC details
results_model1$DIC
results_model2$DIC
