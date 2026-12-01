##### Packages #####

library(rjags)
library(tidyverse)
library(statmod)
library(xtable)

##### Read and prepare data #####

GSPS = readRDS("Part1/Rdata/GSPS.RData")
GSPS = inner_join(GSPS, GSPS %>% group_by(id) %>% summarize(birth_cohort = round(median(year-age))))
GSPS = GSPS %>% mutate(age_c = age - mean(age), birth_cohort_c = birth_cohort - mean(birth_cohort))

N = nrow(GSPS)
N_patient = length(unique(GSPS$id)) # Amount of patients

##### Load posterior samples #####

# model 1
load("Part1/Rdata/model1_samples.RData")
samples1 = as.matrix(as.mcmc.list(GSPS.sim1))

# model 2
load("Part1/Rdata/model2_samples.RData")
samples2 = as.matrix(as.mcmc.list(GSPS.sim2))


##### Function for retaining marginal posterior predictive checks ####

marg_ppc_poisson = function(MCMC_samples, model2 = FALSE, S = 5000, K = 15, seed=512) {
  
  samples = as.matrix(MCMC_samples)
  # Check that enough posterior draws are available
  S = min(S, nrow(samples))

  # Stats to keep
  stats = c("zero", "disp")
  T_rep = matrix(NA_real_, S, length(stats), dimnames = list(NULL, stats))
  T_obs = matrix(NA_real_, S, length(stats), dimnames = list(NULL, stats))
  freq_rep = matrix(NA_real_, K + 1, S)
  
  
  # Extract posterior parameters
  beta0 = samples[, "beta[1]"]; beta1 = samples[, "beta[2]"]; beta2 = samples[, "beta[3]"]
  sigma_b = samples[, "sigma_b"]
  if (model2) { gamma1 = samples[, "gamma[1]"]; gamma2 = samples[, "gamma[2]"] }
  
  set.seed(seed)
  draw_idx = sample.int(nrow(samples), S)
  
  # Observed data
  y = GSPS$docvis
  
  for (s in seq_len(S)) {
    
    j = draw_idx[s]
    b = rnorm(N_patient, mean = 0, sd = sigma_b[j])
    
    # Linear predictor, excluding random intercept
    log_lambda = beta0[j] + beta1[j] * GSPS$age_c + beta2[j] * GSPS$age_c^2 + b[GSPS$id]
    
    if (model2) {
      log_lambda = log_lambda + gamma1[j] * GSPS$birth_cohort_c + gamma2[j] * GSPS$birth_cohort_c^2
    }
    
    lambda = exp(log_lambda)
    y_rep = rpois(N, lambda = lambda)

    T_rep[s, ] = c(mean(y_rep == 0), mean((y_rep - lambda)^2 / lambda)) # Repeated statistic
    T_obs[s, ] = c(mean(y == 0), mean((y - lambda)^2 / lambda))
    
    # Bins to have in histogram, bin for 0,1, ..., K-1, K+
    freq_rep[, s] = tabulate(pmin(y_rep, K) + 1, nbins = K + 1) / N # Repeated frequencies
  }
  T_obs_summary = c(zero = mean(y == 0), disp = mean(T_obs[, "disp"]))
  
  freq_obs = tabulate(pmin(y, K) + 1, nbins = K + 1) / N # Observed frequencies
  p_one = sapply(stats, function(k) mean(T_rep[, k] >= T_obs[, k])) # One sided
  p_two = pmin(1, 2 * pmin(p_one, 1 - p_one)) # Two sided
  names(p_two) = names(p_one)
  
  list(T_rep = T_rep, T_obs = T_obs, T_obs_summary = T_obs_summary,
       p_one = p_one, p_two = p_two,
       freq_rep = freq_rep, freq_obs = freq_obs, K = K)
}

##### Function for retaining conditional posterior predictive checks ####

cond_ppc_poisson = function(MCMC_samples) {
  
  samples = as.matrix(MCMC_samples)
  
  # Observed data
  y = GSPS$docvis
  
  T_rep = cbind(zero = samples[, "T_zero_c"] / N, disp = samples[, "T_chi_rep"] / N)
  T_obs = cbind(zero = rep(mean(y == 0), nrow(samples)), disp = samples[, "T_chi_obs"] / N)
  T_obs_summary = c(zero = mean(y == 0), disp = mean(T_obs[, "disp"]))
  
  K = 15
  cnt_0_14 = as.matrix(samples[, paste0("T_cnt[", 1:15, "]")])
  cnt_15_plus = N - rowSums(cnt_0_14)
  freq_rep = t(cbind(cnt_0_14, "15+" = cnt_15_plus)) / N # Predicted frequencies
  freq_obs = tabulate(pmin(y, K) + 1, nbins = K + 1) / N # Observed frequencies
  
  stats = c("zero", "disp")
  p_one = sapply(stats, function(k) {mean(T_rep[, k] >= T_obs[, k])}) # One sided
  p_two = pmin(1, 2 * pmin(p_one, 1 - p_one)) # Two sided
  names(p_two) = names(p_one)
  list(T_rep = T_rep, T_obs = T_obs, T_obs_summary = T_obs_summary,
       p_one = p_one, p_two = p_two,
       freq_rep = freq_rep, freq_obs = freq_obs, K = K)
}

##### Histogram of posterior predictive statistics #####

hist_ppc_stat = function(model_ppc, model_name, stat,bins = 75) {
  
  if (stat == "zero") {
    
    # Replicated zero proportions
    df = data.frame(
      T_stat = model_ppc$T_rep[, "zero"]
    )
    
    observed = model_ppc$T_obs_summary["zero"]
    
    p = ggplot(df, aes(x = T_stat)) +
      geom_histogram(aes(y = after_stat(count / sum(count))),
                     fill = "skyblue", col = "black",bins = bins) +
      geom_vline(xintercept = observed, color = "red", linewidth = 1, linetype = "dashed") +
      labs(title = paste(model_name, "- Observed vs Replicated zeros"),
        x = "Prop. of zero doctor visits", y = "Proportion of draws")
    
    
  } else {
    
    # Difference between replicated and observed discrepancy
    df = data.frame(difference = model_ppc$T_rep[, "disp"] - model_ppc$T_obs[, "disp"])
    
    p = ggplot(df, aes(x = difference)) +
      geom_histogram(aes(y = after_stat(count / sum(count))), fill = "skyblue",
        col = "black", bins = bins) +
      geom_vline(xintercept = 0, color = "red", linewidth = 1, linetype = "dashed") +
      labs(title = paste(model_name, "- dispersion discrepancy"),
           x = "Replicated minus observed dispersion", y = "Proportion of draws")
  }
  
  p = p + theme_bw()
  
  print(p)
  invisible(p)
}


##### Function for histogram of observed and marginal predicted doctor visits in dataset ####


hist_freq = function(model_ppc, model_name) {
  K = model_ppc$K
  df = data.frame(count = factor(c(0:(K - 1), paste0(K, "+")), levels = c(0:(K - 1), paste0(K, "+"))),
                  obs = model_ppc$freq_obs,
                  lo = apply(model_ppc$freq_rep, 1, quantile, 0.025),
                  med = apply(model_ppc$freq_rep, 1, median),
                  hi = apply(model_ppc$freq_rep, 1, quantile, 0.975))
  ggplot(df, aes(count)) +
    geom_col(aes(y = obs), fill = "skyblue", col = "black") +
    geom_pointrange(aes(y = med, ymin = lo, ymax = hi), color = "black") +
    labs(title = paste("Obs. (bars) vs Pred. (95% interval):", model_name),
         x = "Number of doctor visits", y = "Proportion of observations") +
    theme_bw()
}

##### Results #####

## Calculating marginal test statistics ##

# This can take some time, take S lower if you want faster results or just load the data
marg_model1_ppc = marg_ppc_poisson(samples1, S = 5000, seed = 512)
marg_model2_ppc = marg_ppc_poisson(samples2, model2=TRUE, S = 75000, seed = 3817)


## Conditional test statistics ##
cond_model1_ppc = cond_ppc_poisson(samples1)
cond_model2_ppc = cond_ppc_poisson(samples2)


# Saving all test statistics
save(cond_model1_ppc, cond_model2_ppc, marg_model1_ppc, marg_model2_ppc,
     file = "Part1/Rdata/Q5_PPC.RData")


# Run the following line so you don't have to wait for the calculation of the statistics
load("Part1/Rdata/Q5_PPC.RData") 


### Marginal Model 1 ###

# Prop. zero count
png("Part1/Figures/model1_marg_zero_stat.png", width = 400, height = 300)
hist_ppc_stat(marg_model1_ppc, "Model 1 (Marginal)", "zero")
dev.off()


# Docvis freq
png("Part1/Figures/model1_marg_docvis_freq.png.png", width = 400, height = 300)
hist_freq(marg_model1_ppc, "Model 1 (Marginal)")
dev.off()

# Dispersion difference
png("Part1/Figures/model1_marg_disp_stat.png", width = 400, height = 300)
hist_ppc_stat(marg_model1_ppc, "Model 1 (Marginal)", "disp")
dev.off()

# One and two sided p-values
marg_model1_ppc$p_one; marg_model1_ppc$p_two

### Marginal Model 2 ###

# Prop. zero count
png("Part1/Figures/model2_marg_zero_stat.png", width = 400, height = 300)
hist_ppc_stat(marg_model2_ppc, "Model 2 (Marginal)", "zero")
dev.off()


# Docvis freq
png("Part1/Figures/model2_marg_docvis_freq.png", width = 400, height = 300)
hist_freq(marg_model2_ppc, "Model 2 (Marginal)")
dev.off()


# Dispersion difference
png("Part1/Figures/model2_marg_disp_stat.png", width = 400, height = 300)
hist_ppc_stat(marg_model2_ppc, "Model 2 (Marginal)", "disp")
dev.off()

# One and two sided p-values
marg_model2_ppc$p_one; marg_model2_ppc$p_two

### Conditional Model 1 ###

# Prop. zero count
png("Part1/Figures/model1_cond_zero_stat.png", width = 400, height = 300)
hist_ppc_stat(cond_model1_ppc, "Model 1 (Conditional)", "zero")
dev.off()

# Docvis freq
png("Part1/Figures/model1_cond_docvis_freq.png.png", width = 400, height = 300)
hist_freq(cond_model1_ppc, "Model 1 (Conditional)")
dev.off()


# Dispersion difference
png("Part1/Figures/model1_cond_disp_stat.png", width = 400, height = 300)
hist_ppc_stat(cond_model1_ppc, "Model 1 (Conditional)", "disp")
dev.off()

# One and two sided p-values
cond_model1_ppc$p_one; cond_model1_ppc$p_two

### Conditional Model 2 ###

# Prop. zero count
png("Part1/Figures/model2_cond_zero_stat.png", width = 400, height = 300)
hist_ppc_stat(cond_model2_ppc, "Model 2 (Conditional)", "zero")
dev.off()

# Docvis freq
png("Part1/Figures/model2_cond_docvis_freq.png", width = 400, height = 300)
hist_freq(cond_model2_ppc, "Model 2 (Conditional)")
dev.off()


# Dispersion difference
png("Part1/Figures/model2_cond_disp_stat.png", width = 400, height = 300)
hist_ppc_stat(cond_model2_ppc, "Model 2 (Conditional)", "disp")
dev.off()

# One and two sided p-values
cond_model2_ppc$p_one; cond_model2_ppc$p_two