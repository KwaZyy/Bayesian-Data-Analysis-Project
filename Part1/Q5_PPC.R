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
  
  T_zero_rep = numeric(S)
  T_dist_rep = numeric(S)

  # Stats to keep
  stats = c("zero", "dist")
  T_rep = matrix(NA_real_, S, length(stats), dimnames = list(NULL, stats))
  freq_rep = matrix(NA_real_, K + 1, S)
  
  
  # Extract posterior parameters
  beta0 = samples[, "beta[1]"]; beta1 = samples[, "beta[2]"]; beta2 = samples[, "beta[3]"]
  sigma_b = samples[, "sigma_b"]
  if (model2) { gamma1 = samples[, "gamma[1]"]; gamma2 = samples[, "gamma[2]"] }
  
  set.seed(seed)
  draw_idx = sample.int(nrow(samples), S)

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

    T_rep[s, ] = c(mean(y_rep == 0), var(y_rep) / mean(y_rep)) # Repeated statistic
    
    # Bins to have in histogram, bin for 0,1, ..., K-1, K+
    freq_rep[, s] = tabulate(pmin(y_rep, K) + 1, nbins = K + 1) / N # Repeated frequencies
  }
  
  y = GSPS$docvis
  
  T_obs = c(zero = mean(y == 0), dist = var(y) / mean(y)) # Observed statistic
  freq_obs = tabulate(pmin(y, K) + 1, nbins = K + 1) / N # Observed frequencies
  p_one = sapply(stats, function(k) mean(T_rep[, k] >= T_obs[k])) # One sided
  p_two = pmin(1, 2 * pmin(p_one, 1 - p_one)) # Two sided
  names(p_two) = names(p_one)
  
  list(T_rep = T_rep, T_obs = T_obs, p_one = p_one, p_two = p_two,
       freq_rep = freq_rep, freq_obs = freq_obs, K = K)
}
# Conditional
cond_ppc_poisson = function(MCMC_samples) {
  
  samples = as.matrix(MCMC_samples)
  
  stats = c("zero", "T_chi_obs", "T_chi_rep")
  T_rep = samples[, c("T_zero_c", "T_chi_obs", "T_chi_rep")]
  colnames(T_rep) = stats
  T_rep[, "zero"] = T_rep[, "zero"] / N

  cnt_0_14 = as.matrix(samples[, paste0("T_cnt[", 1:15, "]")])
  cnt_15_plus = N - rowSums(cnt_0_14)
  
  abs_freq_mat = t(cbind(cnt_0_14, "15+" = cnt_15_plus))
  freq_rep = abs_freq_mat / N
  
  y = GSPS$docvis
  
  K = 15
  T_obs = c(zero = mean(y == 0), dist = var(y) / mean(y)) # Observed statistic
  freq_obs = tabulate(pmin(y, K) + 1, nbins = K + 1) / N # Observed frequencies
  p_one = sapply(stats, function(k) mean(T_rep[, k] >= T_obs[k])) # One sided
  p_two = pmin(1, 2 * pmin(p_one, 1 - p_one)) # Two sided
  names(p_two) = names(p_one)
  list(T_rep = T_rep, T_obs = T_obs, p_one = p_one, p_two = p_two,
       freq_rep = freq_rep, freq_obs = freq_obs, K = K)
}

##### Function for histograms of test statistics ####

hist_ppc_stat = function(model_ppc, model_name, stat, xlabel, xmax = NA, bins = 75) {
  df = data.frame(T_stat = model_ppc$T_rep[, stat])
  T_obs = model_ppc$T_obs[stat]
  
  # Compute histogram heights first so we can place the label cleanly near the top
  hist_data = ggplot_build(
    ggplot(df, aes(x = T_stat)) +
      geom_histogram(aes(y = after_stat(count / sum(count))), bins = bins)
  )$data[[1]]
  
  y_max = max(hist_data$y, na.rm = TRUE)

  plot_title = bquote(.(model_name) ~ "(Obs. Stat:" ~ .(round(T_obs, 3)) * "," ~
      p[one] == .(round(model_ppc$p_one[stat], 3)) * "," ~
      p[two] == .(round(model_ppc$p_two[stat], 3)) * ")")
  
  p = ggplot(df, aes(x = T_stat)) +
    geom_histogram(aes(y = after_stat(count / sum(count))), fill = "skyblue",
      col = "black", bins = bins) +
    geom_vline(xintercept = T_obs, color = "red", linewidth = 1, linetype = "dashed") +
    labs(title = plot_title, x = xlabel, y = "Proportion of draws") +
    theme_bw() + theme(legend.position = "none")
  if (!is.na(xmax)) { p = p + scale_x_continuous(limits = c(NA, xmax))}
  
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

# Conditional test statistics
cond_model1_ppc = cond_ppc_poisson(samples1)
cond_model2_ppc = cond_ppc_poisson(samples2)

## Calculating marginal test statistics ##

# This can take some time, take S lower if you want faster results or just load the data
marg_model1_ppc = marg_ppc_poisson(samples1, S = 75000, seed = 512)
marg_model2_ppc = marg_ppc_poisson(samples2, model2=TRUE, S = 75000, seed = 3817)

save(cond_model1_ppc, cond_model2_ppc, marg_model1_ppc, marg_model2_ppc,
     file = "Part1/Rdata/Q5_PPC.RData")


# Run the following line so you don't have to wait for the calculation of the statistics
load("Part1/Rdata/Q5_PPC.RData") 

### Conditional Model 1 ###


png("Part1/Figures/model1_cond_zero_stat.png", width = 400, height = 300)
hist_ppc_stat(cond_model1_ppc, "Model 1 (Conditional)", "zero", "Prop. of zero doctor visits")
dev.off()

png("Part1/Figures/model1_cond_docvis_freq.png.png", width = 400, height = 300)
hist_freq(cond_model1_ppc, "Model 1 (Conditional)")
dev.off()


### Conditional Model 2 ###

png("Part1/Figures/model2_cond_zero_stat.png", width = 400, height = 300)
hist_ppc_stat(cond_model2_ppc, "Model 2 (Conditional)", "zero", "Prop. of zero doctor visits")
dev.off()

png("Part1/Figures/model2_cond_docvis_freq.png", width = 400, height = 300)
hist_freq(cond_model2_ppc, "Model 2 (Conditional)")
dev.off()

### Marginal Model 1 ###


png("Part1/Figures/model1_marg_zero_stat.png", width = 400, height = 300)
hist_ppc_stat(marg_model1_ppc, "Model 1 (Marginal)", "zero", "Prop. of zero doctor visits")
dev.off()

png("Part1/Figures/model1_marg_docvis_freq.png.png", width = 400, height = 300)
hist_freq(marg_model1_ppc, "Model 1 (Marginal)")
dev.off()


### Marginal Model 2 ###

png("Part1/Figures/model2_marg_zero_stat.png", width = 400, height = 300)
hist_ppc_stat(marg_model2_ppc, "Model 2 (Marginal)", "zero", "Prop. of zero doctor visits")
dev.off()

png("Part1/Figures/model2_marg_docvis_freq.png", width = 400, height = 300)
hist_freq(marg_model2_ppc, "Model 2 (Marginal)")
dev.off()
