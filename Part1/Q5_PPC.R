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


##### Function for retaining posterior predictive checks ####

ppc_poisson = function(MCMC_samples, model2 = FALSE, S = 5000, S_keep = 200, K = 15, seed=512) {
  
  samples = as.matrix(MCMC_samples)
  # Check that enough posterior draws are available
  S = min(S, nrow(samples))
  
  T_zero_rep = numeric(S)
  T_dist_rep = numeric(S)

  # Stats to keep
  stats = c("zero", "dist")
  T_rep = matrix(NA_real_, S, length(stats), dimnames = list(NULL, stats))
  freq_rep = matrix(NA_real_, K + 1, S)
  
  # How many samples of Y_it to keep
  y_rep_keep_mat = matrix(NA_integer_, N, min(S_keep, S)) 
  
  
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
    if (s <= ncol(y_rep_keep_mat)) y_rep_keep_mat[, s] = y_rep
    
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
       freq_rep = freq_rep, freq_obs = freq_obs, y_rep_keep_mat = y_rep_keep_mat,
       K = K)
}

model1_ppc = ppc_poisson(samples1, S = 5000, seed = 512)
model2_ppc = ppc_poisson(samples2, model2=TRUE, S = 5000, seed = 3817)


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

  plot_title = bquote(.(model_name) ~ "(Observed statistic:" ~ .(round(T_obs, 3)) * "," ~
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
png("Part1/Figures/model1_zero_stat.png", width = 400, height = 300)
hist_ppc_stat(model1_ppc, "Model 1", "zero", "Prop. of zero doctor visits")
dev.off()

hist_ppc_stat(model1_ppc, "Model 1", "dist", "Variance / mean of replicated counts",30)

png("Part1/Figures/model2_zero_stat.png", width = 400, height = 300)
hist_ppc_stat(model2_ppc, "Model 2", "zero", "Prop. of zero doctor visits")
dev.off()

hist_ppc_stat(model2_ppc, "Model 2", "dist", "Variance / mean of replicated counts",30)


##### Histogram of observed and predicted doctor visits in dataset ####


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
    labs(title = paste("Observed (bars) vs predicted (95% interval):", model_name),
         x = "Number of doctor visits", y = "Proportion of observations") +
    theme_bw()
}

png("Part1/Figures/model1_docvis_freq.png", width = 400, height = 300)
hist_freq(model1_ppc, "Model 1")
dev.off()
png("Part1/Figures/model2_docvis_freq.png", width = 400, height = 300)
hist_freq(model2_ppc, "Model 2")
dev.off()
##### Density of observed and predicted doctor visits in dataset ####


plot_density = function(model_ppc, model_name, S_plot = 100, xmax = max(GSPS$docvis)+1) {
  S_keep = ncol(model_ppc$y_rep_keep_mat)
  n_plot = min(S_keep, S_plot)
  
  dens_obs = density(GSPS$docvis)
  rep_dens = lapply(seq_len(n_plot), function(s) density(model_ppc$y_rep_keep_mat[, s]))
  max_y = max(c(dens_obs$y, sapply(rep_dens, function(d) max(d$y))))
  
  plot(dens_obs, lwd = 3, col = "black", main = paste("Posterior predictive check:", model_name),
    xlab = "Number of doctor visits", ylab = "Density",
    xlim = c(0, xmax), ylim = c(0, max_y * 1.1))

  for (d in rep_dens) {
    lines(d, col = adjustcolor("blue", alpha.f = 0.2))
  }
  lines(dens_obs, lwd = 3, col = "black")
  legend("topright",legend = c("Observed", "Posterior predictive draws"),
    col = c("black", adjustcolor("blue", alpha.f = 0.6)), lwd = c(3, 1.5), bty = "n")
}

plot_density(model1_ppc, "Model 1", S_plot = 100, xmax = 15)
plot_density(model2_ppc, "Model 2", S_plot = 100, xmax = 15)


#### p-values and observed statistics ####

# Model 1
model1_ppc$T_obs; model1_ppc$p_one; model1_ppc$p_two

# Model 2
model2_ppc$T_obs; model2_ppc$p_one; model2_ppc$p_two
