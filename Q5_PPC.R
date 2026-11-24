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



ppc_poisson = function(MCMC_samples, model2 = FALSE, S = 5000, seed=512) {
  
  samples = as.matrix(MCMC_samples)
  
  
  # Check that enough posterior draws are available
  S = min(S, nrow(samples))
  
  T_zero_rep = numeric(S)
  T_dist_rep = numeric(S)
  y_rep_mat  = matrix(NA, nrow = N, ncol = S)
  
  
  # Extract posterior parameters
  beta0 = samples[, "beta[1]"]
  beta1 = samples[, "beta[2]"]
  beta2 = samples[, "beta[3]"]
  sigma_b = samples[, "sigma_b"]
  
  if (model2) {
    gamma1 = samples[, "gamma[1]"]
    gamma2 = samples[, "gamma[2]"]
  }
  
  set.seed(seed)
  draw_idx = sample.int(nrow(samples), S)

  for (s in seq_len(S)) {
    
    j = draw_idx[s]
    
    b = rnorm(N_patient, mean = 0, sd = sigma_b[j])
    
    # Linear predictor, excluding random intercept
    log_lambda = beta0[j] +
      beta1[j] * GSPS$age_c +
      beta2[j] * GSPS$age_c^2 + b[GSPS$id]
    
    if (model2) {
      log_lambda = log_lambda +
        gamma1[j] * GSPS$birth_cohort_c +
        gamma2[j] * GSPS$birth_cohort_c^2
    }
    
    lambda = exp(log_lambda)
    y_rep = rpois(N, lambda = lambda)
    y_rep_mat[, s] = y_rep

    T_zero_rep[s] = mean(y_rep == 0)
    T_dist_rep[s] = var(y_rep) / mean(y_rep)
  }
  
  T_zero_obs = mean(GSPS$docvis == 0)
  T_dist_obs = var(GSPS$docvis) / mean(GSPS$docvis)
  
  p_zero = mean(T_zero_rep >= T_zero_obs)
  p_dist = mean(T_dist_rep >= T_dist_obs)

  
  Dist = list(T_stat = T_dist_rep, p = p_dist, T_obs = T_dist_obs)
  Zero = list(T_stat = T_zero_rep, p = p_zero, T_obs = T_zero_obs)
  list(Dist = Dist, Zero =  Zero, y_rep_mat = y_rep_mat)
}
model1_ppc = ppc_poisson(samples1, S = 5000, seed = 512)
model2_ppc = ppc_poisson(samples2, model2=TRUE, S = 5000, seed = 3817)


plot_zero_count = function(model_ppc, model_name) {
  df = data.frame(T_stat = model_ppc$Zero$T_stat)
  T_obs = model_ppc$Zero$T_obs
  
  # Compute histogram heights first so we can place the label cleanly near the top
  hist_data = ggplot_build(
    ggplot(df, aes(x = T_stat)) +
      geom_histogram(aes(y = after_stat(count / sum(count))), bins = 75)
  )$data[[1]]
  
  y_max = max(hist_data$y, na.rm = TRUE)
  x_span = diff(range(c(df$T_stat, T_obs), na.rm = TRUE))
  
  label_text = paste0("Observed prop. of zero counts \n(", round(T_obs, 3), ")")
  
  p = ggplot(df, aes(x = T_stat)) +
    geom_histogram(aes(y = after_stat(count / sum(count))), fill = "skyblue",
      col = "black", bins = 75) +
    geom_vline(xintercept = T_obs, color = "red", linewidth = 1, linetype = "dashed") +
    annotate("text", x = T_obs - 0.015 * x_span, y = 0.92 * y_max, label = label_text,
             color = "red", hjust = 1, vjust = 1, size = 3.5) +
    labs(title = model_name, x = "Proportion of zero doctor visits", y = "Proportion of draws") +
    theme_bw() + theme(legend.position = "none")
  
  print(p)
  invisible(p)
}

plot_zero_count(model1_ppc, "Model 1")
plot_zero_count(model2_ppc, "Model 2")


plot_density = function(model_ppc, model_name, S_plot = 100, xmax = max(GSPS$docvis)+1) {
  S = length(model_ppc$Dist$T_stat)
  n_plot = min(S, S_plot)
  
  dens_obs = density(GSPS$docvis)
  rep_dens = lapply(seq_len(n_plot), function(s) density(model_ppc$y_rep_mat[, s]))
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

