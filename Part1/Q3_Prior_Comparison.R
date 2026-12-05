##### Packages #####

library("rjags")
library(coda)
library(tidyverse)
library(xtable)

##### Prior distributions #####

sigma = sqrt(1000)
U = 21.32924
alpha = 0.5
beta = 0.0005
lambda = -log(alpha)/U
x = seq(1e-3, 150, length.out = 1000)

df = rbind(
  data.frame(x = x, density = 2 * dnorm(x, 0, sigma), prior = "Half-Normal"),
  data.frame(x = x, density = dgamma(1 / x^2, shape = alpha, rate = beta) * (2 / x^3), prior = "Inv-Gamma (Precision Gamma(0.5, 0.0005))"),
  data.frame(x = x, density = dunif(x, 0, 66.0346), prior = "Uniform(0, 66.0346)"),
  data.frame(x = x, density = dexp(x,lambda), prior = "PC (Exp(0.03250))"),
  data.frame(x = x, density = 2 * dt(x / sigma, df = 3) / sigma, prior = "Half-t (df = 3)"))

# Preserve legend order
df$prior = factor(df$prior,
  levels = c("Half-Normal", "Inv-Gamma (Precision Gamma(0.5, 0.0005))", "Uniform(0, 66.0346)",
             "PC (Exp(0.03250))","Half-t (df = 3)"))


png("Part1/Figures/priors_plot.png", width = 800, height = 600)
ggplot(df, aes(x = x, y = density, color = prior)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = c("Half-Normal" = "black", "Inv-Gamma (Precision Gamma(0.5, 0.0005))" = "red", "Uniform(0, 66.0346)" = "blue",
               "PC (Exp(0.03250))" = "green", "Half-t (df = 3)" = "yellow")) +
  coord_cartesian(ylim = c(0, 0.03)) + labs(
    x = expression(sigma[b]), y = "Density", color = "Prior Distribution") +
  theme_bw() + theme(legend.position = "top")
dev.off()

##### Reading data #####

# Loading model 2 samples
load(file ="Part1/Rdata/model2_gamma_samples.RData") # Gamma
load(file ="Part1/Rdata/model2_uniform_samples.RData") # Uniform
load(file ="Part1/Rdata/model2_samples.RData") # HalfNormal
load(file ="Part1/Rdata/model2_pc_samples.RData") # Penalized-Complexity
load(file ="Part1/Rdata/model2_half_t_samples.RData") # Half-t

##### Function for checking convergence ####

convergence_plots = function(GSPS.sim) {
  
  readline("Press Enter to see the trace plots...")
  traceplot(GSPS.sim, density = FALSE)
  
  if (nchain(GSPS.sim) > 1) {
    readline("Press Enter to see the Gelman plot...")
    gelman.plot(GSPS.sim, ask = FALSE)
  }
  
  for (i in 1:nchain(GSPS.sim)) {
    readline(paste("Press Enter to see the Geweke plot for chain", i, "..."))
    geweke.plot(GSPS.sim[[i]], ask = FALSE)
  }
}
convergence_diagnostics = function(GSPS.sim) {
 
  summ_model = summary(GSPS.sim)

  sd_vals = summ_model$statistics[, "SD"]
  mcse_vals = summ_model$statistics[, "Time-series SE"]
  
  gelman = NA
  if (nchain(GSPS.sim) > 1) {gelman = gelman.diag(GSPS.sim)}

  list(summary = summary(GSPS.sim), MCSE_posterior_SD_ratio = mcse_vals / sd_vals,
       effective_sample_size = effectiveSize(GSPS.sim),
       gelman = gelman, geweke.diag(GSPS.sim))
}

##### Model 2 ####

### Gamma ###

# All chains
convergence_plots(GSPS.sim2_gamma)
gamma_diagnostic = convergence_diagnostics(GSPS.sim2_gamma)
gamma_diagnostic

# Looking at each chain individually
convergence_plots(mcmc.list(GSPS.sim2_gamma[[1]])) # No convergence
convergence_diagnostics(GSPS.sim2_gamma[[1]]) 
convergence_plots(mcmc.list(GSPS.sim2_gamma[[2]])) # Convergence
convergence_diagnostics(GSPS.sim2_gamma[[2]]) 
convergence_plots(mcmc.list(GSPS.sim2_gamma[[3]])) # Convergence
convergence_diagnostics(GSPS.sim2_gamma[[3]]) 

# Posterior summary for all chains
xtable(as.data.frame(gamma_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(gamma_diagnostic$summary[2]),digits=6)
                  
# Posterior summary for all converging chains
gamma_diagnostic_conv = convergence_diagnostics(GSPS.sim2_gamma[2:3])

xtable(as.data.frame(gamma_diagnostic_conv$summary[1]),digits=6)
xtable(as.data.frame(gamma_diagnostic_conv$summary[2]),digits=6)

### Uniform ###

# All chains
convergence_plots(GSPS.sim2_uniform)
uniform_diagnostic = convergence_diagnostics(GSPS.sim2_uniform)
uniform_diagnostic

# Looking at each chain individually
convergence_plots(mcmc.list(GSPS.sim2_uniform[[1]])) # Convergence
convergence_diagnostics(GSPS.sim2_uniform[[1]]) 
convergence_plots(mcmc.list(GSPS.sim2_uniform[[2]])) # No Convergence
convergence_diagnostics(GSPS.sim2_uniform[[2]]) 
convergence_plots(mcmc.list(GSPS.sim2_uniform[[3]])) # No Convergence
convergence_diagnostics(GSPS.sim2_uniform[[3]]) 


# Posterior summary for all chains
xtable(as.data.frame(uniform_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(uniform_diagnostic$summary[2]),digits=6)

# Posterior summary for all converging chains
uniform_diagnostic_conv = convergence_diagnostics(GSPS.sim2_uniform[1])

xtable(as.data.frame(uniform_diagnostic_conv$summary[1]),digits=6)
xtable(as.data.frame(uniform_diagnostic_conv$summary[2]),digits=6)

### HalfNormal (default) ###

# First getting rid of test statistics and particular random intercept
params_model2 = GSPS.sim2[, c("beta[1]","beta[2]","beta[3]",
                              "gamma[1]", "gamma[2]", "sigma_b")]

# All chains
convergence_plots(params_model2)
half_normal_diagnostic = convergence_diagnostics(params_model2)
half_normal_diagnostic

# Looking at each chain individually
convergence_plots(mcmc.list(params_model2[[1]])) # Convergence
convergence_diagnostics(params_model2[[1]]) 
convergence_plots(mcmc.list(params_model2[[2]])) # Convergence
convergence_diagnostics(params_model2[[2]])
convergence_plots(mcmc.list(params_model2[[3]])) # Convergence
convergence_diagnostics(params_model2[[3]])


# Posterior summary for all (converging) chains

xtable(as.data.frame(half_normal_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(half_normal_diagnostic$summary[2]),digits=6)

### Penalized-Complexity ###

# All chains
convergence_plots(GSPS.sim2_pc)
pc_diagnostic = convergence_diagnostics(GSPS.sim2_pc)
pc_diagnostic

# Looking at each chain individually
convergence_plots(mcmc.list(GSPS.sim2_pc[[1]])) # Convergence
convergence_diagnostics(GSPS.sim2_pc[[1]]) 
convergence_plots(mcmc.list(GSPS.sim2_pc[[2]])) # No Convergence
convergence_diagnostics(GSPS.sim2_pc[[2]]) 
convergence_plots(mcmc.list(GSPS.sim2_pc[[3]])) # Convergence
convergence_diagnostics(GSPS.sim2_pc[[3]])


# Posterior summary for all chains
xtable(as.data.frame(pc_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(pc_diagnostic$summary[2]),digits=6)

# Posterior summary for all converging chains
pc_diagnostic_conv = convergence_diagnostics(GSPS.sim2_pc[c(1,3)])

xtable(as.data.frame(pc_diagnostic_conv$summary[1]),digits=6)
xtable(as.data.frame(pc_diagnostic_conv$summary[2]),digits=6)

### Half-t ###

# All chains
convergence_plots(GSPS.sim2_half_t)
half_t_diagnostic = convergence_diagnostics(GSPS.sim2_half_t)
half_t_diagnostic

# Looking at each chain individually
convergence_plots(mcmc.list(GSPS.sim2_half_t[[1]])) # No Convergence
convergence_diagnostics(GSPS.sim2_half_t[[1]]) 
convergence_plots(mcmc.list(GSPS.sim2_half_t[[2]])) # Convergence
convergence_diagnostics(GSPS.sim2_half_t[[2]]) 
convergence_plots(mcmc.list(GSPS.sim2_half_t[[3]])) # Convergence
convergence_diagnostics(GSPS.sim2_half_t[[3]])


# Posterior summary for all chains
xtable(as.data.frame(half_t_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(half_t_diagnostic$summary[2]),digits=6)

# Posterior summary for all converging chains
half_t_diagnostic_conv = convergence_diagnostics(GSPS.sim2_half_t[c(2,3)])

xtable(as.data.frame(half_t_diagnostic_conv$summary[1]),digits=6)
xtable(as.data.frame(half_t_diagnostic_conv$summary[2]),digits=6)


### Density plots of posterior distributions for converging chains ###

# Define your 5 models and prior labels in the exact order you want
models = list(
  "Half-Normal"                               = as.matrix(as.mcmc.list(params_model2)),
  "Inv-Gamma (Precision Gamma(0.5, 0.0005))"  = as.matrix(as.mcmc.list(GSPS.sim2_gamma[2:3])),
  "Uniform(0, 66.0346)"                       = as.matrix(as.mcmc.list(GSPS.sim2_uniform[1])),
  "PC (Exp(0.03250))"                         = as.matrix(as.mcmc.list(GSPS.sim2_pc[c(1, 3)])),
  "Half-t (df = 3)"                           = as.matrix(as.mcmc.list(GSPS.sim2_half_t[2:3])))

prior_levels = names(models)

prior_colors = c(
  "Half-Normal"                              = "black",
  "Inv-Gamma (Precision Gamma(0.5, 0.0005))" = "red",
  "Uniform(0, 66.0346)"                      = "blue",
  "PC (Exp(0.03250))"                        = "green",
  "Half-t (df = 3)"                          = "yellow")

make_density_df = function(param) {
  do.call(rbind, lapply(prior_levels, function(p_name) {
    draws = models[[p_name]][, param]
    d = density(draws)
    data.frame(x = d$x, density = d$y, prior = p_name, stringsAsFactors = FALSE)}))
  }

params = colnames(models[["Half-Normal"]])

for (param in params) {
  df_param = make_density_df(param)
  df_param$prior = factor(df_param$prior, levels = prior_levels)
  
  p = ggplot(df_param, aes(x = x, y = density, color = prior)) +
    geom_line(linewidth = 1) + scale_color_manual(values = prior_colors, drop = FALSE) +
    labs(title = paste("Posterior density:", param), x = param, y = "Density", color = "Prior Distribution") +
    theme_bw() + theme(legend.position = "top")
  print(p)
}





