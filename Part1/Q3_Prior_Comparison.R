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

# Loading model 1 samples
load(file ="Part1/Rdata/model1_gamma_samples.RData") # Gamma
load(file ="Part1/Rdata/model1_uniform_samples.RData") # Uniform
load(file ="Part1/Rdata/model1_samples.RData") # HalfNormal
load(file ="Part1/Rdata/model1_pc_samples.RData") # Penalized-Complexity
load(file ="Part1/Rdata/model1_half_t_samples.RData") # Half-t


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
  
  readline("Press Enter to see the Gelman plot...")
  gelman.plot(GSPS.sim, ask = FALSE)
  
  for (i in 1:length(GSPS.sim)) {
    readline(paste("Press Enter to see the Geweke plot for chain", i, "..."))
    geweke.plot(GSPS.sim[[i]], ask = FALSE)
  }
}
convergence_diagnostics = function(GSPS.sim) {
 
  summ_model = summary(GSPS.sim)

  sd_vals = summ_model$statistics[, "SD"]
  mcse_vals = summ_model$statistics[, "Time-series SE"]

  list(summary = summary(GSPS.sim), MCSE_posterior_SD_ratio = mcse_vals / sd_vals,
       effective_sample_size = effectiveSize(GSPS.sim),
       gelman = gelman.diag(GSPS.sim), geweke.diag(GSPS.sim))
}


##### Model 1 ####

### Gamma ###

convergence_plots(GSPS.sim1_gamma)
gamma_diagnostic = convergence_diagnostics(GSPS.sim1_gamma)
gamma_diagnostic

xtable(as.data.frame(gamma_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(gamma_diagnostic$summary[2]),digits=6)

### Uniform ###

convergence_plots(GSPS.sim1_uniform)
uniform_diagnostic = convergence_diagnostics(GSPS.sim1_uniform)
uniform_diagnostic

xtable(as.data.frame(uniform_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(uniform_diagnostic$summary[2]),digits=6)


### HalfNormal (default) ###

# First getting rid of test statistics and particular random intercept
params_model1 = GSPS.sim1[, c("beta[1]","beta[2]","beta[3]", "sigma_b")]

convergence_plots(params_model1)
half_normal_diagnostic = convergence_diagnostics(params_model1)
half_normal_diagnostic

xtable(as.data.frame(half_normal_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(half_normal_diagnostic$summary[2]),digits=6)

### Penalized-Complexity ###

convergence_plots(GSPS.sim1_pc)
pc_diagnostic = convergence_diagnostics(GSPS.sim1_pc)
pc_diagnostic

xtable(as.data.frame(pc_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(pc_diagnostic$summary[2]),digits=6)

### Half-t ###

convergence_plots(GSPS.sim1_half_t)
half_t_diagnostic = convergence_diagnostics(GSPS.sim1_half_t)
half_t_diagnostic

xtable(as.data.frame(half_t_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(half_t_diagnostic$summary[2]),digits=6)

### Density plots of posterior sigma_b distribution ###

plot(density(as.matrix(as.mcmc.list(GSPS.sim1))[, "sigma_b"]), col="black")
lines(density(as.matrix(as.mcmc.list(GSPS.sim1_gamma))[, "sigma_b"]), col="red")
lines(density(as.matrix(as.mcmc.list(GSPS.sim1_uniform))[, "sigma_b"]), col="blue")
lines(density(as.matrix(as.mcmc.list(GSPS.sim1_pc))[, "sigma_b"]), col="green")
lines(density(as.matrix(as.mcmc.list(GSPS.sim1_half_t))[, "sigma_b"]), col="yellow")

##### Model 2 ####

### Gamma ###

convergence_plots(GSPS.sim2_gamma)
gamma_diagnostic = convergence_diagnostics(GSPS.sim2_gamma)
gamma_diagnostic

xtable(as.data.frame(gamma_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(gamma_diagnostic$summary[2]),digits=6)

### Uniform ###

convergence_plots(GSPS.sim2_uniform)
uniform_diagnostic = convergence_diagnostics(GSPS.sim2_uniform)
uniform_diagnostic

xtable(as.data.frame(uniform_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(uniform_diagnostic$summary[2]),digits=6)


### HalfNormal (default) ###

# First getting rid of test statistics and particular random intercept
params_model2 = GSPS.sim2[, c("beta[1]","beta[2]","beta[3]",
                              "gamma[1]", "gamma[2]", "sigma_b")]

convergence_plots(params_model2)
half_normal_diagnostic = convergence_diagnostics(params_model2)
half_normal_diagnostic

xtable(as.data.frame(half_normal_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(half_normal_diagnostic$summary[2]),digits=6)
### Penalized-Complexity ###

convergence_plots(GSPS.sim2_pc)
pc_diagnostic = convergence_diagnostics(GSPS.sim2_pc)
pc_diagnostic

xtable(as.data.frame(pc_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(pc_diagnostic$summary[2]),digits=6)

### Half-t ###

convergence_plots(GSPS.sim2_half_t)
half_t_diagnostic = convergence_diagnostics(GSPS.sim2_half_t)
half_t_diagnostic

xtable(as.data.frame(half_t_diagnostic$summary[1]),digits=6)
xtable(as.data.frame(half_t_diagnostic$summary[2]),digits=6)

### Density plots of posterior sigma_b distribution ###

plot(density(as.matrix(as.mcmc.list(GSPS.sim2))[, "sigma_b"]), col="black")
lines(density(as.matrix(as.mcmc.list(GSPS.sim2_gamma))[, "sigma_b"]), col="red")
lines(density(as.matrix(as.mcmc.list(GSPS.sim2_uniform))[, "sigma_b"]), col="blue")
lines(density(as.matrix(as.mcmc.list(GSPS.sim2_pc))[, "sigma_b"]), col="green")
lines(density(as.matrix(as.mcmc.list(GSPS.sim2_half_t))[, "sigma_b"]), col="yellow")



