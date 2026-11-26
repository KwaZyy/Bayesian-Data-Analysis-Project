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

ggplot(df, aes(x = x, y = density, color = prior)) +
  geom_line(linewidth = 1) +
  scale_color_manual(
    values = c("Half-Normal" = "black", "Inv-Gamma (Precision Gamma(0.5, 0.0005))" = "red", "Uniform(0, 66.0346)" = "blue",
               "PC (Exp(0.03250))" = "green", "Half-t (df = 3)" = "yellow")) +
  coord_cartesian(ylim = c(0, 0.03)) + labs(
    title = expression(paste("Comparison of Prior Distributions for ", sigma[b])),
    x = expression(sigma[b]), y = "Density", color = "Prior Distribution") +
  theme_bw() +
  theme(legend.position = "top")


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

##### Model 1 ####

### Gamma ###

traceplot(GSPS.sim1_gamma, density=FALSE)
summ_model1_gamma = summary(GSPS.sim1_gamma)
summ_model1_gamma
xtable(as.data.frame(summ_model1_gamma[1]),digits=6)
xtable(as.data.frame(summ_model1_gamma[2]),digits=6)

### Uniform ###

traceplot(GSPS.sim1_uniform, density=FALSE)
summ_model1_uniform = summary(GSPS.sim1_uniform)
summ_model1_uniform
xtable(as.data.frame(summ_model1_uniform[1]),digits=6)
xtable(as.data.frame(summ_model1_uniform[2]),digits=6)

### HalfNormal ###

traceplot(GSPS.sim1, density=FALSE)
summ_model1 = summary(GSPS.sim1)
summ_model1
xtable(as.data.frame(summ_model1[1]),digits=6)
xtable(as.data.frame(summ_model1[2]),digits=6)

### Penalized-Complexity ###

traceplot(GSPS.sim1_pc, density=FALSE)
summ_model1_pc = summary(GSPS.sim1_pc)
summ_model1_pc
xtable(as.data.frame(summ_model1_pc[1]),digits=6)
xtable(as.data.frame(summ_model1_pc[2]),digits=6)

### Half-t ###

traceplot(GSPS.sim1_half_t, density=FALSE)
summ_model1_half_t = summary(GSPS.sim1_half_t)
summ_model1_half_t
xtable(as.data.frame(summ_model1_half_t[1]),digits=6)
xtable(as.data.frame(summ_model1_half_t[2]),digits=6)

### Density plots ###

plot(density(as.matrix(as.mcmc.list(GSPS.sim1))[, "sigma_b"]), col="black")
lines(density(as.matrix(as.mcmc.list(GSPS.sim1_gamma))[, "sigma_b"]), col="red")
lines(density(as.matrix(as.mcmc.list(GSPS.sim1_uniform))[, "sigma_b"]), col="blue")
lines(density(as.matrix(as.mcmc.list(GSPS.sim1_pc))[, "sigma_b"]), col="green")
lines(density(as.matrix(as.mcmc.list(GSPS.sim1_half_t))[, "sigma_b"]), col="yellow")

##### Model 2 ####

### Gamma ###

traceplot(GSPS.sim2_gamma, density=FALSE)
summ_model2_gamma = summary(GSPS.sim2_gamma)
summ_model2_gamma
xtable(as.data.frame(summ_model2_gamma[1]),digits=6)
xtable(as.data.frame(summ_model2_gamma[2]),digits=6)

### Uniform ###

traceplot(GSPS.sim2_uniform, density=FALSE)
summ_model2_uniform = summary(GSPS.sim2_uniform)
summ_model2_uniform
xtable(as.data.frame(summ_model2_uniform[1]),digits=6)
xtable(as.data.frame(summ_model2_uniform[2]),digits=6)

### HalfNormal ###

traceplot(GSPS.sim2, density=FALSE)
summ_model2 = summary(GSPS.sim2)
summ_model2
xtable(as.data.frame(summ_model2[1]),digits=6)
xtable(as.data.frame(summ_model2[2]),digits=6)

### Penalized-Complexity ###

traceplot(GSPS.sim2_pc, density=FALSE)
summ_model2_pc = summary(GSPS.sim2_pc)
summ_model2_pc
xtable(as.data.frame(summ_model2_pc[1]),digits=6)
xtable(as.data.frame(summ_model2_pc[2]),digits=6)

### Half-t ###

traceplot(GSPS.sim2_half_t, density=FALSE)
summ_model2_half_t = summary(GSPS.sim2_half_t)
summ_model2_half_t
xtable(as.data.frame(summ_model2_half_t[1]),digits=6)
xtable(as.data.frame(summ_model2_half_t[2]),digits=6)


### Density plots ###

plot(density(as.matrix(as.mcmc.list(GSPS.sim2))[, "sigma_b"]), col="black")
lines(density(as.matrix(as.mcmc.list(GSPS.sim2_gamma))[, "sigma_b"]), col="red")
lines(density(as.matrix(as.mcmc.list(GSPS.sim2_uniform))[, "sigma_b"]), col="blue")
lines(density(as.matrix(as.mcmc.list(GSPS.sim2_pc))[, "sigma_b"]), col="green")
lines(density(as.matrix(as.mcmc.list(GSPS.sim2_half_t))[, "sigma_b"]), col="yellow")



