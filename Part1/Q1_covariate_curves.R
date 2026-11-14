##### Packages #####

library("rjags")
library(coda)
library(tidyverse)
library(lme4)

##### Reading data #####


GSPS = readRDS("Part1/Rdata/GSPS.RData")
GSPS = inner_join(GSPS, GSPS %>% group_by(id) %>% summarize(birth_cohort = round(median(year-age))))
GSPS = GSPS %>% mutate(age_c = age - mean(age), birth_cohort_c = birth_cohort - mean(birth_cohort))
load(file ="Part1/Rdata/model1_samples.RData")


##### Model 1 ####

samples = as.matrix(GSPS.sim1)

beta1 = samples[, "beta[1]"]
beta2 = samples[, "beta[2]"]
beta3 = samples[, "beta[3]"]
sigma_b = samples[, "sigma_b"]

x_grid = seq(min(GSPS$age_c), max(GSPS$age_c), length.out = 200)

log_lambda_mat = outer(x_grid, beta2, "*") +  outer(x_grid^2, beta3, "*") + 
  matrix(beta1, nrow = length(x_grid), ncol = length(beta1), byrow = TRUE)
lambda_mat = exp(log_lambda_mat)

### Conditional age curve (average subject with random intercept b = 0) ###

fit_summ_conditional = data.frame(x = x_grid,
  median = apply(lambda_mat, 1, median),
  lower  = apply(lambda_mat, 1, quantile, probs = 0.025),
  upper  = apply(lambda_mat, 1, quantile, probs = 0.975))


ggplot(fit_summ_conditional, aes(x = x+mean(GSPS$age), y = median)) +
  geom_line(color = "blue", linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, fill = "blue") +
  labs(x = "Age", y = "Expected amount of doctor visits in last three months",
    title = "Model 1 Conditional Age Curve With 95% Pointwise Credible Band") +
  theme_minimal()


### Marginal age curve ###

# Multiplying by E[exp(b)]
variance_correction = matrix(exp((sigma_b^2) / 2), nrow = length(x_grid), ncol = length(beta1), byrow = TRUE)
lambda_mat_marginal = exp(log_lambda_mat) * variance_correction

fit_summ_marginal = data.frame(
  x = x_grid,
  median = apply(lambda_mat_marginal, 1, median),
  lower  = apply(lambda_mat_marginal, 1, quantile, probs = 0.025),
  upper  = apply(lambda_mat_marginal, 1, quantile, probs = 0.975))

ggplot(fit_summ_marginal, aes(x = x+mean(GSPS$age), y = median)) +
  geom_line(color = "darkred", linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, fill = "darkred") +
  labs(x = "Age", y = "Expected amount of doctor visits in last three months",
       title = "Model 1 Marginal Age Curve With 95% Pointwise Credible Band") +
  theme_minimal()
