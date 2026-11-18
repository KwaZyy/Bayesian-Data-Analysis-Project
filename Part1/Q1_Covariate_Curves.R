##### Packages #####

library("rjags")
library(coda)
library(tidyverse)
library(lme4)

##### Reading data #####


GSPS = readRDS("Part1/Rdata/GSPS.RData")
GSPS = inner_join(GSPS, GSPS %>% group_by(id) %>% summarize(birth_cohort = round(median(year-age))))
GSPS = GSPS %>% mutate(age_c = age - mean(age), birth_cohort_c = birth_cohort - mean(birth_cohort))


##### Model 1 ####


load(file ="Part1/Rdata/model1_samples.RData")
samples = as.matrix(GSPS.sim1)

beta0 = samples[, "beta[1]"]
beta1 = samples[, "beta[2]"]
beta2 = samples[, "beta[3]"]
sigma_b = samples[, "sigma_b"]

### Age curves ###

x_grid = seq(min(GSPS$age_c), max(GSPS$age_c), length.out = 200)

log_lambda_mat = outer(x_grid, beta1, "*") +  outer(x_grid^2, beta2, "*") + 
  matrix(beta0, nrow = length(x_grid), ncol = length(beta0), byrow = TRUE)
lambda_mat = exp(log_lambda_mat)

## Conditional age curve (average subject with random intercept b = 0) ##

fit_summ_conditional_model1 = data.frame(x = x_grid,
  median = apply(lambda_mat, 1, median),
  lower  = apply(lambda_mat, 1, quantile, probs = 0.025),
  upper  = apply(lambda_mat, 1, quantile, probs = 0.975))

png("Part1/Figures/model1_conditional_age_curve.png", width = 800, height = 600)
ggplot(fit_summ_conditional_model1, aes(x = x+mean(GSPS$age), y = median)) +
  geom_line(color = "blue", linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, fill = "blue") +
  labs(x = "Age", y = "Expected amount of doctor visits in last three months",
    title = "Model 1 Conditional Age Curve With 95% Pointwise Credible Band") +
  theme_minimal()
dev.off()

## Marginal age curve ##

# Multiplying by E[exp(b)]
variance_correction = matrix(exp((sigma_b^2) / 2), nrow = length(x_grid), ncol = length(beta0), byrow = TRUE)
lambda_mat_marginal = exp(log_lambda_mat) * variance_correction

fit_summ_marginal_model1 = data.frame(
  x = x_grid,
  median = apply(lambda_mat_marginal, 1, median),
  lower  = apply(lambda_mat_marginal, 1, quantile, probs = 0.025),
  upper  = apply(lambda_mat_marginal, 1, quantile, probs = 0.975))

png("Part1/Figures/model1_marginal_age_curve.png", width = 800, height = 600)
ggplot(fit_summ_marginal_model1, aes(x = x+mean(GSPS$age), y = median)) +
  geom_line(color = "darkred", linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, fill = "darkred") +
  labs(x = "Age", y = "Expected amount of doctor visits in last three months",
       title = "Model 1 Marginal Age Curve With 95% Pointwise Credible Band") +
  theme_minimal()
dev.off()

## Both curves plotted ##

png("Part1/Figures/model1_age_curves.png", width = 800, height = 600)
ggplot(fit_summ_conditional_model1, aes(x = x + mean(GSPS$age), y = median)) +
  geom_line(aes(color = "Conditional"), linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = "Conditional"), alpha = 0.2) +
  geom_line(data = fit_summ_marginal_model1,
            aes(x = x + mean(GSPS$age),y = median, color = "Marginal"),linewidth = 1) +
  geom_ribbon(data = fit_summ_marginal_model1,
    aes(x = x + mean(GSPS$age), ymin = lower, ymax = upper, fill = "Marginal"),
    alpha = 0.2) + scale_color_manual(name = "Curve Type", values = c("Conditional" = "blue", "Marginal" = "darkred")) +
  scale_fill_manual(name = "Curve Type" , values = c("Conditional" = "blue", "Marginal" = "darkred")) +
  labs(x = "Age", y = "Expected amount of doctor visits in last three months") +
  theme_minimal() + theme(panel.border = element_rect(),axis.text=element_text(size=16),
                          axis.title=element_text(size=20,face="bold"))
dev.off()

##### Model 2 ####

load(file ="Part1/Rdata/model2_samples.RData")
samples = as.matrix(GSPS.sim2)

beta0 = samples[, "beta[1]"]
beta1 = samples[, "beta[2]"]
beta2 = samples[, "beta[3]"]
gamma1 = samples[, "gamma[1]"]
gamma2 = samples[, "gamma[2]"]
sigma_b = samples[, "sigma_b"]

### Age curves ###

x_grid = seq(min(GSPS$age_c), max(GSPS$age_c), length.out = 200)

# Taking birth_cohort_c = 0 (birth_cohort = mean = 1944.297)
# implies C_i = 0, so gamma parameters disappear
log_lambda_mat = outer(x_grid, beta1, "*") +  outer(x_grid^2, beta2, "*") + 
  matrix(beta0, nrow = length(x_grid), ncol = length(beta0), byrow = TRUE)
lambda_mat = exp(log_lambda_mat)

## Conditional age curve (average subject with random intercept b = 0) ##

fit_summ_conditional_age_model2 = data.frame(x = x_grid,
                                  median = apply(lambda_mat, 1, median),
                                  lower  = apply(lambda_mat, 1, quantile, probs = 0.025),
                                  upper  = apply(lambda_mat, 1, quantile, probs = 0.975))

png("Part1/Figures/model2_conditional_age_curve.png", width = 800, height = 600)
ggplot(fit_summ_conditional_age_model2, aes(x = x+mean(GSPS$age), y = median)) +
  geom_line(color = "blue", linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, fill = "blue") +
  labs(x = "Age", y = "Expected amount of doctor visits in last three months",
       title = "Model 2 Conditional Age Curve With 95% Pointwise Credible Band") +
  theme_minimal()
dev.off()

## Marginal age curve ##

# Multiplying by E[exp(b)]
variance_correction = matrix(exp((sigma_b^2) / 2), nrow = length(x_grid), ncol = length(beta0), byrow = TRUE)
lambda_mat_marginal = exp(log_lambda_mat) * variance_correction

fit_summ_marginal_age_model2 = data.frame(
  x = x_grid,
  median = apply(lambda_mat_marginal, 1, median),
  lower  = apply(lambda_mat_marginal, 1, quantile, probs = 0.025),
  upper  = apply(lambda_mat_marginal, 1, quantile, probs = 0.975))

png("Part1/Figures/model2_marginal_age_curve.png", width = 800, height = 600)
ggplot(fit_summ_marginal_age_model2, aes(x = x+mean(GSPS$age), y = median)) +
  geom_line(color = "darkred", linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, fill = "darkred") +
  labs(x = "Age", y = "Expected amount of doctor visits in last three months",
       title = "Model 2 Marginal Age Curve With 95% Pointwise Credible Band") +
  theme_minimal()
dev.off()

## Both curves plotted ##

png("Part1/Figures/model2_age_curves.png", width = 800, height = 600)
ggplot(fit_summ_conditional_age_model2, aes(x = x + mean(GSPS$age), y = median)) +
  geom_line(aes(color = "Conditional"), linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = "Conditional"), alpha = 0.2) +
  geom_line(data = fit_summ_marginal_age_model2,
            aes(x = x + mean(GSPS$age),y = median, color = "Marginal"),linewidth = 1) +
  geom_ribbon(data = fit_summ_marginal_age_model2,
              aes(x = x + mean(GSPS$age), ymin = lower, ymax = upper, fill = "Marginal"),
              alpha = 0.2) + scale_color_manual(name = "Curve Type", values = c("Conditional" = "blue", "Marginal" = "darkred")) +
  scale_fill_manual(name = "Curve Type" , values = c("Conditional" = "blue", "Marginal" = "darkred")) +
  labs(x = "Age", y = "Expected amount of doctor visits in last three months") +
  theme_minimal() + theme(panel.border = element_rect(),axis.text=element_text(size=16),
                            axis.title=element_text(size=20,face="bold"))
dev.off()


### Birth cohort curves ###

x_grid = seq(min(GSPS$birth_cohort_c), max(GSPS$birth_cohort_c), length.out = 200)

# Taking age_c = 0 (age = mean = 43.52569) implies A_i = 0, so beta1 and beta2 parameters disappear
log_lambda_mat = outer(x_grid, gamma1, "*") +  outer(x_grid^2, gamma2, "*") + 
  matrix(beta0, nrow = length(x_grid), ncol = length(beta0), byrow = TRUE)
lambda_mat = exp(log_lambda_mat)

## Conditional birth cohort curve (average subject with random intercept b = 0) ##

fit_summ_conditional_birth_cohort_model2 = data.frame(x = x_grid,
                                  median = apply(lambda_mat, 1, median),
                                  lower  = apply(lambda_mat, 1, quantile, probs = 0.025),
                                  upper  = apply(lambda_mat, 1, quantile, probs = 0.975))

png("Part1/Figures/model2_conditional_birth_cohort_curve.png", width = 800, height = 600)
ggplot(fit_summ_conditional_birth_cohort_model2, aes(x = x+mean(GSPS$birth_cohort), y = median)) +
  geom_line(color = "blue", linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, fill = "blue") +
  labs(x = "Birth cohort", y = "Expected amount of doctor visits in last three months",
       title = "Model 2 Conditional Birth Cohort Curve With 95% Pointwise Credible Band") +
  theme_minimal()
dev.off()

## Marginal birth cohort curve ##

# Multiplying by E[exp(b)]
variance_correction = matrix(exp((sigma_b^2) / 2), nrow = length(x_grid), ncol = length(beta0), byrow = TRUE)
lambda_mat_marginal = exp(log_lambda_mat) * variance_correction

fit_summ_marginal_birth_cohort_model2 = data.frame(
  x = x_grid,
  median = apply(lambda_mat_marginal, 1, median),
  lower  = apply(lambda_mat_marginal, 1, quantile, probs = 0.025),
  upper  = apply(lambda_mat_marginal, 1, quantile, probs = 0.975))

png("Part1/Figures/model2_marginal_birth_cohort_curve.png", width = 800, height = 600)
ggplot(fit_summ_marginal_birth_cohort_model2, aes(x = x+mean(GSPS$birth_cohort), y = median)) +
  geom_line(color = "darkred", linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, fill = "darkred") +
  labs(x = "Birth Cohort", y = "Expected amount of doctor visits in last three months",
       title = "Model 2 Marginal Birth Cohort Curve With 95% Pointwise Credible Band") +
  theme_minimal()
dev.off()

## Both curves plotted ##

png("Part1/Figures/model2_birth_cohort_curves.png", width = 800, height = 600)
ggplot(fit_summ_conditional_birth_cohort_model2, aes(x = x + mean(GSPS$birth_cohort), y = median)) +
  geom_line(aes(color = "Conditional"), linewidth = 1) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = "Conditional"), alpha = 0.2) +
  geom_line(data = fit_summ_marginal_birth_cohort_model2,
            aes(x = x + mean(GSPS$birth_cohort),y = median, color = "Marginal"),linewidth = 1) +
  geom_ribbon(data = fit_summ_marginal_birth_cohort_model2,
              aes(x = x + mean(GSPS$birth_cohort), ymin = lower, ymax = upper, fill = "Marginal"),
              alpha = 0.2) + scale_color_manual(name = "Curve Type", values = c("Conditional" = "blue", "Marginal" = "darkred")) +
  scale_fill_manual(name = "Curve Type" , values = c("Conditional" = "blue", "Marginal" = "darkred")) +
  labs(x = "Birth Cohort", y = "Expected amount of doctor visits in last three months") +
  theme_minimal() + theme(panel.border = element_rect(),axis.text=element_text(size=16),
                          axis.title=element_text(size=20,face="bold"))
dev.off()
