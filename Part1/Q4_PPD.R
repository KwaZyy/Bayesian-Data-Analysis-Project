##### Packages #####

library("rjags")
library(coda)
library(tidyverse)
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

# model 2
load("Part1/Rdata/model2_samples.RData")


# Only for individual 1886!
same_indiv_predict = function(GSPS.sim, birth_cohort = 1928, age, model2 = FALSE) {
  samples = as.matrix(as.mcmc.list(GSPS.sim))
  beta0 = samples[, "beta[1]"]; beta1 = samples[, "beta[2]"]; beta2 = samples[, "beta[3]"]
  b = samples[, "b[1886]"]
  
  S = length(beta0) # Amount of posterior samples
  if (model2) { gamma1 = samples[, "gamma[1]"]; gamma2 = samples[, "gamma[2]"]}
  
  # Linear predictor, including random intercept
  log_lambda = beta0 + beta1 * (age - mean(GSPS$age)) + beta2 * (age - mean(GSPS$age))^2 + b
  
  if (model2) {
    log_lambda = log_lambda + gamma1 * (birth_cohort - mean(GSPS$birth_cohort)) +
      gamma2 * (birth_cohort - mean(GSPS$birth_cohort))^2
  }
  lambda = exp(log_lambda)
  y_new = rpois(S, lambda = lambda)
  return (y_new)
}


new_indiv_predict = function(GSPS.sim, birth_cohort = 1928, age, model2 = FALSE) {
  samples = as.matrix(as.mcmc.list(GSPS.sim))
  beta0 = samples[, "beta[1]"]; beta1 = samples[, "beta[2]"]; beta2 = samples[, "beta[3]"]
  sigma_b = samples[, "sigma_b"]
  S = length(beta0) # Amount of posterior samples
  if (model2) { gamma1 = samples[, "gamma[1]"]; gamma2 = samples[, "gamma[2]"]}

  b = rnorm(S, mean = 0, sd = sigma_b)
  
  # Linear predictor, including random intercept
  log_lambda = beta0 + beta1 * (age - mean(GSPS$age)) + beta2 * (age - mean(GSPS$age))^2 + b
  
  if (model2) {
    log_lambda = log_lambda + gamma1 * (birth_cohort - mean(GSPS$birth_cohort)) +
      gamma2 * (birth_cohort - mean(GSPS$birth_cohort))^2
  }
  lambda = exp(log_lambda)
  y_new = rpois(S, lambda = lambda)
  return (y_new)
}

hist_predict = function(y, xmax = NA, bins = NA) {
  df = data.frame(y = y)
  if (is.na(xmax)) { xmax = max(y)}
  
  # Such that each integer corresponds to a bin (if bin is not specified)
  if (is.na(bins)) { bins = xmax + 1}
  
  # Compute histogram heights first so we can place the label cleanly near the top
  hist_data = ggplot_build(
    ggplot(df, aes(x = y)) +
      geom_histogram(aes(y = after_stat(count / sum(count))), bins = bins)
  )$data[[1]]
  
  y_max = max(hist_data$y, na.rm = TRUE)
  
  p = ggplot(df, aes(x = y)) +
    geom_histogram(aes(y = after_stat(count / sum(count))), fill = "skyblue",
                   col = "black", bins = bins) +
    labs(x = "Amount of doctor visits in the last three months",y = "Proportion of draws") +
    geom_density(linewidth = 0.75, col="black") +
    theme_bw()
  if (!is.na(xmax)) { p = p + scale_x_continuous(limits = c(NA, xmax))}
  
  print(p)
  invisible(p)
}

#### Prediction for individual 1886 for age 66 ####

set.seed(13)

# Model 1
y_same_indiv_model1 = same_indiv_predict(GSPS.sim1, 1928, 66)
summary(y_same_indiv_model1)
var(y_same_indiv_model1)

png("Part1/Figures/indiv_1886_model1_hist.png", width = 400, height = 300)
hist_predict(y_same_indiv_model1, xmax = max(y_same_indiv_model1),
             bins = max(y_same_indiv_model1) - min(y_same_indiv_model1) + 1) 
dev.off()


# Model 2
y_same_indiv_model2 = same_indiv_predict(GSPS.sim2, 1928, 66, model2 = TRUE)
summary(y_same_indiv_model2)
var(y_same_indiv_model2)

png("Part1/Figures/indiv_1886_model2_hist.png", width = 400, height = 300)
hist_predict(y_same_indiv_model2, xmax = max(y_same_indiv_model2),
             bins = max(y_same_indiv_model2) - min(y_same_indiv_model2) + 1) 
dev.off()

#### Prediction of a new individual also born in 1928 with age 66 #####
# Model 1
y_new_indiv_model1 = new_indiv_predict(GSPS.sim1, 1928, 66)
summary(y_new_indiv_model1)
var(y_new_indiv_model1)

png("Part1/Figures/new_indiv_model1_hist.png", width = 400, height = 300)
hist_predict(y_new_indiv_model1, xmax = 100) # xmax = 100 such that the histogram is not squished
dev.off()

# Model 2
y_new_indiv_model2 = new_indiv_predict(GSPS.sim2, 1928, 66, model2 = TRUE)
summary(y_new_indiv_model2)
var(y_new_indiv_model2)

png("Part1/Figures/new_indiv_model2_hist.png", width = 400, height = 300)
hist_predict(y_new_indiv_model1, xmax = 100) # xmax = 100 such that the histogram is not squished

dev.off()

