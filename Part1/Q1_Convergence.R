##### Packages #####

library("rjags")
library(coda)
library(tidyverse)
library(lme4)
library(xtable)

##### Reading data #####

# Loading and modifying GSPS data
GSPS = readRDS("Part1/Rdata/GSPS.RData")
GSPS = inner_join(GSPS, GSPS %>% group_by(id) %>% summarize(birth_cohort = round(median(year-age))))
GSPS = GSPS %>% mutate(age_c = age - mean(age), birth_cohort_c = birth_cohort - mean(birth_cohort))

# Loading model 1 samples
load(file ="Part1/Rdata/model1_samples.RData")

# Loading model 2 samples
load(file ="Part1/Rdata/model2_samples.RData")

##### Model 1 ####

params_model1 = GSPS.sim1[, c("beta[1]","beta[2]","beta[3]", "sigma_b")]


# Trace plots
plot(params_model1, trace = TRUE, density = FALSE)
plot(params_model1[[1]], trace = TRUE, density = FALSE)
plot(params_model1[[2]], trace = TRUE, density = FALSE)
plot(params_model1[[3]], trace = TRUE, density = FALSE)

# Density plots
plot(params_model1, trace = FALSE, density = TRUE)

# Comparison against GLMM
model1_c = glmer(
  docvis ~ age_c + I(age_c^2)+ (1 | id),
  data = GSPS,
  family = poisson(link = "log")
)
summary(model1_c) # Comparison against beta and sigma_b parameter estimates


# Effective Sample Size
effectiveSize(params_model1)

# Summary of model
summ_model1 = summary(params_model1)
summ_model1
xtable(as.data.frame(summ_model1[1]),digits=6)
xtable(as.data.frame(summ_model1[2]),digits=6)
# 5% MCSE against posterior SD ratio
sd_vals = summ_model1$statistics[, "SD"]
mcse_vals = summ_model1$statistics[, "Time-series SE"]
mcse_vals / sd_vals # <= 5%


# Autocorrelation plot
acfplot(params_model1)

# Cross correlation plot
crosscorr.plot(params_model1)

# Gelman plot and diagnostic
gelman.plot(params_model1,ask=FALSE)
gelman.diag(params_model1)

# Geweke plot and diagnostic
geweke.diag(params_model1)
geweke.plot(params_model1[[1]],ask=FALSE)
geweke.plot(params_model1[[2]],ask=FALSE)
geweke.plot(params_model1[[3]],ask=FALSE)


##### Model 2 ####

params_model2 = GSPS.sim2[, c("beta[1]","beta[2]","beta[3]",
                              "gamma[1]", "gamma[2]", "sigma_b")]


# Trace plots
plot(params_model2, trace = TRUE, density = FALSE)
plot(params_model2[[1]], trace = TRUE, density = FALSE)
plot(params_model2[[2]], trace = TRUE, density = FALSE)
plot(params_model2[[3]], trace = TRUE, density = FALSE)

# Density plots
plot(params_model2, trace = FALSE, density = TRUE)

# Comparison against GLMM
model2_c = glmer(
  docvis ~ age_c + I(age_c^2) +
    + birth_cohort_c + I(birth_cohort_c^2) + (1 | id),
  data = GSPS,
  family = poisson(link = "log")
)
summary(model2_c) # Comparison against beta, gamma and sigma_b parameter estimates


# Effective Sample Size
effectiveSize(params_model2)

# Summary of model
summ_model2 = summary(params_model2)
summ_model2

xtable(as.data.frame(summ_model2[1]),digits=6)
xtable(as.data.frame(summ_model2[2]),digits=6)
# 5% MCSE against posterior SD ratio
sd_vals = summ_model2$statistics[, "SD"]
mcse_vals = summ_model2$statistics[, "Time-series SE"]
mcse_vals / sd_vals # <= 5%


# Autocorrelation plot
acfplot(params_model2)

# Cross correlation plot
crosscorr.plot(params_model2)

# Gelman plot and diagnostic
gelman.plot(params_model2,ask=FALSE)
gelman.diag(params_model2)

# Geweke plot and diagnostic
geweke.diag(params_model2)
geweke.plot(params_model2[[1]],ask=FALSE)
geweke.plot(params_model2[[2]],ask=FALSE)
geweke.plot(params_model2[[3]],ask=FALSE)
