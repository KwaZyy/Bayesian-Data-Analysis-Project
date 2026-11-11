##### Packages #####

library("rjags")
library(coda)
library(tidyverse)
library(lme4)

##### Reading data #####


GSPS = readRDS("Part1/Rdata/GSPS.RData")
GSPS = inner_join(GSPS, GSPS %>% group_by(id) %>% summarize(birth_cohort = median(year-age)))
GSPS = GSPS %>% mutate(age_c = age - mean(age), age_c2 = age_c^2)
load(file ="Part1/Rdata/model1_samples.RData")

##### Model 1 ####

# Trace plots
plot(GSPS.sim1, trace = TRUE, density = FALSE)

# Density plots
plot(GSPS.sim1, trace = FALSE, density = TRUE)

# Comparison against GLMM
model_c <- glmer(
  docvis ~ age_c + I(age_c^2)+ (1 | id),
  data = GSPS,
  family = poisson(link = "log")
)
summary(model_c) # Comparison against beta and sigma_b parameter estimates


# Effective Sample Size
effectiveSize(GSPS.sim1)

# Summary of model
summ_model1 = summary(GSPS.sim1)
summ_model1

# 5% MCSE against posterior SD ratio
sd_vals = summ_model1$statistics[, "SD"]
mcse_vals = summ_model1$statistics[, "Time-series SE"]
mcse_vals / sd_vals # <= 5%


# Autocorrelation plot
acfplot(GSPS.sim1)

# Cross correlation plot
crosscorr.plot(GSPS.sim1)

# Gelman plot and diagnostic
gelman.plot(GSPS.sim1,ask=FALSE)
gelman.diag(GSPS.sim1)

# Geweke plot and diagnostic
geweke.diag(GSPS.sim1)
geweke.plot(GSPS.sim1[[1]],ask=FALSE)
geweke.plot(GSPS.sim1[[2]],ask=FALSE)
geweke.plot(GSPS.sim1[[3]],ask=FALSE)


##### Model 2 ####

