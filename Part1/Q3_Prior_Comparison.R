##### Packages #####

library("rjags")
library(coda)
library(tidyverse)
library(lme4)
library(xtable)

##### Reading data #####

# Loading model 1 gamma samples
load(file ="Part1/Rdata/model1_gamma_samples.RData")


##### Model 1 ####

### Gamma ###

traceplot(GSPS.sim1_gamma, density=FALSE)
summ_model1_gamma = summary(GSPS.sim1_gamma)
summ_model1_gamma
xtable(as.data.frame(summ_model1_gamma[1]),digits=6)
xtable(as.data.frame(summ_model1_gamma[2]),digits=6)

