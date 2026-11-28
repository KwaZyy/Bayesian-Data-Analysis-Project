##### Packages #####

library("rjags")
library(coda)
library(tidyverse)
library(extraDistr)

##### Reading data #####

GSPS = readRDS("Part1/Rdata/GSPS.RData")
GSPS = inner_join(GSPS, GSPS %>% group_by(id) %>% summarize(birth_cohort = round(median(year-age))))
GSPS = GSPS %>% mutate(age_c = age - mean(age), birth_cohort_c = birth_cohort - mean(birth_cohort))
N = nrow(GSPS)
N_patient = length(unique(GSPS$id)) # Amount of patients

#### Data to keep in WinBUGS ####

my.data = list(docvis=GSPS$docvis,id = GSPS$id, age_c=GSPS$age_c,
               age_c2=GSPS$age_c^2, birth_cohort_c = GSPS$birth_cohort_c,
               birth_cohort_c2 = GSPS$birth_cohort_c^2, N=N, N_patient = N_patient)


set.seed(81516)
## Starting values
my.inits <- function() {
  list(
    beta  = rnorm(3, 0, 1),
    gamma  = rnorm(2, 0, 1),
    sigma_b = rhnorm(1,sigma=sqrt(5))
  )
}


## This compiles and initializes the model:

# It is worth noting that JAGS automatically has a burn-in of 1000
jags = jags.model(file="Part1/WinBUGS/model2_winbugs.txt",
                  data = my.data,
                  inits = my.inits,
                  n.chains = 3)


parameters = c("beta", "gamma", "sigma_b", "b[1886]",
          "T_zero_c", "T_chi_rep", "T_chi_obs", "T_cnt")

##  Run the Markov Chain for a burn-in period
update(jags, 35000) # So a total burn-in of 1000 + 35000 = 36000

## Get samples from the posterior distribution of the parameters
GSPS.sim2 = coda.samples(model = jags,
                         variable.names = parameters,
                         n.iter=25000, 
                         n.chains=3)

## Saving data
save(GSPS.sim2, file = "Part1/Rdata/model2_samples.RData")
save(jags, file = "Part1/Rdata/jags_model2.RData")