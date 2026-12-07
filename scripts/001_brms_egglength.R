###############################################################################
##  Script: Effect of parental age on egg size
##  Note:   using a lognormal model
##Including all of the measured eggs within a single model
###############################################################################

# ===========================================================================
# 1. SETUP--------------------------------------------------------------------
# ===========================================================================

#Locking the following to the correct versions mentioned in our manuscript
renv::install("BaSTA@2.0.2") #need to correct version number in the revised manuscript
renv::install("brms@2.21.0") #this is the correct version used in the manuscript
renv::install("xfun")
renv::install("cmdstanr", repos = c('https://stan-dev.r-universe.dev', getOption("repos")))

#Use cmdstanr throughout so ensure a version is available on your local desktop
cmdstanr::set_cmdstan_path("C:/Users/markd/.cmdstan/cmdstan-2.40.0")
cmdstanr::cmdstan_version()
renv::snapshot(packages = "cmdstanr") #snapshot at version 0.9.0

library(dplyr) #v.1.1.4
library(tidyr)  #v.1.3.1
library(ggplot2) #v.4.0.0
library(patchwork) #v.1.3.0
library(ggpubr) #v.0.6.1
library(ggdist) #v.3.3.3
library(ggridges) #v.0.5.6
library(emmeans) #v.1.10.1
library(brms) #v.2.21.0
library(bayesplot) #v.1.11.1
library(bayestestR) #v.0.17.0
library(tidybayes) #v.3.0.7
library(parameters) #v.0.28.2
library(loo) #v.2.8.0
library(car) #v.3.1.2
library(lme4) #v.1.1.35.2
library(gt) #v.10.1
library(gtsummary) #v.1.7.2
library(rptR)#v.0.9.22
library(hexbin)#v.1.28.6

#all installed packages can be found in the renv folder

## Stan backend -------------------------------------------------------------
options(brms.backend = "cmdstanr") #useses cmdstan v.2.40.0
options(mc.cores = parallel::detectCores())


# ===========================================================================
# 2. DATA ORGANISATION-------------------------------------------------------
# ===========================================================================

#Loading and filtering data--------------------------------------------------
eggdata<-readRDS("./data/F0_egglengthdata.RDS")

#Need to remove outliers with an egg length <1mm (these were measured incorrectly)
eggdata <-eggdata %>% 
  filter(!egg_length<1)

#Creating a unique clutch identifer for eggs (to later control for the effects of a shared batch identity)

# assigning eggIDs
eggdata <- eggdata %>%
  group_by(female_id, timepoint) %>% 
  mutate(eggID=cur_group_id())


##### Part 1: REPEATABILITY ANALYSIS (how repeatable are the eggs from a single timepoint and across the females lifespan) #####
##
#assessing repeatbility model using rptR and a random slopes approach

#filtering data to just day of laying
eggdata_d0<-eggdata %>% 
  filter(day == "day_0")

#repetability on day 0
rep_volume_model <- rpt(egg_length ~
                          avg.age_scaled+
                          delta_age_scaled +
                          temperature+ 
                          (1|eggID)+
                          (1+delta_age_scaled|female_id), #using a random slope approach
                        grname = c("female_id", "eggID"), 
                        data = eggdata,
                        datatype = "Gaussian", 
                        nboot = 1000, 
                        npermut = 0)
summary(rep_volume_model)


# ===========================================================================
# 3. SUMMARY STATISTICS--------------------------------------------------------
# ===========================================================================

# looking at the distribution of data
hist_egg_length <- ggplot(eggdata, aes(x = egg_length)) +
  geom_histogram() +
  theme_classic() +
  ylab('Count') +
  xlab('Egg length')

### 1.Mean F1 total mass and standard deviation (for building model priors for the intercept)##

#Overall mean and SD (used to build intercept priors later)-----------------------
sum_overall <- eggdata %>%
  summarise(
    egg_size   = mean(egg_length),
    sd_total    = sd(egg_length),
    n_eggs = n()
  )

range(eggdata$egg_length)#egg length ranges from anywhere between 1.866m - 3.454mm


#Effect of day on egg length
sum_datday <- eggdata %>% 
  group_by(day) %>% 
  summarise(
    mean_prop = mean(egg_length, na.rm = TRUE),
    sd_total = sd(egg_length, na.rm = TRUE),
    n_females = n_distinct(female_id),
    n_eggs = n(),
    .groups = "drop"
  )
#day   mean_prop sd_total n_females number egg measurements
#day_0      2.53    0.113        77         2280 measured at laying
#day_5      2.93    0.160        76         1933 measured on day five of laying


#2. Mean effect of parental age on egg length
sum_datage <- eggdata %>% 
  group_by(timepoint) %>% 
  summarise(
    mean_prop = mean(egg_length, na.rm = TRUE),
    sd_total = sd(egg_length, na.rm = TRUE),
    n_egg = n(),
    n_females = n_distinct(female_id),
    .groups = "drop"
  )

#timepoint      mean_length sd_total n_egg n_females

#1         2      2.69       0.241   718        76
#2         3      2.71       0.245   688        73
#3         4      2.75       0.251   657        72
#4         5      2.75       0.239   602        65
#5         6      2.73       0.238   622        66
#6         7      2.69       0.238   540        62
#7         8      2.65       0.242   386        47

#creating a new random variable for clutch level random effects (i.e., incubation dish effects)

# assigning clutchIDs
eggdata <- eggdata %>%
  group_by(female_id, timepoint) %>% 
  mutate(eggID=cur_group_id())

## Initial Collinearity checks --------------------------------------------------------
#Assess for multicollineairty after the model has been fitted with the mcmcpairs function
X <- model.matrix(
  ~ avg.age_scaled + delta_age_scaled + temperature + day + mothers_bodymass_scaled,
  data = data.frame(
    avg.age_scaled                       = eggdata$avg.age_scaled,
    delta_age_scaled                    = eggdata$delta_age_scaled,
    temperature                       = eggdata$temperature,
    mothers_bodymass_scaled           =eggdata$mothers_bodymass_scaled,
     day           = eggdata$day
  )
)

cor<-cor(X[, -1])  # correlation matrix (excluding intercept column)
heatmap(cor)

# ===========================================================================
# 4. MODEL STRUCTURE SELECTION-----------------------------------------------
# ===========================================================================
# Assuming a lognormal distribution (constrains egg length to be positive)
#The following models vary in  their random-effects structure and assess
# whether a quadratic delta-age term is warranted (or if this is too complex)
#In these models, using default priors. Prior specification occurs later

## 4.1 Baseline: random intercept only, linear delta age --------------------
mod1_lognormal<-brm(egg_length~
                           avg.age_scaled+
                           delta_age_scaled +
                           mothers_bodymass_scaled+
                           temperature+
                           day+
                           (1|female_id),
                         family= brms::lognormal,
                         data=eggdata,
                         save_pars = save_pars(all = TRUE),
                         iter=10000,
                         control=list(adapt_delta=0.95),
                         core=4)
summary(mod1_lognormal) 
saveRDS(mod1_lognormal, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod1_lognormal.rda")
mod1_lognormal<-readRDS("scripts/model_outputs/Offspring Trait Models/egg length/mod1_lognormal.rda")


#model diagnostics
loo_base <- loo(mod1_lognormal, save_psis = TRUE)
plot(loo_base) #Model fits very well to a lognormal distribution

#Loo probability integral transform (PIT) plots
pp_check(mod1_lognormal, type="loo_pit_qq", ndraws=100) #very good fit
pp_check(mod1_lognormal, type ="loo_pit_overlay", ndraws=100) 



## 4.2 Quadratic delta-age term (orthogonal quadratic)-----------------------------
mod2_quadraticage <- brm(
  egg_length ~ avg.age_scaled + 
    poly(delta_age_scaled,2) +
    mothers_bodymass_scaled +
    temperature+ 
    day + 
    (1 | female_id)+
    (1|eggID),
  family  = brms::lognormal,
  data    = eggdata,
  warmup = 2500,
  iter    = 10000,
  control = list(adapt_delta = 0.95),
  save_pars = save_pars(all = TRUE),
  cores   = 4
)
summary(mod2_quadraticage)
plot(mod2_quadraticage) #quick visulisation of chains
saveRDS(mod2_quadraticage, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod2_quadraticage.rda")
mod2_quadraticage <- readRDS(
  "scripts/model_outputs/Offspring Trait Models/egg length/mod2_quadraticage.rda")

#model diagnostics
loo_quadraticage <- loo(mod2_quadraticage, save_psis = TRUE, moment_match = TRUE)
plot(loo_quadraticage)
mcmcpairs<-mcmc_pairs(mod2_quadraticage, 
                         pars = variables(mod2_quadraticage)[2:7],
                         off_diag_fun = "hex") #checking for multicollinearity (possibly for the two temperatures, but this makes sense)

#Loo probability integral transform (PIT) plots
pp_check(mod2_quadraticage, type="loo_pit_qq", ndraws=100) #very good fit
pp_check(mod2_quadraticage, type ="loo_pit_overlay", ndraws=100) 


## 4.3 Random slopes (intercept + delta age) --------------------------------
#random slopes fitted with a linear delta age term
mod3_randomslopes<-brm(egg_length~
                           avg.age_scaled+ 
                           delta_age_scaled +
                           temperature + 
                           day+
                           mothers_bodymass_scaled+
                           (1+delta_age_scaled|female_id)+
                           (1|eggID),
                         family=brms::lognormal,
                         data=eggdata,
                         warmup = 2500,
                         iter=10000,
                         save_pars = save_pars(all = TRUE),
                         control=list(adapt_delta=0.95),
                         core=4)
summary(mod3_randomslopes)
saveRDS(mod3_randomslopes , file = "scripts/model_outputs/Offspring Trait Models/egg length/mod3_randomslopes.rda")
mod3_randomslopes<-readRDS("scripts/model_outputs/Offspring Trait Models/egg length/mod1.1_randomslopes.rda")

#model diagnostics
loo_randomslopes <- loo(mod3_randomslopes, save_psis = TRUE, moment_match = TRUE)
plot(loo_randomslopes)

#Loo probability integral transform (PIT) plots
pp_check(mod3_randomslopes, type="loo_pit_qq", ndraws=100) #very good fit
pp_check(mod3_randomslopes, type ="loo_pit_overlay", ndraws=100) 


## 4.4. Random slopes (intercept + delta age) --------------------------------
#random slopes fitted with a quadratic delta age term
mod4_randomslopes_quadratic<-brm(egg_length~
                                     avg.age_scaled + 
                                     poly(delta_age_scaled,2) +
                                     mothers_bodymass_scaled +
                                     temperature+ 
                                     day + 
                           (1+delta_age_scaled|female_id)+
                           (1|eggID),
                         family= brms::lognormal,
                         data=eggdata,
                         warmup = 2500,
                         iter=10000,
                         save_pars = save_pars(all = TRUE),
                         control=list(adapt_delta=0.95),
                         core=4)
summary(mod4_randomslopes_quadratic)
saveRDS(mod4_randomslopes_quadratic , file = "scripts/model_outputs/Offspring Trait Models/egg length/mod4_randomslopes_quadratic.rda")
mod4_randomslopes_quadratic<-readRDS("scripts/model_outputs/Offspring Trait Models/egg length/mod4_randomslopes_quadratic.rda")

#model diagnostics
loo_quadraticage_random <- loo(mod4_randomslopes_quadratic)
plot(loo_quadraticage_random)

#Loo probability integral transform (PIT) plots
pp_check(mod4_randomslopes_quadratic, type="loo_pit_qq", ndraws=100) #very good fit
pp_check(mod4_randomslopes_quadratic, type ="loo_pit_overlay", ndraws=100) 


## 4.5 LOO comparison: random-effects and quadratic structure ---------------
#thinning the posterior draws so the model comapirisons are more efificient to run

thin_loo <- function(fit, target = 4000, seed = 1) {
  ll <- log_lik(fit)
  n_draws <- nrow(ll)
  
  if (n_draws > target) {
    keep <- round(seq(1, n_draws, length.out = target))
    ll <- ll[keep, ]
  }
  
  loo(ll, save_psis = TRUE) 
}

#Loctaiopn component models
models_series1 <- list(
  mod1_lognormal,
  mod2_quadraticage,
  mod3_randomslopes,
  mod4_randomslopes_quadratic
)

loo_list_location_comparison1 <- lapply(models_series1, thin_loo, target = 4000)
loo_hypothesis_models_location1 <- loo_compare(loo_list_location_comparison1)

#Selecting the model with the quadratic effect of delta age moving forward
#(model 4 displays the best fit)

## 4.6 Distributional models: evidence for sigma submodel ------------------
# Does parental age (and/or temperature) predict residual variance?
mod5_sigma <- brm(
  bf(egg_length~
      avg.age_scaled + 
      poly(delta_age_scaled,2)+
      mothers_bodymass_scaled +
      temperature+ 
      day + 
      (1+delta_age_scaled|female_id)+
      (1|eggID),
     sigma ~ delta_age_scaled),
  family  = brms::lognormal,
  data    = eggdata,
  warmup = 2500,
  iter    = 10000,
  control = list(adapt_delta = 0.95),
  save_pars = save_pars(all = TRUE),
  cores   = 4
)
saveRDS(mod5_sigma,
        "scripts/model_outputs/Offspring Trait Models/egg length/mod5_sigma.rda")
mod5_sigma <- readRDS(
  "scripts/model_outputs/Offspring Trait Models/egg length/mod5_sigma.rda")

#model diagnostics
loo_sigma <- loo(mod5_sigma, save_psis = TRUE, moment_match = TRUE)
plot(loo_sigma)

#Loo probability integral transform (PIT) plots
pp_check(mod5_sigma, type="loo_pit_qq", ndraws=100) #very good fit
pp_check(mod5_sigma, type ="loo_pit_overlay", ndraws=100) 


#4.7. parental age and temperature and day on sigma---------------------
mod6_sigma_temp <- brm(
  bf(egg_length ~
       avg.age_scaled + 
       poly(delta_age_scaled,2)+
       mothers_bodymass_scaled +
       temperature+ 
       day + 
       (1+delta_age_scaled|female_id)+
       (1|eggID),
     sigma ~ delta_age_scaled + temperature + day),
  family  = brms::lognormal,
  data    = eggdata,
  iter    = 5000,
  control = list(adapt_delta = 0.95),
  save_pars = save_pars(all = TRUE),
  cores   = 4
)
saveRDS(mod6_sigma_temp,
        "scripts/model_outputs/Offspring Trait Models/egg length/mod6_sigma_temp.rda")
mod6_sigma_temp <- readRDS(
  "scripts/model_outputs/Offspring Trait Models/egg length/mod6_sigma_temp.rda")

#model diagnostics
loo_sigma_temp <- loo(mod6_sigma_temp, save_psis = TRUE, moment_match = TRUE)
plot(loo_sigma_temp)

#Loo probability integral transform (PIT) plots
pp_check(mod6_sigma_temp, type="loo_pit_qq", ndraws=100) #very good fit
pp_check(mod6_sigma_temp, type ="loo_pit_overlay", ndraws=100) 


## LOO comparison across distributional model variants ----------------------
models_series2 <- list(
  mod4_randomslopes_quadratic,
  mod5_sigma,
  mod6_sigma_temp
)

loo_list_comparison2 <- lapply(models_series2, thin_loo, target = 4000)
loo_hypothesis_models <- loo_compare(loo_list_comparison2)

#best-fitting model is model 6
# ===========================================================================
# 5. PRIOR SPECIFICATION-----------------------------------------------------
# ===========================================================================
# Priors assume all continuous predictors are mean-centred and SD-scaled.
# Intercept prior informed by observed mean and SD of egg length.

#---------------------Setting up the priors-------------------------------------

#what's the range of our data?
range(eggdata$egg_length) #Cricket eggs range in size from 0.8 mm to 3.454 mm
mean(eggdata$egg_length) #2.7133333
log(2.71306) # should be set at 0.9980771
sigma_emp <- sd(log(eggdata$egg_length))#0.08848028
log(0.08848028) #intercept should be set at -2.424976

#(this SD on the lognormal scale passes through a further log link in the lognormal model)
#weak prior has an SD of log(0.5)

#-----------------------------Prior only model----------------------------------------------------------------------

## Diffuse priors -------------------------------------------------------------
#Flat priors that are very similar to the brms defaults
Diffusepriors <- c(
  prior(normal(0.998, 0.0884), class = "Intercept"), 
  prior(normal(log(0.0884), 1.5), class = "Intercept", dpar="sigma"),
  prior(normal(0,1), class = "b", dpar="sigma"),  
  prior(normal(0,1), class = "b"),                    
  prior(student_t(3, 0, 2.5), class = "sd", lb = 0),          
  prior(lkj(2), class = "cor")                                 
)


## Weak priors [SELECTED] ------------------------------------------------------
#Slightly regularising, assume most effects  are <1SD of the response,
#rarely culminate in a >1.96SD change in the response (following the Gaussian distribution)
weakpriors <- c(
  prior(normal(0.998, 0.0884), class = "Intercept"), 
  prior(normal(log(0.0884), 0.5), class = "Intercept", dpar="sigma"),
  prior(normal(0,0.0884), class = "b"),   
  prior(normal(0,0.5), class = "b", dpar="sigma"), 
  prior(normal(0.1, 0.0884), class = "b", coef ="dayday_5"), #since we know day to have a very strong effect on mean size (allowing size to increase by 10%)              
  prior(exponential(10), class = "sd", lb = 0), #group level variation of around 0.1g            
  prior(lkj(2), class = "cor")                                   
)

## Moderate priors ------------------------------------------------------------
#Similar to weak priors, but assuming even smaller effect sizes
moderatepriors <- c(
  prior(normal(0.998, 0.04), class = "Intercept"),                 # mean bodymass ± SD,
  prior(normal(0,0.04), class = "b"),#Now our predictors are scaled, a one SD change in the predictor should not change the response by more than 0.2g
  prior(normal(log(0.04), 0.5), class = "Intercept", dpar="sigma"),
  prior(normal(0, 0.2), class = "b", dpar="sigma"),
  prior(normal(0.1, 0.04), class = "b", coef ="dayday_5"),
  prior(exponential(10), class = "sd", lb = 0),                # residual SD prior                          # group-level SD prior
  prior(lkj(2), class = "cor")                                    #correlation between random slope and random intercept (e.g do parents that produce larger offspring show a stronger effect of parental age on offspring size)
)


# ===========================================================================
# 5. PRIOR PREDICTIVE CHECKS-------------------------------------------------
# ===========================================================================

## 5.1. Prior-only model: diffuse -------------------------------------------------
diffuse_prior_model<-brm(
  bf(egg_length ~
       avg.age_scaled + 
       poly(delta_age_scaled,2)+
       mothers_bodymass_scaled +
       temperature+ 
       day + 
       (1+delta_age_scaled|female_id)+
       (1|eggID),
     sigma ~ delta_age_scaled + 
       temperature + day),
                         family=brms::lognormal,
                         data=eggdata,
                         warmup = 2500,
                         iter=10000,
                         #With specified priors added
                         prior = Diffusepriors,
                         sample_prior = "only",
                         cores = 4)
summary(diffuse_prior_model)
saveRDS(diffuse_prior_model , file = "scripts/model_outputs/Offspring Trait Models/egg length/diffusepriormodel.rda")
diffuse_prior_model<-readRDS(file = "scripts/model_outputs/Offspring Trait Models/egg length/diffusepriormodel.rda")


#setting the colour scheme for the plots
color_scheme_set("teal")

#Emprirical cumulative distribution function of observations and radnom draws 
diffuseprior_cumvdis<-pp_check(diffuse_prior_model, ndraws=100, type = "ecdf_overlay") + xlim(c(0,4.5)) + theme_classic()

#(...far too diffuse)

## 5.2. Prior-only model: weak prior -------------------------------------------------
weak_prior_model <-brm(
  bf(egg_length ~
       avg.age_scaled + 
       poly(delta_age_scaled,2)+
       mothers_bodymass_scaled +
       temperature+ 
       day + 
       (1+delta_age_scaled|female_id)+
       (1|eggID),
     sigma ~ delta_age_scaled + 
       temperature + day),
                       family=brms:: lognormal,
                       data=eggdata,
                       warmup = 2500,
                       iter=10000,
                       #With specified priors added
                       prior = weakpriors,
                       sample_prior = "only",
                       cores = 4)
summary(weak_prior_model)
saveRDS(weak_prior_model , file = "scripts/model_outputs/Offspring Trait Models/egg length/weakpriors.rda")
weak_prior_model<-readRDS(file = "scripts/model_outputs/Offspring Trait Models/egg length/weakpriors.rda")

#setting the colour scheme for the plots
color_scheme_set("teal")

#Emprirical cumulative distribution function of observations and radnom draws 
weakprior_cumvdis<-pp_check(weak_prior_model, ndraws=100, type = "ecdf_overlay")+xlim(c(0, 4.5)) +theme_classic()

#saving the posterior ecldf
ggsave(filename = "./bayesian_plots/model fit plots/egg length/weakprior_ecdf.png",
       plot = weakprior_cumvdis, 
       device = "png", 
       width = 230, 
       height = 250, 
       units = "mm")


## 5.3. Prior-only model: weak prior -------------------------------------------------
moderate_prior_model <-brm(
  bf(egg_length ~
       avg.age_scaled + 
       poly(delta_age_scaled,2)+
       mothers_bodymass_scaled +
       temperature+ 
       day + 
       (1+delta_age_scaled|female_id)+
       (1|eggID),
     sigma ~ delta_age_scaled + 
       temperature + day),
  family=brms:: lognormal,
                           data=eggdata,
                           warmup = 2500,
                           iter=10000,
                           #With specified priors added
                           prior = moderatepriors,
                           sample_prior = "only",
                           cores = 4)
summary(moderate_prior_model)
saveRDS(moderate_prior_model , file = "scripts/model_outputs/Offspring Trait Models/egg length/moderatepriors.rda")
moderate_prior_model<-readRDS(file = "scripts/model_outputs/Offspring Trait Models/egg length/moderatepriors.rda")

#Emprirical cumulative distribution function of observations and radnom draws 
moderateprior_cumvdis<-pp_check(moderate_prior_model, ndraws=100, type = "ecdf_overlay")+xlim(c(0,4.5))+theme_classic()

#this follows the observed data far too neatly...

#saving the posterior ecldf
ggsave(filename = "./bayesian_plots/model fit plots/egg length/moderateprior_ecdf.png",
       plot = moderateprior_cumvdis, 
       device = "png", 
       width = 320, 
       height = 310, 
       units = "mm")


# ===========================================================================
# 6. POSTERIOR MODELS---------------------------------------------------------
# ===========================================================================

## 6.1 Diffuse priors ---------------------------------------------------------
mod_diffusepriors<-brm(
  bf(egg_length ~
       avg.age_scaled + 
       poly(delta_age_scaled,2)+
       mothers_bodymass_scaled +
       temperature+ 
       day + 
       (1+delta_age_scaled|female_id)+
       (1|eggID),
     sigma ~ delta_age_scaled + 
       temperature + day),
  family=brms::lognormal,
  data=eggdata,
  warmup = 2500,
  iter=10000,
  #With specified priors added
  prior = Diffusepriors,
  control=list(adapt_delta=0.95),
  save_pars = save_pars(all = TRUE),
  core=4)

summary(mod_diffusepriors)
saveRDS(mod_diffusepriors, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod_diffusepriors.rda")
mod_diffusepriors<-readRDS(file = "scripts/model_outputs/Offspring Trait Models/egg length/mod_diffusepriors.rda")

#Changing the colour scheme to pink here
color_scheme_set("pink")

#posterior cumulative density
diffuseprior_ecdf <- pp_check(mod_diffusepriors, ndraws = 100,
                              type = "ecdf_overlay") +
  xlim(0, 4.5) + theme_classic()


## 6.2 Weak priors  [SELECTED MODEL] -----------------------------------------
mod_weakpriors<-brm(bf(egg_length ~
                               avg.age_scaled + 
                               poly(delta_age_scaled,2)+
                               mothers_bodymass_scaled +
                               temperature+ 
                               day + 
                               (1+delta_age_scaled|female_id)+
                               (1|eggID),
                             sigma ~ delta_age_scaled + 
                               temperature + day),
                          family=brms::lognormal,
                          data=eggdata,
                       prior = weakpriors,
                       warmup = 2500,
                       iter=10000,
                       control=list(adapt_delta=0.98),
                       save_pars = save_pars(all = TRUE),
                       core=4)
summary(mod_weakpriors)
saveRDS(mod_weakpriors, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod_weakpriors.rda")
mod_weakpriors<-readRDS(file = "scripts/model_outputs/Offspring Trait Models/egg length/mod_weakpriors.rda")
conditional_effects(mod_weakpriors, dpar = "sigma") #to visulise the quadratic slope

#posterior cumulative density
weakprior_ecdf <- pp_check(mod_weakpriors, ndraws = 100,
                           type = "ecdf_overlay") +
  xlim(0, 4.5) + theme_classic()

#6.3 moderate priors---------------------------------------------------------------

#Fitting the moderate priors to a random slope model########
mod_moderatepriors<-brm(bf(egg_length ~
                                avg.age_scaled + 
                                poly(delta_age_scaled,2)+
                                mothers_bodymass_scaled +
                                temperature+ 
                                day + 
                                (1+delta_age_scaled|female_id)+
                                (1|eggID),
                              sigma ~ delta_age_scaled + 
                                temperature + day),
                           family=brms::lognormal,
                           data=eggdata,
                           prior = moderatepriors,
                           warmup = 2500,
                           iter=10000,
                           control=list(adapt_delta=0.95),
                           core=4)
summary(mod_moderatepriors) 
saveRDS(mod_moderatepriors, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod_moderatepriors.rda")
mod_moderatepriors<-readRDS(file = "scripts/model_outputs/Offspring Trait Models/egg length/mod_moderatepriors.rda")

#moderate prior cumulative density
moderateprior_ecdf <- pp_check(mod_moderatepriors, ndraws = 100,
                               type = "ecdf_overlay") +
  xlim(0, 4.5) + theme_classic()


#6.4. default prior model---------------------------------
mod_defaultprior<- brm(bf(egg_length ~
                               avg.age_scaled + 
                               poly(delta_age_scaled,2)+
                               mothers_bodymass_scaled +
                               temperature+ 
                               day + 
                               (1+delta_age_scaled|female_id)+
                               (1|eggID),
                             sigma ~ delta_age_scaled + 
                               temperature + day),
                          family = brms:: lognormal,
                          data = eggdata,
                         warmup = 2500,
                         iter=10000,
                          control=list(adapt_delta=0.95),
                          cores = 4)
summary(mod_defaultprior)
saveRDS(mod_defaultprior , file = "scripts/model_outputs/Offspring Trait Models/egg length/mod_defaultprior.rda")
mod1.1_defaultprior<-readRDS("scripts/model_outputs/Offspring Trait Models/egg length/mod_defaultprior.rda")

#---------------------Does this prior help with model fit?---------------------------------------
Loo_prior_performance<-LOO(mod_defaultprior, 
                           mod_moderatepriors, 
                           mod_weakpriors, 
                           mod_diffusepriors)
saveRDS(Loo_prior_performance, file = "scripts/model_outputs/Offspring Trait Models/egg length/priorfitsummary.rda")

# ===========================================================================
# 8. PRIOR vs. POSTERIOR SENSITIVITY PLOTS
# ===========================================================================

## Combined prior–posterior ECDF panel ---------------------------------------
  priorpost_ecdf_panel <- ggarrange(
  diffuseprior_cumvdis, weakprior_cumvdis,  moderateprior_cumvdis,
  diffuseprior_ecdf,    weakprior_ecdf,     moderateprior_ecdf,
  nrow = 2, ncol = 3,
  labels = c("A", "B", "C", "D", "E", "F")
)

ggsave("./Figures/Plots/model fit plots/egg length/prior_vs._posterior.png",
       plot   = priorpost_ecdf_panel,
       device = "png",
       dpi    = 300,
       width  = 490, height = 340, units = "mm")


# ===========================================================================
# 9. HYPOTHESIS TESTING: INTERACTION MODELS
# ===========================================================================

#Interactions in the location component--------------------------------------

## 9.1. Three-way interaction: delta age × temperature × incubation day-------
mod7<-brm(bf(egg_length ~avg.age_scaled + 
                              delta_age_scaled+
                              I(delta_age_scaled^2)+ #cant use orthogonal polynomials here as the interaction isnt as clean
                              mothers_bodymass_scaled +
                              temperature+ 
                              day + 
                              day*temperature*delta_age_scaled+
                              (1+delta_age_scaled|female_id)+
                              (1|eggID),
                            sigma ~ delta_age_scaled + 
                              temperature + day),
                         family=brms::lognormal,
                         data=eggdata,
                         prior = weakpriors,
                         warmup = 2500,
                         iter=10000,
                         control=list(adapt_delta=0.98),
                         save_pars = save_pars(all = TRUE),
                         core=4)
  summary(mod7)
  saveRDS(mod7, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod7.rda")
  mod7<-readRDS("scripts/model_outputs/Offspring Trait Models/egg length/mod7.rda")
  
#Two way interactions: delta age x temperature and delta age^2 *temperature
mod8<-brm(bf(egg_length ~avg.age_scaled + 
                   delta_age_scaled+
                   I(delta_age_scaled^2)+ #cant use orthogonal polynomials here as the interaction isnt as clean
                   mothers_bodymass_scaled +
                   temperature+ 
                   day + 
                   day*temperature*delta_age_scaled+
                   day*temperature*I(delta_age_scaled^2)+
                  (1+delta_age_scaled|female_id)+
                  (1|eggID),
                 sigma ~ delta_age_scaled + 
                   temperature + day),
              family=brms::lognormal,
              data=eggdata,
              prior = weakpriors,
              warmup = 2500,
              iter=10000,
              control=list(adapt_delta=0.98),
              save_pars = save_pars(all = TRUE),
              core=4)
  summary(mod8)
  saveRDS(mod8, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod8.rda")
  mod8<-readRDS("scripts/model_outputs/Offspring Trait Models/egg length/mod8.rda")
  


## 9.2 Two-way interaction: delta age × temperature------------------
mod9<-brm(bf(egg_length ~
                 avg.age_scaled + 
                 delta_age_scaled+
                 I(delta_age_scaled^2)+
                 mothers_bodymass_scaled +
                 temperature+ 
                 day + 
                 temperature*delta_age_scaled+
                 (1+delta_age_scaled|female_id)+
                 (1|eggID),
               sigma ~ delta_age_scaled + 
                 temperature + day),
            family=brms::lognormal,
            data=eggdata,
            prior = weakpriors,
            warmup = 2500,
            iter=10000,
            control=list(adapt_delta=0.98),
            save_pars = save_pars(all = TRUE),
            core=4)
summary(mod9)
saveRDS(mod9, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod9.rda")
mod9<-readRDS("scripts/model_outputs/Offspring Trait Models/egg length/mod9.rda")

#Allowing quadratic term to vary with temperature
mod10<-brm(bf(egg_length ~
                 avg.age_scaled + 
                 delta_age_scaled+
                 I(delta_age_scaled^2)+
                 mothers_bodymass_scaled +
                 temperature+ 
                 day + 
                 temperature*delta_age_scaled+
                 temperature*I(delta_age_scaled^2)+
                 (1+delta_age_scaled|female_id)+
                 (1|eggID),
               sigma ~ delta_age_scaled + 
                 temperature + day),
            family=brms::lognormal,
            data=eggdata,
            prior = weakpriors,
            warmup = 2500,
            iter=10000,
            control=list(adapt_delta=0.98),
            save_pars = save_pars(all = TRUE),
            core=4)
summary(mod10)
saveRDS(mod10, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod10.rda")
mod10<-readRDS("scripts/model_outputs/Offspring Trait Models/egg length/mod10.rda")


## 9.3 Two-way interaction: delta age × day------------------
mod11<-brm(bf(egg_length ~
                 avg.age_scaled + 
                 delta_age_scaled+
                 I(delta_age_scaled^2)+
                 mothers_bodymass_scaled +
                 temperature+ 
                 day + 
                 day*delta_age_scaled+
                 (1+ delta_age_scaled|female_id)+
                 (1|eggID),
               sigma ~ delta_age_scaled + 
                 temperature + day),
            family=brms::lognormal,
            data=eggdata,
            prior = weakpriors,
            warmup = 2500,
            iter=10000,
            control=list(adapt_delta=0.98),
            save_pars = save_pars(all = TRUE),
            core=4)
summary(mod11)
saveRDS(mod11, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod11.rda")
mod11<-readRDS("scripts/model_outputs/Offspring Trait Models/egg length/mod11.rda")

#Quadratic and linear age slope involved in the interaction
mod12<-brm(bf(egg_length ~
                 avg.age_scaled + 
                 delta_age_scaled+
                 I(delta_age_scaled^2)+
                 mothers_bodymass_scaled +
                 temperature+ 
                 day + 
                 day*delta_age_scaled+
                 day*I(delta_age_scaled^2)+
                 (1+ delta_age_scaled|female_id)+
                 (1|eggID),
               sigma ~ delta_age_scaled + 
                 temperature + day),
            family=brms::lognormal,
            data=eggdata,
            prior = weakpriors,
            warmup = 2500,
            iter=10000,
            control=list(adapt_delta=0.98),
            save_pars = save_pars(all = TRUE),
            core=4)
summary(mod12)
saveRDS(mod12, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod12.rda")
mod12<-readRDS("scripts/model_outputs/Offspring Trait Models/egg length/mod12.rda")


#Scale component interactions----------------------------------------------------
#Selecting model 6 with no location componnet interactions for the model structure

## 9.2 Two-way interaction: delta age × temperature------------------------------
mod13<-brm(bf(egg_length ~
                 avg.age_scaled + 
                 delta_age_scaled+
                 I(delta_age_scaled^2)+
                 mothers_bodymass_scaled +
                 temperature+ 
                 day + 
                 (1+delta_age_scaled|female_id)+
                 (1|eggID),
               sigma ~ delta_age_scaled + 
                 temperature + day + 
                 temperature*delta_age_scaled),
            family=brms::lognormal,
            data=eggdata,
            prior = weakpriors,
            warmup = 2500,
            iter=10000,
            control=list(adapt_delta=0.98),
            save_pars = save_pars(all = TRUE),
            core=4)
summary(mod13)
saveRDS(mod13, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod13.rda") 
mod13<-readRDS("scripts/model_outputs/Offspring Trait Models/egg length/mod13.rda")

#Model 14 --> interaction between age and day
mod14<-brm(bf(egg_length ~
               avg.age_scaled + 
               delta_age_scaled+
               I(delta_age_scaled^2)+
               mothers_bodymass_scaled +
               temperature+ 
               day + 
               (1+ delta_age_scaled|female_id)+
               (1|eggID),
             sigma ~ delta_age_scaled + 
               temperature + day+
               delta_age_scaled*day),
          family=brms::lognormal,
          data=eggdata,
          prior = weakpriors,
          warmup = 2500,
          iter=10000,
          control=list(adapt_delta=0.98),
          save_pars = save_pars(all = TRUE),
          core=4)
summary(mod14)
saveRDS(mod14, file = "scripts/model_outputs/Offspring Trait Models/egg length/mod14.rda")
mod14<-readRDS("scripts/model_outputs/Offspring Trait Models/egg length/mod14.rda")


# ===========================================================================
# 11. MODEL SELECTION---------------------------------------------------------
# ===========================================================================

#Subsampling before running LOO comparisons, narrowing down the posterior distributions to 4000 from 10000
thin_loo <- function(fit, target = 4000, seed = 1) {
  ll <- log_lik(fit)
  n_draws <- nrow(ll)
  
  if (n_draws > target) {
    keep <- round(seq(1, n_draws, length.out = target))
    ll <- ll[keep, ]
  }
  
  loo(ll, save_psis = TRUE)   
}

#Loctaiopn component models
models <- list(
  mod_weakpriors,
  mod7,
  mod8,
  mod9,
  mod10,
  mod11,
  mod12
)

loo_list_location <- lapply(models, thin_loo, target = 4000)
loo_hypothesis_models_location <- loo_compare(loo_list_location)
loo_hypothesis_models

#scale component models
models_scale <- list(
  mod_weakpriors,
  mod13,
  mod14
)
loo_list_scale<- lapply(models_scale, thin_loo, target = 4000)
loo_hypothesis_models_scale<- loo_compare(loo_list_scale)

#best-fitting model is model 14: no interactions in the location component, two-way interaction between day and age in the scale component

#Plotting model diagnostics from the best-fitting model

# ===========================================================================
# 7. SELECTED MODEL DIAGNOSTICS  (From the best-fitting model: model with interactions in the scale component)
# ===========================================================================

## LOO-CV --------------------------------------------------------------------
loo_mod14 <- thin_loo(mod14, target = 4000)
plot(loo_mod14)
psis_mod14 <- loo_mod14$psis_object
psis_weights <- weights(psis_mod14)


#Posterior simiulated and empirical (observed) means--------------------------
weakprior_mean     <- ppc_stat(yrep = posterior_predict(mod14),
                               y    = eggdata$egg_length,
                               stat = "mean") + theme_classic()+
  labs(x = "Mean (Egg length (mm))", y = "Number of posterior draws")

#posterior simulated and empirircal standard deviation------------------------
weakprior_sd    <- ppc_stat(yrep = posterior_predict(mod14),
                            y    = eggdata$egg_length,
                            stat = "sd") + theme_classic()+
  labs(x = "SD (Egg length (mm))", y = "Number of posterior draws")

#posterior cumulative density-------------------------------------------------
weakprior_ecdf     <- pp_check(mod14, ndraws = 100,
                               type = "ecdf_overlay") +
  xlim(1.5, 4) + theme_classic()

#posterior probability density------------------------------------------------
weakprior_pdf      <- pp_check(mod14, ndraws = 100) +
  xlim(1.5, 4) + theme_classic()+
  labs(x = "Egg length (mm)", y = "Probability density")

#posterior LOO Q-Q plot
weakprior_loo_qq   <- pp_check(mod14, type = "loo_pit_qq",
                               ndraws = 100) + theme_classic()
#LOO-PIT values fall neatly along the diagonal line (i.e. expected uniform distribution)

#LOO uniformity plot
weakprior_loo_unif <- pp_check(mod14, type = "loo_pit_overlay",
                               ndraws = 100) + theme_classic()

#Posterior predictive interval (ppd) check

#posterior predictive check plot
ppd <- posterior_predict(mod14, draws=200)

#Plot: 
ppdplot<-ppd %>%
  ppc_intervals(y = eggdata$egg_length, yrep = ., x = eggdata$delta_age, prob = 0.5) +
  theme_classic()+
  labs(x = "Δage (weeks)", y = "Egg length (mm)")


#LOO predictive interval plots
weakprior_intervals <- ppc_loo_intervals(
  y    = eggdata$egg_length,
  yrep = posterior_predict(mod14, ndraws = 4000),
  psis_mod14
) + theme_classic()+
  labs(y = "Egg length (mm)")


#checking for any multicollinearity in the best-fitting model
mcmcpairs_bestfittingmodel<-mcmc_pairs(mod14, 
                      pars = variables(mod14)[3:14],
                      off_diag_fun = "hex") #checking for multicollinearity between posterior fixed effect estimates
#saving plot()
ggsave("./Figures/plots/model fit plots/egg length/multicollinearity.png",
       plot   = mcmcpairs_bestfittingmodel,
       device = "png",
       width  = 800, height = 800, units = "mm")


## Combined fit plot ---------------------------------------------------------
fit_plots <- ggarrange(
  weakprior_mean, weakprior_sd ,     weakprior_pdf,
  weakprior_loo_qq, ppdplot, weakprior_intervals, 
  nrow = 2, ncol = 3,
  labels = c("A", "B", "C", "D", "E", "F")
)

ggsave("./Figures/plots/model fit plots/egg length/selectedmodelfit.png",
       plot   = fit_plots,
       device = "png",
       width  = 300, height = 200, units = "mm")



#Post-hoc derived components: finding the peak age and egg length at the peak age---------------

#The full posterior draws---------------------------------------
posts_draws_df<-as_draws_df(mod14)

#Values
peakage_components<-data.frame(
  intercept25 = posts_draws_df$b_Intercept,
  intercept28 = posts_draws_df$b_temperature28 + posts_draws_df$b_Intercept,
  intercep30.5 = posts_draws_df$b_temperature30.5 + posts_draws_df$b_Intercept,
  intercept_d5 = posts_draws_df$b_dayday_5 + posts_draws_df$b_Intercept,
  intercept_d5_28 = posts_draws_df$b_dayday_5 + posts_draws_df$b_Intercept+ posts_draws_df$b_temperature28,
  intercept_d5_30.5 = posts_draws_df$b_dayday_5 + posts_draws_df$b_Intercept+ posts_draws_df$b_temperature30.5,
  delta_age = posts_draws_df$b_delta_age_scaled,
  quadratic = posts_draws_df$b_Idelta_age_scaledE2
) %>% 
  mutate(interceptd0 = rowMeans(pick(intercept25, intercept28, intercep30.5))) %>% 
  mutate(interceptd5 = rowMeans(pick(intercept_d5, intercept_d5_28, intercept_d5_30.5))) %>% 
  mutate(peak_performance_d0= exp(interceptd0 - (delta_age^2)/4*quadratic)) %>% 
  mutate(peak_performance_d5 = exp(interceptd5- (delta_age^2)/4*quadratic))


#Creating a function to estimate the peak age
peak_age <- function(B1, B2) {
  (-B1 / (2*B2)) * 2.543817
}

#estimating the peak age based on the two age terms from the best-fitting model
peak_age_draws <- peak_age(
  posts_draws_df$b_delta_age_scaled,
  posts_draws_df$b_Idelta_age_scaledE2
)

mean(peak_age_draws)
quantile(peak_age_draws, 0.025)
quantile(peak_age_draws, 0.975)

#Applying function across posterior draws
n_draws <- nrow(posts_draws_df)

#calculates posterior draws per row --> estimates peak age and peak performance 
peak_age_drws2 <- lapply(seq_len(n_draws), function(i) {
  B1 <- posts_draws_df$b_delta_age_scaled[i]
  B2 <- posts_draws_df$b_Idelta_age_scaledE2[i]
  interceptd0<-posts_draws_df$b_Intercept[i]
  interceptd5_coefficient<-posts_draws_df$b_dayday_5[i]
  
  peak_age <- (-B1 / (2 * B2) * 2.543817)
  peak_performance_day0 <- exp(interceptd0 - (B1^2)/(4 * B2))
  peak_performance_d5 <- exp((interceptd0 + interceptd5_coefficient) - (B1^2)/(4 * B2))
  
  list(
  peak_age,
  peak_performance_day0,
  peak_performance_d5)
})

#naming the elements of the list
peak_age_drws2 <- lapply(peak_age_drws2, function(x) {
  names(x) <- c("peak_age", "peak_performance_day0", "peak_performance_d5")
  return(x)
})
  
peak_age_df <-as.data.frame(do.call(rbind, peak_age_drws2))

median(as.numeric(peak_age_df$peak_performance_day0))
median(as.numeric(peak_age_df$peak_age))

#----------------------------------------------------------------------------------
#Calculating the post-hoc estimated size of the eggs at the early, middle, and peak ages-------------
#------------------------------------------------------------------------
pairwise_age  <- emmeans(mod14, ~delta_age_scaled|day, tran = "log", type = "response",
                         at = list(delta_age_scaled = c(-1.96,0.43, 1.96))) #argument tran gets rid of the additional link function
sd_life<-sd(eggdata$egg_length)

#First getting rid of the link transformation
emm_life_exp <- summary(pairwise_age)

#Then standardising by SD
emm_life_scaled <- emm_life_exp %>%
  mutate(emmean_sd = response/ sd_life,
         lower_sd = lower.HPD / sd_life,
         upper_sd = upper.HPD / sd_life)

#Calculating the SMD
#for day 0 (between peak and old aged mothers)
SMD <- with(emm_life_scaled, {
  emmean_sd[3] - emmean_sd[2]#SMD
})
SMD_lower <- with(emm_life_scaled, {
  lower_sd[3] - upper_sd[2]#lower bound of SMD
})
SMD_upper <- with(emm_life_scaled, {
  upper_sd[3] - lower_sd[2] # upper bound of SMD
})

#Combing day 0 egg lengths into one data frame
egglength_SMD_d0<-data.frame(
  SMD = SMD,
  SMD_lower = SMD_lower,
  SMD_upper = SMD_upper
)


#for day 5 (between peak and old aged mothers)
SMD2 <- with(emm_life_scaled, {
  emmean_sd[6] - emmean_sd[5]              # SMD
})
SMD_lower2 <- with(emm_life_scaled, {
  lower_sd[6] - upper_sd[5]                # lower bound of SMD
})
SMD_upper2 <- with(emm_life_scaled, {
  upper_sd[6] - lower_sd[5]                # upper bound of SMD
})

# Combining into one data frame
egglength_SMD_d5<-data.frame(
  SMD = SMD2,
  SMD_lower = SMD_lower2,
  SMD_upper = SMD_upper2
)

#Saving for use in combined forest plot of all traits

#day 0 effect size
saveRDS(egglength_SMD_d0, 
        file = "scripts/model_outputs/Offspring Trait Models/egglength_SMD_d0_SMD")

saveRDS(egglength_SMD_d5, 
        file = "scripts/model_outputs/Offspring Trait Models/egglength_SMD_d5_SMD")
#These are necessary for the forest plot (i.e., figure 3 in the main manuscript)


# ===========================================================================
# 12. POSTERIOR DISTRIBUTION PLOT-------------------------------------------
#this is for visulaiisng the range of posterior estimates foer each fixed effect parameter
#plots for these are shown in the supplementary materials
# ===========================================================================
  post1 <- as_draws_df(mod14) #no interactions in location component
  post2<-as_draws_df(mod10) # the temp x delta age interactions
  post3<-as_draws_df(mod12) # the incubation day x delta age interactions


#Temperature effects on the conditional slopes
slope_int_values<-data.frame(
  slope_int_25 = post2$b_delta_age_scaled,
  slope_int_28 = post2$b_delta_age_scaled + post2$`b_delta_age_scaled:temperature28`,
  slope_int_30.5 = post2$b_delta_age_scaled + post2$`b_delta_age_scaled:temperature30.5`,
  slope2_int_25 = post2$b_Idelta_age_scaledE2,
  slope2_int_28 = post2$b_Idelta_age_scaledE2 + post2$`b_Idelta_age_scaledE2:temperature28`,
  slope2_int_30.5 = post2$b_Idelta_age_scaledE2 + post2$`b_Idelta_age_scaledE2:temperature30.5`
  )

#day specific effects on the conditional age slopes
slope_int_values_sex<-data.frame(
  slope_int_day0 = post3$b_delta_age_scaled,
  slope_int_day5 = post3$b_delta_age_scaled + post3$`b_delta_age_scaled:dayday_5`,
  slope2_int_day0 = post3$b_Idelta_age_scaledE2,
  slope2_int_day5 = post3$b_Idelta_age_scaledE2 + post3$`b_Idelta_age_scaledE2:dayday_5`
  )

#Interaction on the scale component
slope_int_values_sigma<-data.frame(
  sigma_int_day0 = post1$b_sigma_delta_age_scaled,
  sigma_int_day5 = post1$b_sigma_delta_age_scaled+ post1$`b_sigma_delta_age_scaled:dayday_5`
)



## Extract posterior draws ---------------------------------------------------
posterior_df_mod1.1_meaneffects <-
  data.frame(
    "μ: Parents' Δage"              = post1$b_delta_age_scaled,
    "μ: Parents' Δage²"            = post1$b_Idelta_age_scaledE2,
    "μ: Parents' average age"       = post1$b_avg.age_scaled,
    "μ: Parent Temperature (28.0°C)"       = post1$b_temperature28,
    "μ: Parent Temperature (30.5°C)"       = post1$b_temperature30.5,
    "μ: Incubation Day (day 5)"       = post1$b_dayday_5,
    "μ: Δage × Temperature (25.5°C)"            = slope_int_values$slope_int_25,
    "μ: Δage × Temperature (28.0°C)"            = slope_int_values$slope_int_28,
    "μ: Δage × Temperature (30.5°C)"            = slope_int_values$slope_int_30.5,
    "μ: Δage² × Temperature (25.5°C)"             = slope_int_values$slope2_int_25,
    "μ: Δage² × Temperature (28.0°C)"            = slope_int_values$slope2_int_28,
    "μ: Δage² × Temperature (30.5°C)"              = slope_int_values$slope2_int_30.5,
    "μ: Δage × Incubation Day (day 0)"            = slope_int_values_sex$slope_int_day0,
    "μ: Δage × Incubation Day (day 5)"            = slope_int_values_sex$slope_int_day5,
    "μ: Δage² × Incubation Day (day 0)"           = slope_int_values_sex$slope2_int_day0,
    "μ: Δage² × Incubation Day (day 5)"           = slope_int_values_sex$slope2_int_day5,
    check.names = FALSE
  ) %>%
  pivot_longer(everything(),
               names_to  = "parameter",
               values_to = "value") %>%
  mutate(parameter = factor(parameter, levels = c(
    "μ: Parents' Δage",
    "μ: Parents' Δage²",
    "μ: Parents' average age",
    "μ: Parent Temperature (28.0°C)",
    "μ: Parent Temperature (30.5°C)",
    "μ: Incubation Day (day 5)",
    "μ: Δage × Temperature (25.5°C)",
    "μ: Δage × Temperature (28.0°C)",
    "μ: Δage × Temperature (30.5°C)",
    "μ: Δage² × Temperature (25.5°C)",
    "μ: Δage² × Temperature (28.0°C)", 
    "μ: Δage² × Temperature (30.5°C)", 
    "μ: Δage × Incubation Day (day 0)",
    "μ: Δage × Incubation Day (day 5)",
    "μ: Δage² × Incubation Day (day 0)",
    "μ: Δage² × Incubation Day (day 5)"
  )))


#sigma effects (not good having them all in one plot)
posterior_df_mod1.1_sigmaeffects <-
  data.frame( "σ: Temperature (28.0°C)"       = post1$b_sigma_temperature28,
             "σ: Temperature (30.5°C)"       = post1$b_sigma_temperature30.5,
             "σ: Incubation day (day 5)"  = post1$b_sigma_dayday_5,
             "σ: Δage × day 0"            = slope_int_values_sigma$sigma_int_day0,
             "σ: Δage × day 5"            =  slope_int_values_sigma$sigma_int_day5,
             check.names = FALSE
  ) %>%
  pivot_longer(everything(),
               names_to  = "parameter",
               values_to = "value") %>%
  mutate(parameter = factor(parameter, levels = c(         
    "σ: Temperature (28.0°C)",      
    "σ: Temperature (30.5°C)",     
    "σ: Incubation day (day 5)",
    "σ: Δage × day 0",          
    "σ: Δage × day 5"
  )))

ROPEREGION<-sd(eggdata$egg_length)*0.1

## Halfeye posterior plot ----------------------------------------------------
posterior_plot_egglength <- ggplot(
  posterior_df_mod1.1_meaneffects,
  aes(x = value, y = parameter, fill = parameter)
) +
  annotate("rect",
           xmin = -0.01, xmax = 0.01,
           ymin = -Inf, ymax = Inf,
           alpha = 0.08, fill = "grey20")+
  stat_halfeye(
    scale         = 0.8,
    adjust        = 1,
    justification = -0.1,
    .width        = 0.95,
    slab_colour   = "grey85",
    slab_linewidth = 4,
    slab_alpha    = 0.8,
    linewidth     = 10,
    point_size    = 15,
    point_colour  = "white",
    shape         = 21,
    stroke        = 1.5
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey21") +
  scale_fill_manual(values = c("#4A6479", "#1D6479", "#A9BAC2", "#5f9289", "#e653a1",
                               "#f16122",  '#2f4b7c', 'orange2', "#8B475D", 
                               '#1a4b5e', 'orange4', "#8B477f","#d2e9f5", "#9b7fc7",
                               "#a2e9f5", "#7b7fc7"))+
  xlim(c(-0.05,0.18))+
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 30),
    axis.text  = element_text(size = 30)
  ) +
  labs(x = "Fixed-effect posterior estimates\n(on μ = mean egg length (log-mm))",
       y = NULL)

ggsave("./Figures/plots/posterior plots/egg length/001_fixedeffects_location.png",
       plot   = posterior_plot_egglength,
       device = "png",
       width  = 580, height = 600, units = "mm")


#sigma plots-------------------------------
posterior_plot_egglength_sigma <- ggplot(
  posterior_df_mod1.1_sigmaeffects,
  aes(x = value, y = parameter, fill = parameter)
) +
  stat_halfeye(
    scale         = 0.8,
    adjust        = 1,
    justification = -0.1,
    .width        = 0.95,
    slab_colour   = "grey85",
    slab_linewidth = 4,
    slab_alpha    = 0.8,
    linewidth     = 10,
    point_size    = 15,
    point_colour  = "white",
    shape         = 21,
    stroke        = 1.5
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey21") +
  scale_fill_manual(values = c("#739C78","#9C7397","#382C2C", "#8C2F4B","#C7286B"))+
  xlim(c(-0.2,0.4))+
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 30),
    axis.text  = element_text(size = 30)
  ) +
  labs(x = "Fixed-effect posterior estimates\n(on σ = lognormal residual SD, log scale)",
       y = NULL)

#combining the two plots into one
posterior_panel<-ggarrange(
  posterior_plot_egglength_sigma,
  posterior_plot_egglength,
  label.x = c(0.05, 0.05),
  label.y = c(1.01, 1.01),
  ncol = 1,
  nrow = 2,
  labels = c("σ submodel", "μ submodel"),
  font.label = list(size = 50, face = "bold"),
  align = "hv"
)

ggsave("./Figures/plots/posterior plots/egg length/002_posteriors_allfixedeffects.png",
       plot   = posterior_panel,
       device = "png",
       width  = 580, height = 700, units = "mm")


#===================================================
# 13. MODEL PREDICTIONS AND RESULTS PLOTS-------------------------------------
# ===========================================================================

## 13.1 Prediction grids: within- and between-individual age effects ---------

# Within-individual: vary delta.age, hold avg_age constant
df_predict_within<-expand.grid(
  avg.age_scaled=mean(eggdata$avg.age_scaled),
  delta_age_scaled=seq(min(eggdata$delta_age_scaled), max(eggdata$delta_age_scaled), length = 100),
  temperature =unique(eggdata$temperature),
  day = unique(eggdata$day),
  mothers_bodymass_scaled = mean (eggdata$mothers_bodymass_scaled),
  PairID=unique(eggdata$female_id[1]))


#calculating model predictions and extracting standard errors
pred_within <- fitted(mod14, df_predict_within, re_formula=NA)
pred_within<-as.data.frame(pred_within)
df_predict_within$prediction <- pred_within$Estimate
df_predict_within$lower <- pred_within$Q2.5
df_predict_within$upper<-pred_within$Q97.5

# Calculate mean predictions and SE for plotting
newdat <- df_predict_within %>%
  group_by(delta_age_scaled, day) %>%
  summarise(
    mean = mean(prediction),
    lower= mean(lower),
    upper=mean(upper)) %>% 
  ungroup() %>% 
  mutate(delta_age = delta_age_scaled*2.543817)#converts standardised scale back to weeks (mean-centred)


# 13.2. Between-individual: vary avg_age, hold delta.age constant
# Within-individual: vary delta.age, hold avg_age constant
df_predict_between<-expand.grid(
  avg.age_scaled=unique(eggdata$avg.age_scaled),
  delta_age_scaled=mean(eggdata$delta_age_scaled),
  temperature =unique(eggdata$temperature),
  day = unique(eggdata$day),
  mothers_bodymass_scaled = mean (eggdata$mothers_bodymass_scaled),
  PairID=unique(eggdata$female_id[1]))

#calculating model predictions and extracting standard errors
pred_between <- fitted(mod14, df_predict_between, re_formula=NA)
pred_between<-as.data.frame(pred_between)
df_predict_between$prediction <- pred_between$Estimate
df_predict_between$lower <- pred_between$Q2.5
df_predict_between$upper<-pred_between$Q97.5

# generating average age-slopes
avg.age_slopes<- df_predict_between %>%
  group_by(avg.age_scaled, day) %>% 
  summarise(prediction= mean(prediction),
            lower= mean(lower),
            upper=mean(upper)) %>% 
  mutate(
    avg.age2 = avg.age_scaled* sd(eggdata$avg.age) + mean(eggdata$avg.age),
    avg_timepoint_centered = avg.age2 -  4.654175 #the mean avg age
  )
## 13.3 Raw within-individual means (for overlaying on plot) ----------------
breaks <- seq(-4.5, 4.5, by = 1)  # creates bins and calculates mean for each bin
labels <- -4:4  # label bins with week numbers

data1<- eggdata %>%
  mutate(delta_age_bin = cut(delta_age, breaks = breaks, labels = labels))

#Raw delta age means
raw_deltaage <- data1%>%
  select(-delta_age) %>%        
  filter(!is.na(delta_age_bin)) %>% 
  rename(delta_age = delta_age_bin) %>% 
  mutate(delta_age = as.numeric(as.character(delta_age))) %>%  # convert factor to numeric
  group_by(delta_age, day) %>%
  summarise(
    n = sum(!is.na(egg_length)),                       # number of non-missing observations
    mean_dev = mean(egg_length, na.rm = TRUE),        # group mean
    se_dev = ifelse(n > 1, sd(egg_length, na.rm = TRUE)/sqrt(n), NA_real_), # SE only if n>1
    .groups = "drop"
  )

## 13.4 Main parental age effect plot ----------------------------------------
egg_plot <- ggplot(data = eggdata,
                           aes(x = delta_age, 
                               y = egg_length,
                               colour=temperature)) +
  geom_point(position = position_jitter(width = 0.2, height=0.1),
             shape=21,
             size=6,
             stroke=1.8,
             alpha = 0.7,
             colour="white",
             fill= "grey")+
  geom_line(data = newdat,
            aes(x =delta_age, 
                y = mean,
                linetype = "Δage",
                fill = "Δage",
                colour = "Δage"),
            linewidth=4) +
  geom_ribbon(data = newdat, 
              aes(y=NULL, 
                  ymin = lower, 
                  ymax = upper,
                  fill = "Δage",
                  colour="Δage"),
              alpha = 0.1,
              linewidth =2,
              show.legend = FALSE) +
  geom_line(data=avg.age_slopes,
            aes(x= avg_timepoint_centered,
                y=prediction,
                linetype = "a̅g̅e̅",
                fill = "a̅g̅e̅",
                colour = "a̅g̅e̅"),
            linewidth=4)+
  geom_ribbon(data = avg.age_slopes, 
              aes(x= avg_timepoint_centered,
                  y=NULL, 
                  ymin = lower, 
                  ymax = upper,
                  fill = "a̅g̅e̅",
                  colour="a̅g̅e̅"),
              alpha = 0.1,
              linewidth =2,
              show.legend = FALSE)+
  geom_linerange(data = raw_deltaage,
                 aes(y=mean_dev,
                     ymin = mean_dev-se_dev,
                     ymax = mean_dev+se_dev,
                     colour="Δage"),
                 linewidth = 3,
                 show.legend = FALSE)+
  geom_point(data = raw_deltaage,
             aes(x = delta_age,
                 y = mean_dev,
                 fill="Δage"),
             shape=21, 
             stroke=1.8,
             size= 18,
             alpha=1,
             colour="white",
             show.legend = FALSE)+
  theme_classic() + 
  theme(
    legend.position    = "top",
    legend.box         = "horizontal",
    legend.title       = element_text(size = 60),
    legend.text        = element_text(size = 60),
    axis.title         = element_text(size = 60),
    axis.text          = element_text(size = 60),
    strip.text         = element_text(size = 60),
    panel.background   = element_rect(fill = "transparent", colour = NA),
    plot.background    = element_rect(fill = "transparent", colour = NA),
    legend.background  = element_rect(fill = "transparent", colour = NA)
  )+
  facet_wrap(~ day, 
             labeller = labeller(day = c(
               "day_0" = "Day 0",
               "day_5" = "Day 5")),
             ncol = 2) + 
  scale_x_continuous(breaks=c(-4, -3, -2, -1, 0, 1,2,3, 4)) +
  scale_fill_manual(name = "Maternal age effect",
                    values = c("Δage" = "#4A6479", 
                               "a̅g̅e̅" = "#E8A33D"))+
  scale_linetype_manual(name = "Maternal age effect",
                        values = c("Δage" = "solid",
                                   "a̅g̅e̅" = "dashed"))+
  scale_colour_manual(name = "Maternal age effect",
                      values = c("Δage" = "#4A6479", 
                                 "a̅g̅e̅" = "#E8A33D"))+
  guides(linetype = guide_legend(order = 1,title.position = "top",title.hjust = 0.5,
                                 override.aes = list(size = 15)),
         fill = guide_legend(order = 1, title.position = "top",title.hjust = 0.5),
         colour = guide_legend(order = 1,title.position = "top",title.hjust = 0.5)) +
  theme(
    legend.position = "top", 
    legend.box = "horizontal"
  ) +
  labs(x = bquote("Mother's adult age" ~bold ("(weeks; mean-centred)")), y = bquote("Egg length" ~bold ("(mm)")))

# to save plot
ggsave(filename = "./Figures/plots/egg length/001_posterior_mean_estimates.png",
       plot = egg_plot,
       bg="transparent",
       device = "png", 
       width = 480, 
       height = 700, 
       units = "mm")



## 13.4 Cumulative incidence function for F1 development time -----------------

lognormal_incidence <- function(mu, sigma, time) {
  plnorm(time, meanlog=mu, sdlog=sigma)
}

lognormal_pdf <- function(mu, sigma, time) {
  dlnorm(time, meanlog=mu, sdlog=sigma)
} #Calculates the probability density function based on the models mu and sigma parameters


#Proxy data
newdat <- expand.grid(
  avg.age_scaled = mean(eggdata$avg.age_scaled),                         
  delta_age_scaled = c(-1.02, 0, 1.6), 
  temperature = unique(eggdata$temperature), 
  day = unique(eggdata$day),
   mothers_bodymass_scaled= mean(eggdata$mothers_bodymass_scaled),
  female_id= unique(eggdata$female_id)[1]
)

# Create a sequence over which to evaluate
length_seq <- seq(min(eggdata$egg_length), 
               max(eggdata$egg_length, na.rm=TRUE), 
               length.out = 250)

#Creating the incidendce curve for F1 devtime
proportional_posterior <- mod14%>% 
  linpred_draws(
    newdat,
    value = "mu",
    allow_new_levels = TRUE, 
    transform = TRUE,
    re_formula = NA,  # population-level predictions
    dpar = "sigma",
    ndraws = 3000, 
    seed = 123
  ) 

#calculating S across posterior draws
posterior_draws<-proportional_posterior%>% 
  ungroup() %>%
  crossing(x = length_seq) %>%   
  mutate(Fx = lognormal_pdf(mu, sigma, x)) %>% 
  group_by(x, .draw, delta_age_scaled, day) %>% 
  summarise(Fx=median(Fx),.groups = "drop")



#Incidence function---------------------------------------------------
summary_probability<- posterior_draws%>%
  group_by(x, delta_age_scaled, day) %>%
  summarise(
    median = median(Fx),  
    lower  = quantile(Fx, 0.025),
    upper  = quantile(Fx, 0.975),
    .groups = "drop"
  )

#converting delta.age to a categorical variable for plotting
summary_probability<- summary_probability%>%
  mutate(timepoint= case_when(
    delta_age_scaled %in% -1.02 ~ "Early-Aged",
    delta_age_scaled %in% 0 ~ "Middle-Aged",
    delta_age_scaled %in% 1.6 ~ "Late-Aged"
  ))

summary_probability$timepoint<-factor(summary_probability$timepoint, 
                                    levels = c("Early-Aged", "Middle-Aged", "Late-Aged"))


#Getting the median development times
median_length_draws<- mod14%>% 
  linpred_draws(
    newdat,
    value = "mu",
    allow_new_levels=TRUE,
    transform = TRUE,
    re_formula=NA,#population level predictions
    dpar = "sigma",
    ndraws = 5000, 
    seed = 123
  ) %>% 
  ungroup() %>%
  group_by(.draw, delta_age_scaled, day) %>% 
  summarise(median_length= exp(median(mu))) %>% 
  group_by(delta_age_scaled, day) %>% 
  median_hdi(median_length)

#converting delta.age
median_length<- median_length_draws%>%
  mutate(timepoint= case_when(
    delta_age_scaled %in% -1.02 ~ "Early-Aged",
    delta_age_scaled %in% 0 ~ "Middle-Aged",
    delta_age_scaled %in% 1.6 ~ "Late-Aged"
  ))


#Cumulative incidence curve-----------------------------------------------------

#Plotting the survival curves for each group --> entire range of development time

#Day 0
lognormallength_pdf<-ggplot(data=summary_probability, 
                                 aes(x = x, 
                                     y = median, 
                                     colour= timepoint)) +
  
  geom_line(data = summary_probability, 
            aes(x = x, 
                y = median,
                colour = timepoint),
            linewidth=4, 
            alpha=1)+
  geom_ribbon(data = summary_probability, 
              aes(y=NULL, 
                  ymin = lower, 
                  ymax = upper, 
                  color= timepoint,
                  fill=timepoint,
                  alpha = timepoint),
              linetype="dashed",
              linewidth =2)+
  facet_wrap(~ day, 
             labeller = labeller(day = c(
               "day_0" = "Day 0",
               "day_5" = "Day 5")),
             nrow = 2)+
  geom_segment(data = median_length,
               aes(x = median_length, xend = median_length, y = 0, yend = 6, color = timepoint),
               linetype = "dashed", linewidth = 3, alpha = 0.9)+
  theme_classic()+
  theme(axis.title=element_text(size=60),
        axis.text=element_text(size=60))+
  theme(legend.position = "top",
        legend.title=element_text(size=60),
        legend.text=element_text(size=60),
        strip.text = element_text(size=60, face="bold"),
        panel.background = element_rect(fill = "transparent", color = NA),  # Make panel background transparent
        plot.background = element_rect(fill = "transparent", color = NA),
        legend.background = element_rect(fill = "transparent", color = NA), # Make plot background transparent
  ) +
  scale_x_continuous(limits = c(1.8, 3.5))+
  scale_color_manual(name = "Mother's adult age", values = c("#f96161","#66b2b2", "#066594"))+
  scale_alpha_manual(name = "Mother's adult age", values = c(0.6,0.2, 0.6))+
  scale_fill_manual(name = "Mother's adult age", values = c("#f96161","#66b2b2", "#066594"))+
  guides(alpha = guide_legend(order = 1,title.position = "top",title.hjust = 0.5,
                              override.aes = list(size = 10)),
         fill = guide_legend(order = 1, title.position = "top",title.hjust = 0.5),
         colour = guide_legend(order = 1,title.position = "top",title.hjust = 0.5)) +
  theme(
    legend.position = "top", 
    legend.box = "horizontal"
  ) +
  labs(x = bquote("Egg length" ~bold("(mm)")), y =  bquote("Probability density," ~bold ("F(x)")))


# to save plot
ggsave(filename = "./Figures/plots/egg length/002_probability_mass_egglength.png",
       plot = lognormallength_pdf, 
       bg="transparent",
       device = "png", 
       width = 600, 
       height = 800, 
       units = "mm")


#Combining the mu and scale plot into one (for the results section)-------------

#Saving the prior and poosterior plots for default versus moderate priors
inference4<-ggarrange(
  egg_plot,
  lognormallength_pdf,
  label.x = c(0.05, 0.05),
  label.y = c(1.01, 1.01),
  ncol = 2,
  nrow = 1,
  labels = c("A", "B"),
  font.label = list(size = 80, face = "bold"),
  widths = c(1, 1.05)
)

ggsave(filename = "./Figures/plots/egg length/inference_plots.png",
       plot = inference4, 
       device = "png", 
       width = 910, 
       height = 580, 
       units = "mm")





#GENERATING A PARAMATER TABLE (the way this is formatted is slightly adapted in the supplementary results)

base_model_draws<-as_draws_df(mod14) #with two-way interaction between age and day in the scale component
interaction_draws2<-as_draws_df(mod10) 
interaction_draws3<-as_draws_df(mod12) 

#estimating the difference between average age and delta age
differences<-data.frame(
  selectivedis = base_model_draws$b_avg.age_scaled - base_model_draws$b_delta_age_scaled
)
#an estimate of selective disapperance

#SD of egg length
SDy<-sd(log(eggdata$egg_length)) #0.08mm (to be used for calcultaing the ROPE)


#function for generating parameter estimates
summarise_param <- function(draws, param, section,
                            rope = TRUE, #using default ROPE range automatically calculated from bayestest
                            rope_range = c(-0.1*SDy, +0.1*SDy),
                            pd = TRUE) {
  draws <- as.numeric(draws) 
  h <- bayestestR::hdi(draws, ci = 0.95)
  tibble(
    Section    = section,
    Parameter  = param,
    MAP        = round(as.numeric(map_estimate(draws)), 3),
    `95% HDI`  = paste0("[", round(h$CI_low, 3), ", ", round(h$CI_high, 3), "]"),
    `% in ROPE` = if (rope) paste0(round(as.numeric(rope(draws, range = rope_range, ci = 1)$ROPE_Percentage) * 100, 2), "%") else "—",
    pd         = if (pd)   paste0(round(as.numeric(p_direction(draws)) * 100, 2), "%") else "—"
  )
}



# ── 1. Fixed effects (location) — ROPE + pd ───────────────────────────────────
fe<- bind_rows(
  summarise_param(base_model_draws$b_Intercept,        "Intercept",            "Location submodel (Fixed effects)", rope = TRUE),
  summarise_param(base_model_draws$b_avg.age_scaled,   "Parents' average age (z-scaled)", "Location submodel (Fixed effects)", rope = TRUE),
  summarise_param(base_model_draws$b_delta_age_scaled, "Parents' Δage (z-scaled)",        "Location submodel (Fixed effects)", rope = TRUE),
  summarise_param(base_model_draws$b_Idelta_age_scaledE2, "Parents' Δage²", "Location submodel (Fixed effects)", rope =TRUE), 
  summarise_param(base_model_draws$b_temperature28, "Temperature: 28.0°C",        "Location submodel (Fixed effects)", rope = TRUE),
  summarise_param(base_model_draws$b_temperature30.5, "Temperature: 30.5°C",        "Location submodel (Fixed effects)", rope = TRUE),
  summarise_param(base_model_draws$b_dayday_5, "Incubation day (day 5)", "Location submodel (Fixed effects)", rope = TRUE),
  summarise_param(base_model_draws$b_mothers_bodymass_scaled, "Mother's adult mass (g); z-scaled", "Location submodel (Fixed effects)", rope = TRUE),
  summarise_param(differences$selectivedis, "Average age - Δage", "Location submodel (Fixed effects)", rope = FALSE)
)


#Conditional slopes and quadratic delta age effects
conditional_age<-data.frame(
  age_25 = interaction_draws2$b_delta_age_scaled,
  age_28 = interaction_draws2$b_delta_age_scaled + interaction_draws2$`b_delta_age_scaled:temperature28`,
  age_30.5 = interaction_draws2$b_delta_age_scaled+ interaction_draws2$`b_delta_age_scaled:temperature30.5`,
  age2_25 = interaction_draws2$b_Idelta_age_scaledE2,
  age2_28 = interaction_draws2$b_Idelta_age_scaledE2 + interaction_draws2$`b_Idelta_age_scaledE2:temperature28`,
  age2_30.5 = interaction_draws2$b_Idelta_age_scaledE2 + interaction_draws2$`b_Idelta_age_scaledE2:temperature30.5`
)

#pairwise comparisons for 28 and 30.5
slope_comparisons<-data.frame(
  rate.25vs28 = conditional_age$age_28 - conditional_age$age_25,
  rate.28vs30.5  = conditional_age$age_28 - conditional_age$age_30.5,
  rate.25vs.30.5 = conditional_age$age_30.5 - conditional_age$age_25,
  rate2.25vs28 = conditional_age$age2_25- conditional_age$age2_28,
  rate2.28vs30.5  = conditional_age$age2_28 - conditional_age$age2_30.5,
  rate2.25vs.30.5 = conditional_age$age2_30.5 - conditional_age$age2_25
)


#temperature specific slopes comparisons
temp_slopes<-bind_rows(
summarise_param(slope_comparisons$rate2.25vs28, "quad_deltaage25v28", "", rope = TRUE),
summarise_param(slope_comparisons$rate2.28vs30.5, "quad_deltaage25v28", "", rope = TRUE),
summarise_param(slope_comparisons$rate2.25vs.30.5, "quad_deltaage25v30.5", "", rope = TRUE),
summarise_param(slope_comparisons$rate.25vs28, "linear_deltaage25v28", "", rope = TRUE),
summarise_param(slope_comparisons$rate.28vs30.5, "linear_deltaage25v28", "", rope = TRUE),
summarise_param(slope_comparisons$rate.25vs.30.5, "linear_deltaage25v30.5", "", rope = TRUE),
)


# ── 1. dropped interaction (location) — ROPE + pd ───────────────────────────────────
#conditional slopes and pairwise comparisons
fe_interaction2 <- bind_rows(summarise_param(conditional_age$age_25, "Δage: 25.5","Location submodel (Dropped interactions)", rope = TRUE),
                             summarise_param(conditional_age$age_28, "Δage: 28.0","Location submodel (Dropped interactions)", rope = TRUE),
                             summarise_param(conditional_age$age_30.5, "Δage: 30.5", "Location submodel (Dropped interactions)", rope = TRUE),
                             summarise_param(slope_comparisons$rate.25vs28,"Δage: 25.5 vs. 28.0", "Location submodel (Dropped interactions)", rope = TRUE),
                             summarise_param(slope_comparisons$rate.28vs30.5, "Δage: 28.0 vs. 30.5","Location submodel (Dropped interactions)", rope = TRUE),
                             summarise_param(slope_comparisons$rate.25vs.30.5, "Δage: 25.5 vs. 30.5", "Location submodel (Dropped interactions)", rope = TRUE),              
                             summarise_param(conditional_age$age2_25, "Δage²: 25.5","Location submodel (Dropped interactions)", rope = TRUE),            
                             summarise_param(conditional_age$age2_28,   "Δage²: 28.0","Location submodel (Dropped interactions)", rope = TRUE),           
                             summarise_param(conditional_age$age2_30.5, "Δage²: 30.5","Location submodel (Dropped interactions)", rope = TRUE),           
                             summarise_param(slope_comparisons$rate2.25vs28, "Δage²: 25.5 vs. 28.0", "Location submodel (Dropped interactions)", rope = TRUE),
                             summarise_param(slope_comparisons$rate2.28vs30.5, "Δage²: 28.0 vs. 30.5","Location submodel (Dropped interactions)", rope = TRUE),
                             summarise_param(slope_comparisons$rate.25vs.30.5, "Δage²: 25.5 vs. 30.5","Location submodel (Dropped interactions)", rope = TRUE))
                                                              

#Slope comparisons for day effects
#Conditional slopes and quadratic delta age effects
conditional_day<-data.frame(
  age_day0 = interaction_draws3$b_delta_age_scaled,
  age_day5 = interaction_draws3$b_delta_age_scaled + interaction_draws3$`b_delta_age_scaled:dayday_5`,
  age2_day0 = interaction_draws3$b_Idelta_age_scaledE2,
  age2_day5 = interaction_draws3$b_Idelta_age_scaledE2 + interaction_draws3$`b_Idelta_age_scaledE2:dayday_5`
  
)

#pairwise comparisons for 28 and 30.5
slope_comparisons2<-data.frame(
  rate.day0vsday5 = interaction_draws3$`b_delta_age_scaled:dayday_5`,
  rate2.day0vsday5 = interaction_draws3$`b_Idelta_age_scaledE2:dayday_5`
)


fe_interaction3 <- bind_rows(summarise_param(conditional_day$age_day0, "Δage: day0","Location submodel (Dropped interactions)", rope = TRUE),
                             summarise_param(conditional_day$age_day5, "Δage: day5","Location submodel (Dropped interactions)", rope = TRUE),
                             summarise_param(slope_comparisons2$rate.day0vsday5,"Δage: day0 vs. day5", "Location submodel (Dropped interactions)", rope = TRUE),              
                             summarise_param(conditional_day$age2_day0, "Δage²: day0","Location submodel (Dropped interactions)", rope = TRUE),            
                             summarise_param(conditional_day$age2_day5,   "Δage²: day5","Location submodel (Dropped interactions)", rope = TRUE),         
                             summarise_param(slope_comparisons2$rate2.day0vsday5, "Δage²: day0 vs. day5", "Location submodel (Dropped interactions)", rope = TRUE))


# ── 3.Random effects ──────────────────────────────────────────────────
# SDs 
re_sd_explore<- bind_rows(
  summarise_param(base_model_draws$sd_female_id__Intercept, "σ intercept Mother ID",    "Random effects (Location)", pd = FALSE),
  summarise_param(base_model_draws$sd_female_id__delta_age_scaled, "σ slope Δage",    "Random effects (Location)", pd = FALSE),
  summarise_param(base_model_draws$cor_female_id__Intercept__delta_age_scaled, "r intercept ~ slope Δage",    "Random effects (Location)", pd = TRUE),
  summarise_param(base_model_draws$sd_eggID__Intercept, "σ intercept Egg ID", "Random effects (Location)", pd = FALSE)
  )

#conditional effect of delta age on sigma day 5
slopesday5<-data.frame(
  slope_day_5 = base_model_draws$b_sigma_delta_age_scaled + base_model_draws$`b_sigma_delta_age_scaled:dayday_5`
)

#---4. Sigma parameter──────────────────────────────────────────────────
sigma<- bind_rows(
  summarise_param(base_model_draws$b_sigma_Intercept, "Sigma intercept (σ)", "Distributional parameters (scale component)",  rope = FALSE),
  summarise_param(base_model_draws$b_sigma_delta_age_scaled, "Parents' Δage (z-scaled): day 0", "Distributional parameters (scale component)", rope= FALSE),
  summarise_param(base_model_draws$b_sigma_temperature28, "Temperature: 28.0°C", "Distributional parameters (scale component)", rope= FALSE),
  summarise_param(base_model_draws$b_sigma_temperature30.5, "Temperature: 28.0°C", "Distributional parameters (scale component)", rope= FALSE),
  summarise_param(base_model_draws$b_sigma_dayday_5, "Incubation day (day 5)", "Distributional parameters (scale component)", rope= FALSE),
  summarise_param(base_model_draws$`b_sigma_delta_age_scaled:dayday_5`, "age: day5", "Distributional parameters (scale component)", rope= FALSE),
  summarise_param(slopesday5$slope_day_5, "age: day5", "Distributional parameters (scale component)", rope= FALSE),
  )

#slopes for resdiual variability with incubation day
#Interaction on the scale component
slope_int_values_sigma<-data.frame(
  sigma_int_day0 = post1$b_sigma_delta_age_scaled,
  sigma_int_day5 = post1$b_sigma_delta_age_scaled+ post1$`b_sigma_delta_age_scaled:dayday_5`
)

#--5.sigma interactions
sigma_interactions<-bind_rows(
  summarise_param(base_model_draws$`b_sigma_delta_age_scaled:dayday_5`, "Temperature x Incubation day (day 5)", "Distributional parameters (scale component)", rope = FALSE),
  summarise_param(slope_int_values_sigma$sigma_int_day0, "Conditional age slope: day 0", "Distributional parameters (scale component)", rope = FALSE),
  summarise_param(slope_int_values_sigma$sigma_int_day5, "Conditional age slope: day 5", "Distributional parameters (scale component)", rope = FALSE),
  
)


#---5. Conditional and marginal Bayes R² ------------------------------------------------------------------
marginal<-bayes_R2(mod14, re.form = NA, summary = FALSE)   # fixed effects only (i.e., marginal)
conditional<-bayes_R2(mod14, re.form = NULL, summary = FALSE)  # including random effects (i.e., conditional)

bayes<-bind_rows(
  summarise_param(marginal, "Marginal R²", "Bayes R²", pd= FALSE, rope= FALSE),
  summarise_param(conditional, "Conditional R²", "Bayes R²", pd= FALSE, rope =FALSE)
)

# ── 5. Combine and render ─────────────────────────────────────────────────────
bind_rows(fe, 
          fe_interaction2, 
          fe_interaction3,
          re_sd_explore, 
          sigma, 
          sigma_interactions, 
          bayes) %>%
  gt(groupname_col = "Section") %>%
  cols_label(Parameter = "Parameter", MAP = "MAP",
             `95% HDI` = "95% HDI", `% in ROPE` = "% in ROPE", pd = "pd") %>%
  tab_header(
    title    = "egg length summary: Lognormal model"
  ) %>%
  tab_style(style = cell_text(weight = "bold"), locations = cells_row_groups()) %>%
  tab_footnote("ROPE = [−0.01, 0.01] on log scale (mm); applied to location fixed effects only.",
               locations = cells_column_labels(`% in ROPE`)) %>%
  tab_footnote("pd = probability of direction.",
               locations = cells_column_labels(pd)) %>%
  opt_stylize(style = 1)%>%
  gtsave("./tables/egglength_updated.html")

#End of R script-------------------------------------------------------------------------------------------




#conditional slopes
slopes_conditional<-bind_rows(
  summarise_param(slopes_int$slope25, "25.5", "", pd = TRUE, rope = TRUE),
  summarise_param(slopes_int$slope28, "28.0", "", pd = TRUE, rope = TRUE),
  summarise_param(slopes_int$slope30.5, "30.5", "", pd = TRUE, rope = TRUE),
  summarise_param(slopes_int$slope_female , "Female", "", pd = TRUE, rope = TRUE),
  summarise_param(slopes_int$slope_male , "Male", "", pd = TRUE, rope = TRUE)
)

#Post-hoc pairwise comparisons [temperature]--------------------
slope_comparisons<-data.frame(
  rate.25vs28 = slopes_int$slope28 - slopes_int$slope25,
  rate.28vs30.5  = slopes_int$slope28- slopes_int$slope30.5,
  rate.25vs.30.5 = slopes_int$slope30.5 - slopes_int$slope25
  
)


slope_comparisons_contrasts<-bind_rows(
  summarise_param(slope_comparisons$rate.25vs28, "28v25", "", pd = TRUE, rope = TRUE),
  summarise_param(slope_comparisons$rate.28vs30.5, "28v30.5", "", pd = TRUE, rope = TRUE),
  summarise_param(slope_comparisons$rate.25vs.30.5, "30.5v25", "", pd = TRUE, rope = TRUE)
)


































