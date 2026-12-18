# build models used in testing once to decrease testing time

# Use saved file because this takes a long time.

# Bboutools model, one pop, N0 NA 
bbouNoDist <- estimateBayesianRates(
  bboudata::bbousurv_a %>% getCaribouYear() %>% filter(CaribouYear %>% between(2010, 2015)),
  bboudata::bbourecruit_a %>% getCaribouYear() %>% filter(CaribouYear %>% between(2010, 2015)),
  N0 = NA, return_mcmc = T, niters = 3000
)

saveRDS(bbouNoDist, test_path("data/test_bbou_nodist_nomonitor.rds"))



# Bboutools model with multiple pops
mod_flc <- test_path("data/test_bbou_nodist_multpop.rds")

expect_warning({
  multPop2 <- estimateBayesianRates(bboudata::bbousurv_multi %>% getCaribouYear() %>%
                                      filter(CaribouYear %>% between(2010, 2015)), 
                                    bboudata::bbourecruit_multi %>% getCaribouYear() %>%
                                      filter(CaribouYear %>% between(2010, 2015)),
                                    N0 = 500, niters = 1000, return_mcmc = TRUE)
})

saveRDS(multPop2, mod_flc)

# Beta model with multiple pops, different disturbance rates 
mod_flc <- test_path("data/test_bbou_dist_multpop.rds")
mod_jags <- estimateBayesianRates(surv_data = bboudata::bbousurv_multi %>% filter(Year > 2005), 
                                    recruit_data = bboudata::bbourecruit_multi %>% filter(Year > 2005),
                                    N0=1000,
                                    disturbance = bind_rows(
                                      data.frame(PopulationName = "A", Year=seq(2005,2017),
                                                 Anthro=5,Fire_excl_anthro=0.2),
                                      data.frame(PopulationName = "B", Year=seq(2005,2017),
                                                 Anthro=10,Fire_excl_anthro=2),
                                      data.frame(PopulationName = "C", Year=seq(2005,2017),
                                                 Anthro=2,Fire_excl_anthro=1),
                                    ),
                                    niters = 1000, return_mcmc = TRUE)

saveRDS(mod_jags, mod_flc)


# Beta model with one pop and 0 disturbance
disturbance <- unique(subset(bboudata::bbourecruit_a %>% filter(Year > 2010), 
                             select = Year))
disturbance$Anthro <- 0
disturbance$Fire_excl_anthro <- 0

bbouDist <- estimateBayesianRates(bboudata::bbousurv_a %>% filter(Year > 2010),
                                  bboudata::bbourecruit_a %>% filter(Year > 2010),
                                  N0 = NA, return_mcmc = T, niters = 3000,
                                  disturbance = disturbance)

saveRDS(bbouDist, test_path("data/test_bbou_dist.rds"))


# Bboutools model from vignette with one pop and future monitoring
bbouInformativeFile <- test_path("data/vignetteBbbouExample.rds")

#Note need to remove single month of data from April 2016 in order to add simulated data in caribou year 2016.
surv_data <- addMissingYears(bboudata::bbousurv_a %>% filter((Year > 2010)&!((Year==2016)&(Month==4))),
                             seq(2016,2022))
recruit_data <- addMissingYears(bboudata::bbourecruit_a %>% filter(Year > 2010),
                                seq(2016,2022))


bbouInformative <- estimateBayesianRates(surv_data, recruit_data,
                                         return_mcmc = TRUE)

saveRDS(bbouInformative, bbouInformativeFile)


 

# Bboutools model trajectories
mod_real <- bayesianTrajectoryWorkflow(surv_data = bboudata::bbousurv_a %>% filter(Year > 2010), 
                                       recruit_data = bboudata::bbourecruit_a %>% filter(Year > 2010),
                                       niters=15,returnSamples=T)

saveRDS(mod_real, test_path("data/test_mod_real.rds"))

 
# Beta model trajectories with disturbance set to 0 
disturbance <- unique(subset(bboudata::bbourecruit_a %>% filter(Year > 2010), 
                             select = Year))
disturbance$Anthro <- 0
disturbance$Fire_excl_anthro <- 0
mod_realb <- bayesianTrajectoryWorkflow(
  surv_data = bboudata::bbousurv_a %>% filter(Year > 2010),
  recruit_data = bboudata::bbourecruit_a %>% filter(Year > 2010),
  disturbance = disturbance,
  niters = 15,returnSamples=T
)

saveRDS(mod_realb, test_path("data/test_mod_realb.rds"))


