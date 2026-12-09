# Use saved file because this takes a long time. 
mod_flc <- here::here("results/test_bbou_nodist_multpop.rds")
if (file.exists(mod_flc)) {
  multPop2 <- readRDS(mod_flc)
} else {
  expect_warning({
    multPop2 <- estimateBayesianRates(bboudata::bbousurv_multi %>% getCaribouYear() %>%
                                        filter(CaribouYear %>% between(2010, 2015)), 
                                      bboudata::bbourecruit_multi %>% getCaribouYear() %>%
                                        filter(CaribouYear %>% between(2010, 2015)),
                                      N0 = 500, niters = 20, return_mcmc = TRUE)
  })
  if(dir.exists(dirname(mod_flc))){
    saveRDS(multPop2, mod_flc)
  }
}


mod_flc <- here::here("results/test_bbou_dist_multpop.rds")
if (file.exists(mod_flc)) {
  mod_jags <- readRDS(mod_flc)
} else {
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
                                    niters=15, return_mcmc = TRUE)
  if(dir.exists(dirname(mod_flc))){
    saveRDS(mod_jags, mod_flc)
  }
}


N0 <- data.frame(PopulationName = c("A", "B", "C"), N0 = 500)
test_that("works for bbou", {
  microbenchmark::microbenchmark(old = {
    bbouSimTraj <- simulateTrajectoriesFromPosterior(popInfo = 500,
                                                     multPop2$recruit_fit,
                                                     multPop2$surv_fit,
                                                     probOption="continuous")
    
    bbouSimTrajE <- simulateTrajectoriesFromPosterior(popInfo = 500,
                                                      multPop2$recruit_fit,
                                                      multPop2$surv_fit,
                                                      returnExpected = TRUE,
                                                      probOption="continuous")
  },
  new = {
    bbouSimTraj2 <- simulateTrajectoriesFromPosterior2(popInfo = N0,
                                                       multPop2$recruit_fit,
                                                       multPop2$surv_fit,
                                                       probOption="continuous")
    
    bbouSimTrajE2 <- simulateTrajectoriesFromPosterior2(popInfo = N0,
                                                        multPop2$recruit_fit,
                                                        multPop2$surv_fit,
                                                        returnExpected = TRUE,
                                                        probOption="continuous")
  })
# old is a little faster but avoiding duplication in code could be worth it
  
  bbouSimTrajPrep <- merge(bbouSimTraj, bbouSimTrajE) %>% 
    prepareTrajectories(N0 = 500, returnSamples = TRUE)
  bbouSimTrajPrep2 <- merge(bbouSimTraj2, bbouSimTrajE2) %>% 
    prepareTrajectories(N0 = 500, returnSamples = TRUE)
  
  # more complete/quantitative check for differences between summary objects
  diffs <- compareSummaries(summary1=bbouSimTrajPrep$summary,summary2=bbouSimTrajPrep2$summary,
                     popName="C",doPlot=T)
  notableDiffs <- subset(diffs,(abs(lowerD)>1)|(abs(upperD)>1))    
  
  expect_equal(nrow(notableDiffs),0)  
  #setting probOption continuous removes demographic stochasticity from the trajectories. 
  #In that case we expect no notable differences between the summary tables.

  #bbouSimTraj |> nrow()
  #bbouSimTrajE |> nrow()
  
  #bbouSimTraj |> distinct(Year)
  
  # Expected has an additional year... probably from call to bb_predict
  #bbouSimTrajE |> distinct(Year)
  
})

test_that("works for beta with correlateRates T", {
  betaSimTraj <- simulateTrajectoriesFromPosterior(popInfo = 500,
                                                   mod_jags$recruit_fit,
                                                   mod_jags$surv_fit, 
                                                   correlateRates = TRUE, 
                                                   probOption="continuous")
  
  betaSimTrajE <- simulateTrajectoriesFromPosterior(popInfo = 500,
                                                   mod_jags$recruit_fit,
                                                   mod_jags$surv_fit, 
                                                   returnExpected = TRUE, 
                                                   correlateRates = TRUE,
                                                   probOption="continuous")
  
  betaSimTraj2 <- simulateTrajectoriesFromPosterior2(popInfo = N0,
                                                   mod_jags$recruit_fit,
                                                   mod_jags$surv_fit, 
                                                   correlateRates = TRUE,
                                                   probOption="continuous")
  
  betaSimTrajE2 <- simulateTrajectoriesFromPosterior2(popInfo = N0,
                                                    mod_jags$recruit_fit,
                                                    mod_jags$surv_fit, 
                                                    returnExpected = TRUE, 
                                                    correlateRates = TRUE,
                                                    probOption="continuous")
  
  betaSimTrajPrep <- merge(betaSimTraj, betaSimTrajE) %>% 
    prepareTrajectories(N0 = 500, returnSamples = TRUE)
  betaSimTrajPrep2 <- merge(betaSimTraj2, betaSimTrajE2) %>% 
    prepareTrajectories(N0 = 500, returnSamples = TRUE)
  
  diffs <- compareSummaries(summary1=betaSimTrajPrep$summary,summary2=betaSimTrajPrep2$summary,
                            popName="C",doPlot=T)
  notableDiffs <- subset(diffs,(abs(lowerD)>1)|(abs(upperD)>1))    
  
  expect_equal(nrow(notableDiffs),0)    
  #setting probOption continuous removes demographic stochasticity from the trajectories. 
  #In that case we expect no notable differences between the summary tables.
  
  #betaSimTraj |> nrow()
  #betaSimTrajE |> nrow()
  
  #betaSimTraj |> distinct(Year)
  
  # No difference for beta
  #betaSimTrajE |> distinct(Year)
})
