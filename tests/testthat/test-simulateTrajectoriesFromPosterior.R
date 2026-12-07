# Use saved file because this takes a long time. 
multPop2 <- readRDS(test_path("data/test_bbou_nodist_multpop.rds"))

mod_jags <- readRDS(test_path("data/test_bbou_dist_multpop.rds"))

N0 <- data.frame(PopulationName = c("A", "B", "C"), N0 = 500)
test_that("works for bbou", {
  microbenchmark::microbenchmark(old = {
    bbouSimTraj <- simulateTrajectoriesFromPosterior(popInfo = 500,
                                                     multPop2$recruit_fit,
                                                     multPop2$surv_fit)
    
    bbouSimTrajE <- simulateTrajectoriesFromPosterior(popInfo = 500,
                                                      multPop2$recruit_fit,
                                                      multPop2$surv_fit,
                                                      returnExpected = TRUE)
  },
  new = {
    bbouSimTraj2 <- simulateTrajectoriesFromPosterior2(popInfo = N0,
                                                       multPop2$recruit_fit,
                                                       multPop2$surv_fit)
    
    bbouSimTrajE2 <- simulateTrajectoriesFromPosterior2(popInfo = N0,
                                                        multPop2$recruit_fit,
                                                        multPop2$surv_fit,
                                                        returnExpected = TRUE)
  })
# old is a little faster but avoiding duplication in code could be worth it
  
  # outputs look very similar and work with prepareTrajectories
  bbouSimTrajPrep <- merge(bbouSimTraj, bbouSimTrajE) %>% 
    prepareTrajectories(N0 = 500, returnSamples = TRUE)
  bbouSimTrajPrep2 <- merge(bbouSimTraj2, bbouSimTrajE2) %>% 
    prepareTrajectories(N0 = 500, returnSamples = TRUE)
  
  expect_equal(
    bbouSimTrajPrep$summary |> filter(MetricTypeID == "lambda_bar") |>
      arrange(Year, PopulationName),
    bbouSimTrajPrep2$summary |> filter(MetricTypeID == "lambda_bar")|>
      arrange(Year, PopulationName)
  )
  if(interactive()){
    plotTrajectories(bbouSimTrajPrep, metrics = "Female population size")+
      ggplot2::ylim(NA, 1200)
    plotTrajectories(bbouSimTrajPrep2, metrics = "Female population size")+
      ggplot2::ylim(NA, 1200)
  }
  
})

test_that("works for beta", {
  betaSimTraj <- simulateTrajectoriesFromPosterior(popInfo = 500,
                                                   mod_jags$recruit_fit,
                                                   mod_jags$surv_fit, 
                                                   correlateRates = TRUE)
  
  betaSimTrajE <- simulateTrajectoriesFromPosterior(popInfo = 500,
                                                   mod_jags$recruit_fit,
                                                   mod_jags$surv_fit, 
                                                   returnExpected = TRUE, 
                                                   correlateRates = TRUE)
  
  betaSimTraj2 <- simulateTrajectoriesFromPosterior2(popInfo = N0,
                                                   mod_jags$recruit_fit,
                                                   mod_jags$surv_fit, 
                                                   correlateRates = TRUE)
  
  betaSimTrajE2 <- simulateTrajectoriesFromPosterior2(popInfo = N0,
                                                    mod_jags$recruit_fit,
                                                    mod_jags$surv_fit, 
                                                    returnExpected = TRUE, 
                                                    correlateRates = TRUE)
  
  betaSimTrajPrep <- merge(betaSimTraj, betaSimTrajE) %>% 
    prepareTrajectories(N0 = 500, returnSamples = TRUE)
  betaSimTrajPrep2 <- merge(betaSimTraj2, betaSimTrajE2) %>% 
    prepareTrajectories(N0 = 500, returnSamples = TRUE)
  
  plotTrajectories(betaSimTrajPrep, metrics = "Female population size")+
    ggplot2::ylim(NA, 800)
  plotTrajectories(betaSimTrajPrep2, metrics = "Female population size")+
    ggplot2::ylim(NA, 800)
  
  expect_equal(
    betaSimTrajPrep$summary |> filter(MetricTypeID == "lambda_bar") |>
      arrange(Year, PopulationName),
    betaSimTrajPrep2$summary |> filter(MetricTypeID == "lambda_bar")|>
      arrange(Year, PopulationName)
  )

  # test correlateRates
  betaSimTraj2_CRF <- simulateTrajectoriesFromPosterior2(popInfo = N0,
                                                          mod_jags$recruit_fit,
                                                          mod_jags$surv_fit, 
                                                          correlateRates = FALSE)
  
  betaSimTrajPrep2_CRF <- betaSimTraj2_CRF %>% 
    prepareTrajectories(N0 = 500, returnSamples = TRUE)
  
  betaSimTraj2_CRF |> ggplot2::ggplot(ggplot2::aes(R_t, S_t))+ggplot2::geom_point()
  cor(betaSimTraj2_CRF$R_t, betaSimTraj2_CRF$S_t)
  
  betaSimTraj2 |> ggplot2::ggplot(ggplot2::aes(R_t, S_t))+ggplot2::geom_point()
  cor(betaSimTraj2$R_t, betaSimTraj2$S_t)
  
  betaSimTraj |> ggplot2::ggplot(ggplot2::aes(R_t, S_t, col = PopulationName))+ggplot2::geom_point()
  cor(betaSimTraj$R_t, betaSimTraj$S_t)
  
  # how correlated should they be? when cR is FALSE it is lower, is that enough?
  
  
  # no difference in correlation between Mean or lower with cRF
  cor(
    betaSimTrajPrep2_CRF$summary |> filter(MetricTypeID == "recruitment") |>
      arrange(Year, PopulationName) |> pull(lower),
    betaSimTrajPrep2_CRF$summary |> filter(MetricTypeID == "survival") |>
      arrange(Year, PopulationName) |> pull(lower)
  )
  
  cor(
    betaSimTrajPrep2$summary |> filter(MetricTypeID == "recruitment") |>
      arrange(Year, PopulationName) |> pull(lower),
    betaSimTrajPrep2$summary |> filter(MetricTypeID == "survival") |>
      arrange(Year, PopulationName) |> pull(lower)
  )
  
  # goal of correlateRates is to see more extremes so test that
  betaSimTrajPrep2_CRF$summary |> filter(MetricTypeID == "lambda") |>
    arrange(Year, PopulationName) |> pull(lower) >
  
  betaSimTrajPrep2$summary |> filter(MetricTypeID == "lambda") |>
    arrange(Year, PopulationName) |> pull(lower)
  
  betaSimTrajPrep2_CRF$summary |> filter(MetricTypeID == "lambda") |>
    arrange(Year, PopulationName) |> pull(upper) <
    
    betaSimTrajPrep2$summary |> filter(MetricTypeID == "lambda") |>
    arrange(Year, PopulationName) |> pull(upper)
})
