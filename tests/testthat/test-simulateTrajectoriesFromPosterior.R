# Use saved file because this takes a long time. 
multPop2 <- readRDS(test_path("data/test_bbou_nodist_multpop.rds"))

mod_jags <- readRDS(test_path("data/test_bbou_dist_multpop.rds"))

N0 <- data.frame(PopulationName = c("A", "B", "C"), N0 = 500)
test_that("works for bbou", {
  #setting probOption continuous removes demographic stochasticity from the trajectories. 
  bbouSimTraj <- simulateTrajectoriesFromPosterior(popInfo = 500,
                                                   multPop2$recruit_fit,
                                                   multPop2$surv_fit,
                                                   probOption="continuous")
  
  bbouSimTrajE <- simulateTrajectoriesFromPosterior(popInfo = 500,
                                                    multPop2$recruit_fit,
                                                    multPop2$surv_fit,
                                                    returnExpected = TRUE,
                                                    probOption="continuous")
  
  bbouSimTrajPrep <- merge(bbouSimTraj, bbouSimTrajE) %>% 
    prepareTrajectories(returnSamples = TRUE)

  if(interactive()){
    plotTrajectories(bbouSimTrajPrep, metrics = "Female population size")+
      ggplot2::ylim(NA, 1200)
  }

})

test_that("works for beta with correlateRates T", {
  #setting probOption continuous removes demographic stochasticity from the trajectories.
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
  
  betaSimTrajPrep <- merge(betaSimTraj, betaSimTrajE) %>% 
    prepareTrajectories(returnSamples = TRUE)
  
  # test correlateRates
  #When correlateRates==T samples are rearranged so ids are ordered from lowest mean recruitment/survival (over all years)
  #to highest mean recruitment/survival. This means that id 1 has the lowest mean survival/recruitment, and so on, 
  #making it possible to identify and select trajectories that have particularly low or high lambda.
  corSums <- subset(betaSimTraj) |>
    group_by(id,PopulationName) |>
    summarise(Rmean = mean(R_t, na.rm = TRUE),
              Smean = mean(S_t, na.rm = TRUE),
              Lmean = mean(lambdaE,na.rm=T),
              Nmean=mean(N,na.rm=T))
  
  if(interactive()){
    corSums |> ggplot2::ggplot(ggplot2::aes(x=Rmean,y=Smean))+
      ggplot2::geom_point()+ggplot2::facet_wrap(~PopulationName)
    
  }
  
  corVals = corSums |> group_by(PopulationName) |>
    summarize(cor = cor(Rmean, Smean,method="spearman"),
              corR = cor(Rmean, id,method="spearman"),
              corS = cor(Smean,id,method="spearman"),
              corL = cor(Lmean,id,method="spearman"),
              corN = cor(Nmean,id,method="spearman"))
  expect_true(abs(sum(corVals[,2:4]-1))<0.0001)
  
  #The expected result is more variation in expected lambda and N among
  #replicates when correlateRates is true
  betaSimTraj_CRF <- simulateTrajectoriesFromPosterior(popInfo = N0,
                                                          mod_jags$recruit_fit,
                                                          mod_jags$surv_fit, 
                                                          correlateRates = FALSE,
                                                          probOption="continuous")
  
  betaSimTrajE_CRF <- simulateTrajectoriesFromPosterior(popInfo = N0,
                                                      mod_jags$recruit_fit,
                                                      mod_jags$surv_fit, 
                                                      returnExpected = TRUE, 
                                                      correlateRates = FALSE,
                                                      probOption="continuous")
  
  betaSimTrajPrep_CRF <- merge(betaSimTraj_CRF, betaSimTrajE_CRF) %>% 
    prepareTrajectories(returnSamples = TRUE)
  
  diffs <- compareSummaries(summary1=betaSimTrajPrep$summary,
                            summary2= betaSimTrajPrep_CRF$summary,
                            popName="B",doPlot=interactive())
  # pops N won't differ as much at the start 
  Ndiffs  = subset(diffs,MetricTypeID=="N" & Year > 2010)
  expect_all_true(Ndiffs$lowerD<0.5)
  expect_all_true(Ndiffs$upperD>-0.5)
  
  #test a case with variation in c and N0
  popI <-  unique(subset(betaSimTraj,select=c(id,PopulationName))) 
  popI$N0 = 500; popI$N.sd = 50
  popI$c = runif(nrow(popI),0.8,1.2)

  betaSimTraj_c <- simulateTrajectoriesFromPosterior(popInfo = popI,
                                                         mod_jags$recruit_fit,
                                                         mod_jags$surv_fit, 
                                                         correlateRates = FALSE,
                                                         probOption="continuous")
  
  betaSimTrajE_c <- simulateTrajectoriesFromPosterior(popInfo = popI,
                                                          mod_jags$recruit_fit,
                                                          mod_jags$surv_fit, 
                                                          returnExpected = TRUE, 
                                                          correlateRates = FALSE,
                                                          probOption="continuous")
  
  NinitsA <- subset(betaSimTraj_c,(Year==min(betaSimTraj_c$Year))) |>
    group_by(PopulationName) |> summarize(Nmean = mean(N0),Nsd = sd(N0))

  expect_all_true(abs(NinitsA$Nsd-50)<2) #check variation in N0
  expect_all_true(abs(NinitsA$Nmean-500)<1.5) #check mean of N0
  
  betaSimTrajPrep_c <- merge(betaSimTraj_c, betaSimTrajE_c) %>% 
    prepareTrajectories(returnSamples = TRUE)
  
  #Check for variation in c
  cCheck <- subset(betaSimTrajPrep_c$summary,MetricTypeID=="c")
  expect_all_true(abs(cCheck$Mean-1)<0.005)
  expect_all_true(abs(cCheck$lower-0.8)<0.015)
  expect_all_true(abs(cCheck$upper-1.2)<0.015)
  
  Ninits <- subset(betaSimTrajPrep_c$samples,(MetricTypeID =="N")&
                     (Year==min(betaSimTrajPrep_c$samples$Year))) |>
    group_by(PopulationName) |> 
    summarize(Nmedian = median(Amount), Nsd = sd(Amount))

  expect_all_true(Ninits$Nsd>50) #expect more variation in N than we started with  

  NinitsB <- subset(betaSimTrajPrep_CRF$samples,(MetricTypeID =="N")&
                      (Year==min(betaSimTrajPrep_CRF$samples$Year))) |>
    group_by(PopulationName) |> 
    summarize(Nmedian = median(Amount), Nsd = sd(Amount))
  
  # and expect more variation in N when we start with variation in N0 than when we don't
  expect_all_true(Ninits$Nsd>NinitsB$Nsd) 
})
