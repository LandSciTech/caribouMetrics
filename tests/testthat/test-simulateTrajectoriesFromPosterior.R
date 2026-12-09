# Use saved file because this takes a long time. 
multPop2 <- readRDS(test_path("data/test_bbou_nodist_multpop.rds"))

mod_jags <- readRDS(test_path("data/test_bbou_dist_multpop.rds"))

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
  
  # outputs look very similar and work with prepareTrajectories
  bbouSimTrajPrep <- merge(bbouSimTraj, bbouSimTrajE) %>% 
    prepareTrajectories(N0 = 500, returnSamples = TRUE)
  bbouSimTrajPrep2 <- merge(bbouSimTraj2, bbouSimTrajE2) %>% 
    prepareTrajectories(N0 = 500, returnSamples = TRUE)
  
  # more complete/quantitative check for differences between summary objects
  #devtools::document();devtools::load_all()
  diffs <- compareSummaries(summary1=bbouSimTrajPrep$summary,summary2=bbouSimTrajPrep2$summary,
                     popName="C",doPlot=interactive())
  notableDiffs <- subset(diffs,(abs(lowerD)>1)|(abs(upperD)>1))    
  
  expect_equal(nrow(notableDiffs),0)  
  #setting probOption continuous removes demographic stochasticity from the trajectories. 
  #In that case we expect no notable differences between the summary tables.

  if(interactive()){
    plotTrajectories(bbouSimTrajPrep, metrics = "Female population size")+
      ggplot2::ylim(NA, 1200)
    plotTrajectories(bbouSimTrajPrep2, metrics = "Female population size")+
      ggplot2::ylim(NA, 1200)
  }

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

  #
    
  # test correlateRates
  #When correlateRates==T samples are rearranged so ids are ordered from lowest mean recruitment/survival (over all years)
  #to highest mean recruitment/survival. This means that id 1 has the lowest mean survival/recruitment, and so on, 
  #making it possible to identify and select trajectories that have particularly low or high lambda.
  str(betaSimTraj2)
  corSums <- subset(betaSimTraj2) |>
    group_by(id,PopulationName) |>
    summarise(Rmean = mean(R_t, na.rm = TRUE),Smean = mean(S_t, na.rm = TRUE),Lmean = mean(lambdaE,na.rm=T),Nmean=mean(N,na.rm=T))
  
  if(interactive()){
    corSums |> ggplot2::ggplot(ggplot2::aes(x=Rmean,y=Smean))+
      ggplot2::geom_point()+ggplot2::facet_wrap(~PopulationName)
    
  }
  
  corVals = corSums |> group_by(PopulationName) |> summarize(cor = cor(Rmean, Smean,method="spearman"),
                                                             corR = cor(Rmean, id,method="spearman"),
                                                             corS = cor(Smean,id,method="spearman"),
                                                             corL = cor(Lmean,id,method="spearman"),
                                                             corN = cor(Nmean,id,method="spearman"))
  expect_true(abs(sum(corVals[,2:4]-1))<0.0001)
  
  #The expected result is more variation in expected lambda and N among replicates   
  betaSimTraj2_CRF <- simulateTrajectoriesFromPosterior2(popInfo = N0,
                                                          mod_jags$recruit_fit,
                                                          mod_jags$surv_fit, 
                                                          correlateRates = FALSE,
                                                          probOption="continuous")
  
  betaSimTrajE2_CRF <- simulateTrajectoriesFromPosterior2(popInfo = N0,
                                                      mod_jags$recruit_fit,
                                                      mod_jags$surv_fit, 
                                                      returnExpected = TRUE, 
                                                      correlateRates = FALSE,
                                                      probOption="continuous")
  
  betaSimTrajPrep2_CRF <- merge(betaSimTraj2_CRF, betaSimTrajE2_CRF) %>% 
    prepareTrajectories(N0 = 500, returnSamples = TRUE)
  
  diffs <- compareSummaries(summary1=betaSimTrajPrep2$summary,summary2= betaSimTrajPrep2_CRF$summary,
                            popName="B",doPlot=interactive())
  
  Ndiffs  = subset(diffs,MetricTypeID=="N")
  expect_all_true(Ndiffs$lowerD<0.5)
  expect_all_true(Ndiffs$upperD>-0.5)
  
  #test a case with variation in c and N0
  popI <-  unique(subset(betaSimTraj2,select=c(id,PopulationName))) 
  popI$N0 = 500; popI$N.sd = 50
  popI$c = runif(nrow(popI),0.8,1.2)

  betaSimTraj2_c <- simulateTrajectoriesFromPosterior2(popInfo = popI,
                                                         mod_jags$recruit_fit,
                                                         mod_jags$surv_fit, 
                                                         correlateRates = FALSE,
                                                         probOption="continuous")
  
  betaSimTrajE2_c <- simulateTrajectoriesFromPosterior2(popInfo = popI,
                                                          mod_jags$recruit_fit,
                                                          mod_jags$surv_fit, 
                                                          returnExpected = TRUE, 
                                                          correlateRates = FALSE,
                                                          probOption="continuous")
  
  NinitsA <- subset(betaSimTraj2_c,(Year==min(betaSimTraj2_c$Year))) |>
    group_by(PopulationName) |> summarize(Nmean = mean(N0),Nsd = sd(N0))

  expect_all_true(abs(NinitsA$Nsd-50)<2) #check variation in N0
  expect_all_true(abs(NinitsA$Nmean-500)<1) #check mean of N0
  
  betaSimTrajPrep2_c <- merge(betaSimTraj2_c, betaSimTrajE2_c) %>% 
    prepareTrajectories(returnSamples = TRUE)
  
  #Check for variation in c
  cCheck <- subset(betaSimTrajPrep2_c$summary,MetricTypeID=="c")
  expect_all_true(abs(cCheck$Mean-1)<0.005)
  expect_all_true(abs(cCheck$lower-0.8)<0.015)
  expect_all_true(abs(cCheck$upper-1.2)<0.015)
  
  #TO DO: reconsider N0 argument to prepareTrajectories - it is difficult to imagine a case where it makes sense to add new N0 
  #info after trajectories have been simulated, instead of using the N0 info in the trajectories.

  Ninits <- subset(betaSimTrajPrep2_c$samples,(MetricTypeID =="N")&(Year==min(betaSimTrajPrep2_c$samples$Year))) |>
    group_by(PopulationName) |> summarize(Nmedian = median(Amount),Nsd = sd(Amount))

  expect_all_true(Ninits$Nsd>50) #expect more variation in N than we started with  

  NinitsB <- subset(betaSimTrajPrep2_CRF$samples,(MetricTypeID =="N")&(Year==min(betaSimTrajPrep2_CRF$samples$Year))) |>
    group_by(PopulationName) |> summarize(Nmedian = median(Amount),Nsd = sd(Amount))
  
  expect_all_true(Ninits$Nsd>NinitsB$Nsd) # and expect more variation in N when we start with variation in N0 than when we don't
  
  
  
})
