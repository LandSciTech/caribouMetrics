test_that("works with defaults", {
  # save to speed up tests
  # simBig <- suppressWarnings(trajectoriesFromNational(N0 = 3000, forceUpdate=T))
  # saveRDS(simBig, "tests/testthat/data/simBig3000.rds", version = 2)
  
  #devtools::load_all()
  
  scns <- getScenarioDefaults(projYears = 0, obsYears = 10, collarCount = 0,
                              cowMult = 3)
  simIni <-trajectoriesFromNational() 
  #devtools::load_all()
  simO <- simulateObservations(scns)

  out <- bayesianTrajectoryWorkflow(surv_data = simO$simSurvObs, 
                           recruit_data = simO$simRecruitObs,
                           disturbance = simO$simDisturbance,
                           niters=100)
  
  out_tbls <- compareTrajectories(out, simInitial = simIni, paramTable = scns)
  
  # all components are present
  purrr::map_lgl(out_tbls, \(x) nrow(x) > 0) %>% all() %>% 
    expect_true()
  
  #visual checks
  if(0){
    recPrior =  plotCompareTrajectories(out_tbls, "Recruitment")
    plot(recPrior)
    survPrior =  plotCompareTrajectories(out_tbls, "Adult female survival")
    plot(survPrior)
    lamPrior =  plotCompareTrajectories(out_tbls, "Population growth rate",lowBound=0.5,highBound=1.5)
    plot(lamPrior)
  } 
})

#Note: see test-bayesianScenariosWorkflow.R for more output checks.

test_that("decimals in observed disturbance work", {
  # TODO: See Handle this case at simulateObservations.R#137
  # scns <- getScenarioDefaults(projYears = 10, obsYears = 10,
  #                             obsAnthroSlope = 1.5, projAnthroSlope = 5,
  #                             collarCount = 20, cowMult = 3)
  # simO <- simulateObservations(scns)
  # 
  # out <- bayesianTrajectoryWorkflow(surv_data = simO$simSurvObs, recruit_data = simO$simRecruitObs,
  #                           disturbance = simO$simDisturbance,
  #                           niters=100)
  # 
  # expect_message(
  #   compareTrajectories(
  #     out, exData = simO$exData, paramTable = simO$paramTable,
  #     simInitial = trajectoriesFromNational()),
  #   "recalculating")
             
})

# Use saved file because takes a long time. 
mod_real <- readRDS(test_path("data/test_mod_real.rds"))

mod_realb <- readRDS(test_path("data/test_mod_realb.rds"))

test_that("works with simInitial",{
  #devtools::load_all()
  # Can't compare with out disturbance in the original model
  simIni <- trajectoriesFromNational()
  
  expect_error(compareTrajectories(mod_real,
                               simInitial = simIni), "Set disturbance")
  
  
  # Works when disturbance is specified
  mod_tbl <- compareTrajectories(mod_realb, simInitial = simIni)
  
  # all components are present
  purrr::map_lgl(mod_tbl, \(x) nrow(x) > 0) %>% all() %>% 
    expect_true()
  
})

test_that("works with out simInitial", {
  
  mod_tbl <- compareTrajectories(mod_real)
  
  # sim.all is NULL when simInitial is not supplied 
  expect_null(mod_tbl$sim.all)
  
  # other components are present
  purrr::map_lgl(mod_tbl[-2], \(x) nrow(x) > 0) %>% all() %>% 
    expect_true()
  
})
