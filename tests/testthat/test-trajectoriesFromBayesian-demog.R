test_that("works without disturbance", {
  mod_flc <- here::here("results/test_bbou_nodist_nomonitor.rds")
  if (file.exists(mod_flc)) {
    bbouNoDist <- readRDS(mod_flc)
  } else {
    bbouNoDist <- estimateBayesianRates(
      bboudata::bbousurv_a %>% getCaribouYear() %>% filter(CaribouYear %>% between(2010, 2015)),
      bboudata::bbourecruit_a %>% getCaribouYear() %>% filter(CaribouYear %>% between(2010, 2015)),
      N0 = NA, return_mcmc = T, niters = 3000
    )
    if(dir.exists(dirname(mod_flc))){
      saveRDS(bbouNoDist, mod_flc)
    }
  }
  
  trajNoDist <- trajectoriesFromBayesian(bbouNoDist)
  
  expect_is(trajNoDist, "list")
  
  expect_true(hasName(trajNoDist$summary, "fromRates"))
  
  pltNoDist <- plotTrajectories(trajNoDist)
  
  expect_is(pltNoDist, "ggplot2::ggplot")
  
  trajNoDistNoSum <- trajectoriesFromBayesian(bbouNoDist, doSummary = FALSE)
  
  expect_is(trajNoDistNoSum, "data.frame")
  
})

test_that("works with disturbance and N0 variation", {
  disturbance <- unique(subset(bboudata::bbourecruit_a %>% filter(Year > 2010), 
                               select = Year))
  disturbance$Anthro <- 0
  disturbance$Fire_excl_anthro <- 0
  
  mod_fld <- here::here("results/test_bbou_dist.rds")
  if (file.exists(mod_fld)) {
    bbouDist <- readRDS(mod_fld)
  } else {
    bbouDist <- estimateBayesianRates(bboudata::bbousurv_a %>% filter(Year > 2010),
                                      bboudata::bbourecruit_a %>% filter(Year > 2010),
                                      N0 = NA, return_mcmc = T, niters = 3000,
                                      disturbance = disturbance)
    if(dir.exists(dirname(mod_fld))){
      saveRDS(bbouDist, mod_fld)
    }
  }
  
  # plot works with beta model
  rec_mean_plt <- plotMeans(bbouDist, metrics = "Survival")
  
  expect_is(rec_mean_plt[[1]], "ggplot")
  
  trajDist <- trajectoriesFromBayesian(bbouDist)
  
  expect_type(trajDist, "list")
  
  pltDist <- plotTrajectories(trajDist)
  
  expect_is(pltDist, "ggplot2::ggplot")
  
  # with variation in N0
  trajDistwN0 <- trajectoriesFromBayesian(bbouDist, 
                                          N0 = data.frame(N0 = 125,
                                                          N.lower = 100,
                                                          N.upper = 150))
  
  expect_type(trajDistwN0, "list")
  
  pltDistwN0 <- plotTrajectories(trajDistwN0)
  
  expect_is(pltDistwN0, "ggplot2::ggplot")
  
  rngN0 <- trajDistwN0$samples %>% filter(MetricTypeID == "N", Year == min(Year)) %>% pull(Amount) %>% range()
  
  expect_gt(125, rngN0[1])
  expect_lt(125, rngN0[2])
})

test_that("can project into future with missing years in data", {
  bbouInformativeFile <- here::here("results/vignetteBbbouExample.rds")
  
  #Note need to remove single month of data from April 2016 in order to add simulated data in caribou year 2016.
  surv_data <- addMissingYears(bboudata::bbousurv_a %>% filter((Year > 2010)&!((Year==2016)&(Month==4))),
                               seq(2016,2022))
  recruit_data <- addMissingYears(bboudata::bbourecruit_a %>% filter(Year > 2010),
                                  seq(2016,2022))
  
  if (file.exists(bbouInformativeFile)) {
    bbouInformative <- readRDS(bbouInformativeFile)
  } else {
    bbouInformative <- estimateBayesianRates(surv_data, recruit_data,
                                             return_mcmc = TRUE)
    if (dir.exists(dirname(bbouInformativeFile))) {
      saveRDS(bbouInformative, bbouInformativeFile)
    }
  }
  
  expect_true(all(seq(2017, 2022) %in% bbouInformative$parList$Rbar$Year))
  
  bbouTraj <- trajectoriesFromBayesian(bbouInformative)
  
  expect_true(all(seq(2017, 2022) %in% unique(bbouTraj$summary$Year)))
})
