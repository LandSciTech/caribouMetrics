test_that("works without disturbance", {
  bbouNoDist <- readRDS(test_path("data/test_bbou_nodist_nomonitor.rds"))
  
  trajNoDist <- trajectoriesFromBayesian(bbouNoDist)
  
  expect_is(trajNoDist, "list")
  
  expect_true(hasName(trajNoDist$summary, "fromBarMeans"))
  
  pltNoDist <- plotTrajectories(trajNoDist)
  
  expect_is(pltNoDist, "ggplot2::ggplot")
  
  trajNoDistNoSum <- trajectoriesFromBayesian(bbouNoDist, doSummary = FALSE)
  
  expect_is(trajNoDistNoSum, "data.frame")
  
})

test_that("works with disturbance and N0 variation", {
  bbouDist <- readRDS(test_path("data/test_bbou_dist.rds"))
  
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
  bbouInformative <- readRDS(test_path("data/vignetteBbbouExample.rds"))
  
  expect_true(all(seq(2017, 2022) %in% bbouInformative$parList$Rbar$Year))
  
  bbouTraj <- trajectoriesFromBayesian(bbouInformative)
  
  expect_true(all(seq(2017, 2022) %in% unique(bbouTraj$summary$Year)))
})
