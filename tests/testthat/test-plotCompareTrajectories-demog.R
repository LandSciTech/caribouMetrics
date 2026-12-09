# default input data

# Use saved file because takes a long time. 
mod <- readRDS(test_path("data/test_mod_real.rds"))

mod_tab <- suppressWarnings(compareTrajectories(mod))

param_nms <- c(
  "Adult female survival","Recruitment","Adjusted recruitment",
  "Population growth rate","Female population size",
  "Expected survival","Expected recruitment","Expected adjusted recruitment","Expected growth rate"
)

test_that("simplest plot works", {
  plotCompareTrajectories(mod_tab, metric = "Recruitment") %>% 
    expect_s3_class("ggplot")
  
  # also works with out obs or sim
  mod_tab2 <- mod_tab
  mod_tab2$obs.all <- NULL
  mod_tab2$sim.all <- NULL
  
  plotCompareTrajectories(mod_tab2, metric = "Recruitment") %>% 
    expect_s3_class("ggplot")
})

test_that("all parameters work",{
  plotCompareTrajectories(mod_tab, param_nms) %>% expect_type("list")
})

