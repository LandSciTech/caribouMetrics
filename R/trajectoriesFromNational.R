# this creates an environment where we can store objects that will be available
# to multiple functions/multiple function calls. Does not persist across
# sessions but it only take ~ 20s so once per session is probably ok.
# See explanation here: https://r-pkgs.org/data.html#sec-data-state
cacheEnv <- new.env(parent = emptyenv())

# Not supposed to save files to user computer on CRAN so for users the cache is
# only preserved within a session but for dev I have added this "persistent
# cache" use savePersistentCache function to update/create it after having run
# trajectoriesFromNational
if(file.exists("results/simsInitial.rds")){
  simsInitial <- readRDS( "results/simsInitial.rds")
  bayesianResults <- readRDS( "results/bayesianResults.rds")
  
  assign("simsInitial", simsInitial, envir = cacheEnv)
  assign("bayesianResults", bayesianResults, envir = cacheEnv)
}


#' Get a set of simulation results from the national demographic model
#' 
#' Simulate demographic rates based on the National demographic - disturbance model
#' If a disturbance scenario containing Years is supplied trajectories will show
#' growth of a population over time based on the National demographic - disturbance model.
#' 
#' This is a wrapper function that samples the coefficients from the National model,
#' calculates demographic rates given those coefficients and the level of
#' disturbance, projects population growth using [`caribouPopGrowth()`], and returns
#' summaries of the demographic rates. If the disturbance
#' scenario includes a Year column `trajectoriesFromNational` projects
#' population growth over time, and also returns sample demographic
#' trajectories. If year is not provided, population growth is projected for one
#' year, and sample trajectories are not returned.
#'
#' @param disturbance data frame with Anthro, Fire_excl_anthro and Year numeric
#'   columns. Anthro and Fire_excl_anthro are vectors of numbers between 0 and 100
#'   representing the percentage of the landscape covered by anthropogenic
#'   disturbance buffered by 500 m, and the percentage covered by fire that does
#'   not overlap anthropogenic disturbance.
#' @inheritParams getNationalCoefficients
#' @inheritParams caribouPopGrowth
#' @inheritParams estimateBayesianRates
#' @inheritParams trajectoriesFromSummary
#' @param returnSamples logical. If FALSE returns only summaries. If TRUE
#'   returns example trajectories as well. By default summaries are not returned
#'   unless the disturbance data provided contains a column named "Year".
#' @param numSteps numeric. Number of steps to run [`caribouPopGrowth()`] at each 
#'   disturbance level.
#' @param skipSave Do not cache a version of `trajectoriesFromNational`. Note
#'   caching is not done if any of the arguments are different from the defaults.
#' @param forceUpdate logical. If TRUE update the cache.
#'
#' @inheritSection timeDefaults Interpretation of Years
#' 
#' @return 
#' If doSummary is TRUE and disturbance contains Year a list with elements:
#'    * summary: a data.frame
#'    * samples: a data.frame providing the full range of trajectories from the model. 
#'       It is in a long format where "Amount" gives the value for 
#'       each metric in Anthro, Fire_excl_anthro, c, survival, recruitment, X, N, 
#'       lambda, Sbar, Rbar, and lambda_bar, with a row for each 
#'       combination of "MetricTypeID", "Replicate", "Year" and "LambdaPercentile" 
#'     
#' If doSummary is FALSE and disturbance contains Year a data.frame with the
#'  output from [`caribouPopGrowth()`]    
#'     
#' If disturbance does not contain Year or is NULL a list with elements:
#'    * summary: a data.frame similar to the samples described above but with metrics 
#'      c, survival, recruitment, X, lambda, Sbar, Rbar, and lambda_bar 
#'      for scenarios with Anthro from 1-100
#' 
#' @family demography
#' @export
#'
#' @examples
#' trajectoriesFromNational()
trajectoriesFromNational <- function(replicates = 1000, N0 = 1000,
                            useQuantiles  = NULL,
                            populationGrowthTable  = NULL,
                            cPars = nationalTrajectoryDefaults(),
                            interannualVar = eval(formals(caribouPopGrowth)$interannualVar),
                            disturbance = NULL,
                            skipSave = FALSE,
                            forceUpdate = FALSE,
                            doSummary = TRUE,
                            returnSamples = "default",
                            numSteps = 1) {
  # replicates=1000;N0=1000;Anthro=seq(0,100,by=1);Fire_excl_anthro=0;
  # useQuantiles =NULL

  # from trajectoriesFromAny #===========================================
  doSave <- FALSE

  hasAnthro <- is.element("iAnthro",names(cPars))
  if(!is.null(disturbance)){
    cPars <- nationalTrajectoryDefaults(cPars)
  }else{
    cPars <- getScenarioDefaults(cPars,includeMonitoring=F)
  }

  if(!skipSave){
    check <- as.list(match.call())

    saveName <- "simsInitial"

    if (length(check) == 1) {
      if (exists(saveName, envir=cacheEnv)) {
        message("Using saved object")
        return(get(saveName, envir=cacheEnv))
      } else {
        doSave <- TRUE
      }
    }
    check$forceUpdate <- NULL

    if (forceUpdate & (length(check) == 1)) {
      doSave <- TRUE
    }
  }
  hasYear <- T
  if(is.null(disturbance)){
    if(hasAnthro){
      distPars = unique(subset(cPars,select=c(iAnthro,iFire,preYears,obsYears,projYears,obsAnthroSlope,projAnthroSlope,preYears,startYear, ID)))
      first<-T
      for(r in 1:nrow(distPars)){
        #r=60
        cr <- distPars[r,]
        covariates <- simCovariates(cr$iAnthro, cr$iFire,
                                    cr$preYears+cr$obsYears + cr$projYears,
                                    cr$obsAnthroSlope, cr$projAnthroSlope,
                                    cr$obsYears + cr$preYears + 1)
        covariates$Year <- cr$startYear + covariates$time - 1
        covariates$Fire_excl_anthro=round(covariates$Fire_excl_anthro)
        covariates$distID <- cr$ID
        if(first){
          covTableObs <- covariates
          first=F
        }else{
          covTableObs <- unique(rbind(covTableObs, covariates))
        }
      }
    }else{
      if(!hasName(cPars,"Anthro")){
        covTableObs <- expand.grid(Anthro=seq(0,100,by=1),Fire_excl_anthro=0,Year=NA)
        covTableObs$Year <- covTableObs$Anthro
        hasYear <- F
      }else{
        covTableObs <- unique(subset(cPars, select = c("Year","Anthro","Fire_excl_anthro")))
      }
    }
  }else {
    if(!hasName(disturbance,"Year")){
      hasYear <- F
      disturbance$Year <- disturbance$Anthro
    }
    covTableObs <- disturbance %>% select(Year, Anthro, Fire_excl_anthro)
  }
  
  if(!hasName(covTableObs,"distID")){
    covTableObs$distID <- 1
  }
  
  ccPars = unique(subset(cPars,select=c(qMin,qMax,uMin,uMax,zMin,zMax,cowMult,correlateRates)))
  if(nrow(ccPars)>1){
    stop("Do not include more than one composition bias scenario in cPars")
  }
  
  N0 <- unique(getN0Pars(N0))
  if(nrow(N0)>1){
    stop("Specify a single initial population size or distribution of sizes for trajectories from national model.")
  }
  # original trajectoriesFromNational #============================================

  covTableObs$Total_dist <- covTableObs$Anthro + covTableObs$Fire_excl_anthro

  if (is.null(populationGrowthTable )) {
    populationGrowthTable  <- caribouMetrics::popGrowthTableJohnsonECCC
  }
  if (is.null(useQuantiles )) {
    popGrowthPars <- getNationalCoefficients(
      replicates,
      populationGrowthTable = populationGrowthTable
    )
    rateSamplesAll <- estimateNationalRates(covTable = covTableObs,
                                       popGrowthPars = popGrowthPars,
                                       returnSample = TRUE, useQuantiles = FALSE)
  } else {
    popGrowthPars <- getNationalCoefficients(
      replicates, useQuantiles = useQuantiles,
      populationGrowthTable = populationGrowthTable
    )
    rateSamplesAll <- estimateNationalRates(covTable = covTableObs,
                                       popGrowthPars = popGrowthPars,
                                       returnSample = T)
  }

  bc = unique(subset(rateSamplesAll,select=replicate));nr=nrow(bc)
  bc$c = compositionBiasCorrection(q=runif(nr,cPars$qMin,cPars$qMax),w=cPars$cowMult,u=runif(nr,cPars$uMin,cPars$uMax),
                                   z=runif(nr,cPars$zMin,cPars$zMax))
  
  bc <- merge(N0, bc)
  bc <- addN0Variation(bc)
  bc$PopulationName <- "National"
  
  rateSamplesAll$c = NULL; rateSamplesAll$N0 = NULL
  
  pars <- merge(rateSamplesAll, bc)

  if(hasYear){
    R_dat <- pars %>% select(Year, replicate, distID, R_bar) %>% 
      arrange(Year) %>% 
      pivot_wider(names_from = Year, values_from = R_bar) %>% 
      tidyr::unite("replicate", replicate, distID) %>% 
      tibble::column_to_rownames("replicate")
    S_dat <- pars %>% select(Year, replicate, distID, S_bar) %>% 
      arrange(Year) %>% 
      pivot_wider(names_from = Year, values_from = S_bar) %>% 
      tidyr::unite("replicate", replicate, distID) %>% 
      tibble::column_to_rownames("replicate")

    #TO DO: handle case where c or N0 varies among replicates
    out <- simPopsOverTime(
      bc$N0, numSteps = n_distinct(pars$Year), R_samp = R_dat,
      S_samp = S_dat, dynamicRates = TRUE, stepLength = numSteps,
      c = bc$c, interannualVar = interannualVar, 
      progress = FALSE, K = FALSE
    ) %>%  
      separate_wider_delim(id, delim = "_", names = c("replicate", "distID")) %>% 
      mutate(distID = as.integer(distID), 
             Year = as.integer(time), .keep = "unused")
    
    pars <- full_join(pars %>% select(-N0,c), out, by = c("replicate", "Year", "distID")) %>% 
      tidyr::unite("replicate", replicate, distID)
  } else {
    pars <- cbind(subset(pars,select=-c(N0,c)), 
                  caribouPopGrowth(pars$N0, R_bar = pars$R_bar,
                                   S_bar = pars$S_bar, numSteps = numSteps,
                                   K = FALSE, c = pars$c,
                                   interannualVar=interannualVar, progress = FALSE,warn=FALSE))
  }
  
  
  names(pars)[names(pars)=="replicate"]= "id"
  
  if(returnSamples == "default"){
      returnSamples <- hasYear
      if(nrow(cPars) > 1){
        returnSamples <- FALSE
      }
  } else if (!hasYear & isTRUE(returnSamples)){
    warning("returnSamples is set to FALSE when Year is not included in the disturbance scenario")
  }

  if(doSummary){
    if(!hasYear){
      # Note setting N0 to NULL skips getPopSizeCTFromRSNbar 
      simBig <- prepareTrajectories(pars, returnSamples = FALSE, N0 = NULL)
      simBig$summary$Year = NULL
      simBig$summary <- subset(simBig$summary,MetricTypeID!="N")
    }else{
      simBig <- prepareTrajectories(pars, returnSamples = returnSamples, N0 = N0)
    }
  }else {
    simBig <- pars
  }

  # Note this must be the last thing before return or the first and cached
  # results won't match
  if (doSave) {
    message("Updating cached initial simulations.")
    assign(saveName, simBig, envir = cacheEnv)
  }
  return(simBig)
}
