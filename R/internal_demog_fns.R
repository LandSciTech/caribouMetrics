# internal functions related to caribou demographics

# Helpers for table format conversion --------------------------------------------------
#' Format trajectory tables
#'
#' @param trajectories data.frame containing trajectories created by `simulateTrajectoriesFromPosterior`
#'
#' @returns convertTrajectories: formatted tables
#' @export
#'
#' @rdname simulateTrajectoriesFromPosterior
#' 

convertTrajectories<-function(trajectories){
  #converts output from simPopsOverTime to alternate form
  #trajectories = trajectories
  if(!hasName(trajectories,"lamPercentile")){
    trajectories$lamPercentile=NA
  }
  if(!hasName(trajectories,"c")){trajectories$c=NA}

  nameChange <- data.frame(inName=c("id","lamPercentile", "Year","PopulationName","Anthro", "Fire_excl_anthro","c",
                                    "S_t", "R_t", "X_t", "N",
                                    "lambda","S_bar","R_bar","X_bar","N_bar","lambdaE_bar"),
                           outName=c("Replicate","LambdaPercentile","Year", "PopulationName","Anthro", "Fire_excl_anthro","c", 
                                     "survival","recruitment","X", "N", "lambda","Sbar","Rbar","Xbar","Nbar","lambda_bar"))
  
  if(!hasName(trajectories,"lambdaE_bar")){
    trajectories$lambdaE_bar = trajectories$lambdaE
  }
  nameChange <-subset(nameChange,is.element(inName,names(trajectories)))
  fds <- subset(trajectories, select = nameChange$inName)
  names(fds) <- nameChange$outName
  
  if(hasName(fds,"Anthro")){
    fds$AnthroID = round(fds$Anthro);fds$Fire_excl_anthroID=round(fds$Fire_excl_anthro)
  }

  fds$Timestep = as.numeric(fds$Year)
  fds$Year=as.numeric(as.character(fds$Year))
  fds <- tidyr::pivot_longer(fds, !any_of(c("Replicate","LambdaPercentile","Year","Timestep","PopulationName","AnthroID","Fire_excl_anthroID")), names_to = "MetricTypeID",
                             values_to = "Amount")
  fds$MetricTypeID <- as.character(fds$MetricTypeID)
  fds$Replicate <- paste0("x", fds$Replicate)
  
  if(!hasName(trajectories,"lamPercentile")){
    fds$LambdaPercentile=NULL
  }
  return(fds)
}

#' Get 95% prediction intervals from trajectories
#'
#' @inheritParams convertTrajectories 
#' @param returnSamples logical. Should samples table be returned as well as 
#'   summary?
#'
#' @returns summarizeTrajectories: a list containing "summary" with a summary
#'   table of trajectories and, if `returnSamples = TRUE`, "samples" with the
#'   sample table
#' @export
#' @family demography
#'
#' @rdname simulateTrajectoriesFromPosterior
summarizeTrajectories <- function(trajectories, returnSamples = TRUE, N0 = NULL){
  simSum <- trajectories  %>% 
    # better Nbar added below
    filter(MetricTypeID != "Nbar") %>%  
    summarise(.by = any_of(c("Year","PopulationName","MetricTypeID","AnthroID",
                             "Fire_excl_anthroID")),
              Mean = mean(Amount,na.rm=T), lower = quantile(Amount, 0.025,na.rm=T),
              upper = quantile(Amount, 0.975,na.rm=T),
              probViable = if(all(grepl("lambda", MetricTypeID))) mean(Amount > 0.99, na.rm = TRUE) else NA,
              median = median(Amount,na.rm=T))

  if(!is.null(N0) && !all(is.na(N0)) && "Sbar" %in% unique(simSum$MetricTypeID)){
    popSizeCT <- getPopSizeCTFromRSNbar(simSum, N0)
    by_cols <- c("Year", "PopulationName", "MetricTypeID","AnthroID", "Fire_excl_anthroID")
    by_cols <- intersect(colnames(popSizeCT), by_cols)
    simSum <- full_join(simSum, 
                        popSizeCT,
                        by = by_cols)
  } 
  
  names = data.frame(MetricTypeID = c("survival","recruitment","X", "lambda","N","c",
                                      "Sbar","Rbar","Xbar","lambda_bar"),
                     Metric = c("Adult female survival","Recruitment","Adjusted recruitment",
                                "Population growth rate","Female population size","c",
                                "Expected survival","Expected recruitment","Expected adjusted recruitment",
                                "Expected growth rate"
                     ))
  
  simSum=merge(simSum,names)
  trajectories <- merge(trajectories, names, all.x = TRUE)
  if (returnSamples){
    simBig <- list(summary = simSum, samples = trajectories)
  } else {
    simBig <- list(summary = simSum)
  }

  return(simBig)
}

#' Calculate expected population size from Rbar and Sbar
#'
#' This is a good way to show central tendency of population size since it can
#' show population size given expected rates rather than summarizing across
#' scenarios. This ignores parameter uncertainty, interannual variation, demographic stochasticity,
#' and density dependence.
#' @noRd
getPopSizeCTFromRSNbar <- function(summary, N0){
  # some pops from trajFromNatl don't have unique pop names
  ambig_pops <- nrow(distinct(summary, Year, PopulationName)) <
    nrow(select(summary, any_of(c("Year", "PopulationName", "AnthroID",
                                  "Fire_excl_anthroID"))) %>% 
           distinct())
  
  if(ambig_pops){
    # create identifier for different populations
    summary <- summary %>% 
      mutate(.by = c(Year, PopulationName, MetricTypeID), 
             PopulationName = paste0(PopulationName, "_", AnthroID, "_", Fire_excl_anthroID))
  }
  
  # using matrix allows for variation over time which is not currently present
  # using median to recover Rbar and Sbar since it seems more reliable when sd
  # is large but mean is high eg close to boundary
  Rbar_mat <- summary |> 
    filter(MetricTypeID == "Rbar") |> 
    arrange(Year) |> 
    pivot_wider(id_cols = PopulationName, names_from = Year, 
                values_from = median, names_prefix = "Rbar") |> 
    select(PopulationName, contains("Rbar")) |> 
    tibble::column_to_rownames("PopulationName") |> 
    as.matrix()
  
  Sbar_mat <- summary |> 
    filter(MetricTypeID == "Sbar") |> 
    arrange(Year) |> 
    pivot_wider(id_cols = PopulationName, names_from = Year,
                values_from = median, names_prefix = "Sbar") |> 
    select(PopulationName, contains("Sbar")) |>  
    tibble::column_to_rownames("PopulationName") |> 
    as.matrix()

  if(nrow(Sbar_mat) == 0){
    # there are no "bar" values of rates
    return(summary %>% distinct(PopulationName, Year) %>% 
             mutate(fromBarMeans = NA, MetricTypeID = "N"))
  }
  
  # make expected population size trajectory
  if(inherits(N0, "data.frame")){
    N0 <- N0 %>% select(any_of("PopulationName"), N0)
  }
  mean_sim <- simPopsOverTime(N0 = N0, 
                              R_samp = Rbar_mat,
                              S_samp = Sbar_mat, 
                              numSteps = ncol(Sbar_mat), 
                              interannualVar = FALSE, 
                              dynamicRates = TRUE, 
                              K = FALSE,
                              probOption = "continuous",
                              progress = FALSE) |> 
    mutate(time = gsub("Rbar", "", time) |> as.numeric())
  
  if(ambig_pops){
    mean_sim <- mean_sim %>%
      separate_wider_delim(id, names = c("id", "AnthroID", "Fire_excl_anthroID"),
                           delim = "_") %>% 
      mutate(across(c("AnthroID", "Fire_excl_anthroID"), as.numeric))
  }
  
  mean_sim |> 
    mutate(fromBarMeans = N, PopulationName = id, Year = time, MetricTypeID = "N") %>% 
    select(fromBarMeans, PopulationName, Year, MetricTypeID, 
           any_of(c( "AnthroID", "Fire_excl_anthroID")))

}


# Helpers for simulateObservations -----------------------------------------

#' Dynamically simulate a trajectory over time based on the national model
#' 
#' 
#' 
#' @param numYears 
#' @param covariates 
#' @param survivalModelNumber 
#' @param recruitmentModelNumber 
#' @param popGrowthTable 
#' @param recSlopeMultiplier 
#' @param sefSlopeMultiplier 
#' @param rQuantile 
#' @param sQuantile 
#' @param stepLength 
#' @param N0 
#' @param cowMult 
#' @param qMin 
#' @param qMax 
#' @param uMin 
#' @param uMax 
#' @param zMin 
#' @param zMax 
#' @param interannualVar 
#' @family demography
#' 
#' @noRd

simTrajectory <- function(numYears, covariates, survivalModelNumber = "M1",
                          recruitmentModelNumber = "M4",
                          popGrowthTable = caribouMetrics::popGrowthTableJohnsonECCC,
                          recSlopeMultiplier = 1, sefSlopeMultiplier = 1,
                          rQuantile = NULL, sQuantile = NULL,
                          stepLength = 1, N0 = 1000,cowMult=1,
                          qMin=0,qMax=0,uMin=0,uMax=0,zMin=0,zMax=0,
                          interannualVar = eval(formals(caribouPopGrowth)$interannualVar)) {
  # survivalModelNumber = "M1";recruitmentModelNumber = "M4";
  # recSlopeMultiplier=1;sefSlopeMultiplier=1;recQuantile=0.5;sefQuantile=0.5
  # stepLength=1;N0=1000
  
  if(is.null(rQuantile)||is.na(rQuantile)){rQuantile<-runif(1)}
  if(is.null(sQuantile)||is.na(sQuantile)){sQuantile<-runif(1)} 
  
  # alter coefficients
  growthTab <- popGrowthTable
  
  growthTab$Value[(growthTab$Coefficient == "Anthro") &
                    (growthTab$responseVariable == "recruitment")] <-
    recSlopeMultiplier * growthTab$Value[(growthTab$Coefficient == "Anthro") &
                                           (growthTab$responseVariable == "recruitment")]
  
  growthTab$Value[(growthTab$Coefficient == "Anthro") &
                    (growthTab$responseVariable == "femaleSurvival")] <-
    sefSlopeMultiplier * growthTab$Value[(growthTab$Coefficient == "Anthro") &
                                           (growthTab$responseVariable == "femaleSurvival")]
  
  popGrowthParsSmall <- getNationalCoefficients(
    2,
    modelVersion = "Johnson",
    survivalModelNumber = survivalModelNumber,
    recruitmentModelNumber = recruitmentModelNumber,
    populationGrowthTable = growthTab,
    useQuantiles = c(rQuantile, rQuantile)
  )
  # set quantiles for example population
  popGrowthParsSmall$coefSamples_Survival$quantiles <- sQuantile
  
  # Only use precision if included in the table for this model number for both
  # rec and surv
  usePrec <- "Precision" %in% names(popGrowthParsSmall$coefSamples_Survival$coefValues) &
    "Precision" %in% names(popGrowthParsSmall$coefSamples_Recruitment$coefValues)
  # at each time,  sample demographic rates and project, save results
  
  N0 <- unique(getN0Pars(N0))
  
  if(nrow(N0)>1){
    stop("simTrajectory expects a single value for N0.")
  }

  # sample rates with covariates from each timestep
  rateSamples <- estimateNationalRates(
    covTable = covariates,
    popGrowthPars = popGrowthParsSmall,
    ignorePrecision = !usePrec,
    returnSample = TRUE
  )[1:nrow(covariates),] # only using the first replicate but doesn't work with just 1
  
  #set bias correction term for each example population - constant over time.
  bc <- unique(subset(rateSamples,select=replicate))
  bc <- merge(bc,N0)
  bc <- addN0Variation(bc)
  nr <- nrow(bc)
  c <- compositionBiasCorrection(q=runif(nr,qMin,qMax),w=cowMult,
                                   u=runif(nr,uMin,uMax),z=runif(nr,zMin,zMax))

  popMetrics <- simPopsOverTime(bc$N0, numSteps = numYears, R_samp = rateSamples$R_bar,
                              S_samp = rateSamples$S_bar, 
                              interannualVar = interannualVar,
                              dynamicRates = TRUE,
                              stepLength = stepLength,
                              K = FALSE,
                              l_R = 1e-06,
                              c = c, 
                              progress = FALSE)
  popMetrics <- merge(popMetrics, rateSamples, by.x = "time", by.y = "scnID")
  
  popMetrics <- convertTrajectories(popMetrics)
  return(popMetrics)
}



#' Add variation to initial population size
#'
#' Applies stochastic variation to initial population size estimates (`N0`).
#' If uncertainty columns are present, a new value of `N0` is sampled for each
#' row. When `N.sd` is provided, variation is sampled from either a Poisson
#' distribution (if `N.sd = sqrt(N0)`) or a truncated Normal distribution. When
#' `N.lower` and `N.upper` are provided, variation is sampled from a Uniform
#' distribution bounded by those values. Sampled values are rounded to
#' integers and constrained to any specified lower and upper bounds.
#'
#' This function is intended to be called at the same stage of simulation and
#' projection workflows as [compositionBiasCorrection()] so that uncertainty in
#' abundance estimates is propagated through subsequent analyses.
#'
#' @param popInfo numeric, list, or data.frame. Initial population size
#'   information. Must contain an `N0` column or value. Optional columns
#'   `N.sd`, `N.lower`, and `N.upper` specify uncertainty in abundance
#'   estimates.
#' @param forceDataFrame logical. If `TRUE` and the result is numeric, return a
#'   data frame with column `N0`. Default `FALSE`.
#'
#' @return A modified version of `popInfo` with updated `N0` values. If no
#'   uncertainty columns are present, the input is returned unchanged.
#'
#' @family demography
#' @examples
#' addN0Variation(500)
#'
#' addN0Variation(data.frame(PopulationName = rep("A", 10),
#'                           N0 = 500, N.sd = 50))
#' 
#' addN0Variation(data.frame(PopulationName = rep("A", 10),
#'                           N0 = 500,
#'                           N.lower = 400,
#'                           N.upper = 600))
#'
#' @export
addN0Variation<- function(popInfo,forceDataFrame=F) {
  if(inherits(popInfo, "list")){
    popInfo = as.data.frame(popInfo)
  }
  
  if(inherits(popInfo, "data.frame")){
    testTable(popInfo, req_col_names = "N0")
    if(inherits(popInfo$N0, "data.frame")){
      popInfo <- tidyr::unnest(popInfo, N0)
    }
  }
  
  if(length(intersect(c("N.sd","N.lower"),names(popInfo)))>0){
    popInfo$mean = popInfo$N0
    if(hasName(popInfo,"N.sd")){
      if(identical(popInfo$N.sd,popInfo$mean^0.5)){
        popInfo$N0 = rpois(nrow(popInfo),lambda=popInfo$mean)
      }else{
        popInfo$N0 = rnorm(nrow(popInfo),mean=popInfo$mean,sd=popInfo$N.sd)
      }
    }else{
      popInfo$N0 <- runif(nrow(popInfo),popInfo$N.lower,popInfo$N.upper)
    }
    if(hasName(popInfo,"N.lower")){popInfo$N0=pmax(popInfo$N.lower,popInfo$N0)}
    if(hasName(popInfo,"N.upper")){popInfo$N0=pmin(popInfo$N.upper,popInfo$N0)}
    popInfo$N0 <- round(popInfo$N0)
    popInfo$N0[popInfo$N0<0] <- 0
    popInfo <- subset(popInfo,select=setdiff(names(popInfo),c("mean","N.sd","N.lower","N.upper")))
  }
  
  if(forceDataFrame & inherits(popInfo, "numeric")){
    popInfo <- data.frame(N0=popInfo)
  }
  return(popInfo)
}   

  

#Extracts N0 parameters, converts to data frame if needed, and (optionally) adds population names or checks for expected names.
getN0Pars <- function(N0,popNames = NULL){
  #N0<- unique(N0);popNames = unique(bayesianResults$parTab$PopulationName)
  if(setequal(class(N0),"numeric")|setequal(class(N0),"logical")){
    N0 <- data.frame(N0=N0)
    if(!is.null(popNames)){
      if(nrow(N0) == 1){
        popNamesDf <- data.frame(PopulationName = popNames)
        N0 <- merge(N0, popNamesDf)
      } else if(nrow(N0)== length(popNames)){
        N0$PopulationName = popNames
      }else{
        stop("N0 must have length one or the same as the PopulationNames")
      }
    }
  }
  N0 <- as.data.frame(N0)
  Nnames <- intersect(c("N0","N.sd","N.lower","N.upper","PopulationName","replicate"),names(N0))
  if(length(intersect("N0",Nnames))==0){
    return(data.frame(N0=NA))
  }
  Nuse <- subset(N0,select=Nnames)
  
  if(!hasName(N0,"N0")){
    stop("N0 column expected.")
  }

  if(is.null(popNames)){return(Nuse)}
  
  if(hasName(Nuse,"PopulationName")){
    if(!setequal(Nuse$PopulationName,popNames)){
      stop("Unexpected population names in N0.")
    }
    return(Nuse)
  }else{
    if(length(popNames) == 1){
      Nuse$PopulationName <- popNames 
      return(Nuse)
    } else {
      if(nrow(Nuse)==1){
        Nuse <- merge(Nuse,data.frame(PopulationName=popNames))
        return(Nuse)
      }
      stop("N0 must contain PopulationName when it has multiple rows.")
    }
  }
  stop("Handle this case")
}

simSurvivalData <- function(freqStartsByYear, exData, collarNumYears, collarOffTime,
                            collarOnTime, caribouYearStart,topUp = FALSE,forceMonths=FALSE) {
  #Note: If collarOffTime and collarOnTime both equal caribouYearStart simulation will be faster because we can ignore variation in number of collars at the start of each month.
  # topUp=T;caribouYearStart=4
  # for simplicity, ignore variation in survival probability among months
  #Note that the years in freqStartsByYear should be interpreted as the 12 month period that begins on the caribouYearStart month of the calendar year.
  
  options(dplyr.summarise.inform = FALSE)
  
  if(!forceMonths&&(collarOnTime==caribouYearStart)&&(collarOffTime==caribouYearStart-1)){
    nMonths = 1
  }else{
    nMonths = 12
  }
  
  survivalSeries <- subset(exData, select = c("survival", "N","Year","PopulationName","Replicate"))
  
  if(nMonths>1){
    names(survivalSeries)[names(survivalSeries)=="Year"]="CaribouYear"
    allMonths <- expand.grid(Month=seq(1:nMonths),Year=seq(min(survivalSeries$CaribouYear)-1,max(survivalSeries$CaribouYear+1)))
    allMonths <- getCaribouYear(allMonths, caribouYearStart)
    survivalSeries <- merge(survivalSeries,allMonths,all.x=T)
  }else{
    survivalSeries$Month=caribouYearStart
    survivalSeries <- getCaribouYear(survivalSeries,caribouYearStart)
  }

  initYear <- min(survivalSeries$CaribouYear)
  freqStartsByYear <- subset(freqStartsByYear,
                             (freqStartsByYear$Year >= initYear))
  freqStartsByYear$Month = collarOnTime
  #This converts from caribou year to calendar year
  if(collarOnTime<caribouYearStart){freqStartsByYear$Year=freqStartsByYear$Year+1}
  freqStartsByYear <- getCaribouYear(freqStartsByYear,caribouYearStart)
  
  survivalSeries = merge(survivalSeries,freqStartsByYear,all.x=T)
  survivalSeries$numStarts[is.na(survivalSeries$numStarts)]=0
  
  startYrs = sort(unique(freqStartsByYear$CaribouYear))
  if(collarOnTime<caribouYearStart){
    startYrs = c(startYrs,max(startYrs+1))
  }
  
  #print(freqStartsByYear)
  firstStep=T

  for (sy in startYrs) {
    #sy = startYrs[1]
    y = sy
    addedNumStarts = F
    if(nMonths==1){cMonth = caribouYearStart; prevMonth = cMonth}else{cMonth = 1; prevMonth = cMonth-1}
    if(prevMonth==0){
      prevMonth=12;prevYear=y-1      
    }else{
      prevYear = y
    }
    for (yId in seq(sy,min(sy+collarNumYears,max(survivalSeries$Year)))){
      if ((y == min(sy+collarNumYears,max(survivalSeries$Year)))&(cMonth==collarOffTime)){break}
      for(mId in 1:nMonths){
        #print(paste(sy,y,mId))
        cInfo = subset(survivalSeries,(Month==cMonth)&(Year==y))
        if(nrow(cInfo)==0){break}
        cInfo$startYr = sy
        
        if(!firstStep){
          cInfo$Prevs = NULL;cInfo$PrevsAll=NULL
          prevs = subset(cAll,(Month==prevMonth)&(Year==prevYear)&(startYr==sy)) %>%
            group_by(PopulationName, Replicate) %>%
            summarise(Prevs = sum(StartTotal,na.rm=T)-sum(MortalitiesCertain,na.rm=T))
          if((cMonth==prevMonth)&(y==prevYear)){
            prevsAll = subset(cAll,(Month==prevMonth)&(Year==prevYear)) %>%
              group_by(PopulationName, Replicate) %>%
              summarise(PrevsAll = sum(StartTotal,na.rm=T))
          }else{
            prevsAll = subset(cAll,(Month==prevMonth)&(Year==prevYear)) %>%
              group_by(PopulationName, Replicate) %>%
              summarise(PrevsAll = sum(StartTotal,na.rm=T)-sum(MortalitiesCertain,na.rm=T))
          }
          
          cInfo = merge(cInfo,prevs,all.x=T)
          cInfo = merge(cInfo,prevsAll,all.x=T)
          cInfo$Prevs[is.na(cInfo$Prevs)]=0;cInfo$PrevsAll[is.na(cInfo$PrevsAll)]=0
        }else{
          cInfo$Prevs=0;cInfo$PrevsAll=0
        }
        
        if ((y == sy+collarNumYears)&(cMonth==collarOffTime)){break}
        
        if((nMonths==12)&(collarOnTime<caribouYearStart)){yrMatch = sy+1}else{yrMatch = sy}
        
        if(!addedNumStarts&(y==sy)&(sum(cInfo$numStarts)>0)){
          if (topUp) {
            cInfo$StartTotal=pmax((cInfo$numStarts-cInfo$PrevsAll),0)
          } else {
            cInfo$StartTotal=cInfo$Prevs+cInfo$numStarts
          }
          addedNumStarts=T
          
          #print(paste(sy, y,cMonth))
          #print(cInfo)
        }else{
          if((y==sy)&!addedNumStarts){
            cInfo$StartTotal=0
          }else{
            cInfo$StartTotal=cInfo$Prevs
          }
        }

        if(any(cInfo$StartTotal[!is.na(cInfo$N)]>cInfo$N[!is.na(cInfo$N)])){
          warning("Target number of collars exceeds population size. Adjusting number of collars for consistency.")
          cInfo$StartTotal[cInfo$StartTotal>cInfo$N] = cInfo$N[cInfo$StartTotal>cInfo$N]
        }
        cInfo$MortalitiesCertain = rbinom(nrow(cInfo),cInfo$StartTotal,prob=(1-cInfo$survival^(1/nMonths)))
        if(!firstStep){
          cAll = rbind(cAll,cInfo)
        }else{
          cAll = cInfo
        }

        prevMonth = cMonth;prevYear = y;firstStep=F
        
        if(nMonths==1){
          y=y+1
        }else{
          if(cMonth==12){cMonth=1;y=y+1}else{cMonth=cMonth+1}
        }
      }
    }
  }

  simSurvs <- cAll %>%
    group_by(PopulationName, Replicate, Year, Month) %>%
    summarise(StartTotal=sum(StartTotal,na.rm=T),MortalitiesCertain=sum(MortalitiesCertain,na.rm=T), survival=mean(survival,na.rm=T))
  simSurvs$Malfunctions = 0
  simSurvs$MortalitiesUncertain = 0

  #plot(plotSurvivalSeries(simSurvs))
  if(topUp){
    if(any(simSurvs$StartTotal>max(freqStartsByYear$numStart,na.rm=T))){stop("Error in simSurvivalData: too many collars")}
  }
  if(nrow(simSurvs)==0){
    stop("TO DO: deal with no sampling case")
  }
  
  simSurvs$MortalitiesCertain[simSurvs$StartTotal==0]=NA
  simSurvs$MortalitiesUncertain[simSurvs$StartTotal==0]=NA
  simSurvs$Malfunctions[simSurvs$StartTotal==0]=NA
  
  return(ungroup(simSurvs))
}

simCalfCowRatios <- function(cowCounts, exData) {
  # assume info from only one herd
  
  recruitmentSeries <- subset(exData, select = c("recruitment", "N","Year","PopulationName","Replicate"))

  simRecruitObs <- merge(cowCounts,recruitmentSeries,all.x=T)
  
  if(any(simRecruitObs$Cows>simRecruitObs$N,na.rm=T)){
    warning("The expected number of cows in composition survey exceeds population size. Adjusting cows in survey for consistency.")
    simRecruitObs$Cows = pmin(simRecruitObs$Cows,simRecruitObs$N)
  }
  apparentCows <- simRecruitObs$Cows
  if(hasName(simRecruitObs,"UnknownAdults")){
    apparentCows = apparentCows + simRecruitObs$UnknownAdults*0.65
  }
  if(hasName(simRecruitObs,"Yearlings")){
    apparentCows = apparentCows + simRecruitObs$Yearlings*0.5
  }
  
  #apparent number of calves (M+F) from apparent number of cows using apparent recruitment rate
  # removing NAs and then putting them back to avoid warning in rbinom
  na_cows <- which(is.na(apparentCows))
  apparentCows[na_cows] <- 0

  simRecruitObs$Calves <-  rbinom(
    n = nrow(simRecruitObs), size = round(apparentCows),
    prob = simRecruitObs$recruitment
  )
  
  simRecruitObs$Calves[na_cows] <- NA_integer_
       
  simRecruitObs$recruitment = NULL;simRecruitObs$N=NULL;simRecruitObs$StartTotal=NULL
  
  simRecruitObs$Calves[simRecruitObs$Cows==0]=NA
  return(simRecruitObs)
}

# General helpers ---------------------------------------------------------

# test a popGrowthTable has the right format
testPopGrowthTable <- function(df) {
  # required columns
  missed_nms <- setdiff(
    c("responseVariable", "Coefficient", "Value"),
    colnames(df)
  )

  # need stdErr or CI
  if (!"StdErr" %in% colnames(df)) {
    missed_nms <- c(
      missed_nms,
      setdiff(c("lowerCI", "upperCI"), colnames(df))
    )
    df <- mutate(df, StdErr = NA_real_)
  } else if (!all(c("lowerCI", "upperCI") %in% colnames(df))) {
    df <- mutate(df, lowerCI = NA_real_, upperCI = NA_real_)
  }

  if (length(missed_nms) > 0) {
    stop("The model coefficient file loaded is missing the columns ",
         paste(missed_nms, collapse = ", "),
         call. = FALSE
    )
  }

  # should only give one model number in table because no method to select a mod num
  if (!is.null(df$ModelNumber)) {
    nmod <- df %>%
      group_by(.data$responseVariable) %>%
      summarise(nmod = n_distinct(.data$ModelNumber)) %>%
      pull(.data$nmod)

    if (any(nmod > 1)) {
      stop("The model coefficient file loaded contains more than one model per response variable",
           call. = FALSE
      )
    }
  }

  # add expected columns that should never change
  df <- mutate(df,
               modelVersion = "Johnson",
               ModelNumber = ifelse(.data$responseVariable == "recruitment", "M4", "M1"),
               Type = "National"
  )

  # expected values
  diff_res <- setdiff(unique(df$responseVariable),
                      unique(caribouMetrics::popGrowthTableJohnsonECCC$responseVariable))

  if (!setequal(unique(caribouMetrics::popGrowthTableJohnsonECCC$responseVariable),
                unique(df$responseVariable))) {
    stop("The model coefficient file loaded contains unrecognized responseVariable: ",
         paste(diff_res, collapse = ", "),
         call. = FALSE
    )
  }

  diff_coef <- setdiff(unique(df$Coefficient), c(
    "Intercept", "Precision",
    "Anthro", "Fire_excl_anthro"
  ))

  if (length(diff_coef) > 0) {
    stop("The model coefficient file loaded contains unrecognized Coefficient: ",
         paste(diff_coef, collapse = ", "),
         call. = FALSE
    )
  }

  testStdCI <- df %>% mutate(stdOrCI = !is.na(.data$StdErr) | (!is.na(.data$lowerCI) & !is.na(.data$upperCI)))

  if (!all(testStdCI$stdOrCI)) {
    stop("The model coefficient file loaded is missing StdErr or lowerCI and upperCI for:\n",
         "femaleSurvival: ",
         testStdCI %>% filter(!.data$stdOrCI, .data$responseVariable == "femaleSurvival") %>%
           pull(.data$Coefficient) %>% paste0(collapse = ", "), "\n",
         "recruitment: ",
         testStdCI %>% filter(!.data$stdOrCI, .data$responseVariable == "recruitment") %>%
           pull(.data$Coefficient) %>% paste0(collapse = ", "),
         call. = FALSE
    )
  }

  return(df)
}


#' Test table
#'
#' Test has expected column names and optionally that certain columns have
#' expected values
#'
#' @param df data.frame. The table to test
#' @param req_col_names character. Required column names. A vector of column
#'   names that must be present in `df`. Other columns are allowed
#' @param or_col_names character. Substitutable column names. A vector of column
#'   names - as least one of these columns must be present in `df`. Other columns are allowed.     
#' @param req_vals list.  A named list where the name is a column name and the
#'   value is a vector of required values. Values in the list and not in the
#'   column will throw an error
#' @param acc_vals list. A named list where the name is a column name and the
#'   value is vector of accepted values. Any values not in the list will throw
#'   an error.
#'
#' @return throws an error if failed otherwise invisible NULL
#'
#' @noRd
testTable <- function(df, req_col_names, or_col_names = NULL, req_vals = NULL, acc_vals = NULL, nrows = NULL){
  df_name <- deparse(substitute(df))
  missing_cols <- setdiff(req_col_names, colnames(df))
  if(length(missing_cols) > 0){
    stop(df_name, " is missing expected columns: ",
         paste0(missing_cols, collapse = ", "), call. = FALSE)
  }
  if(!is.null(or_col_names)){
    or_cols <- intersect(or_col_names,colnames(df))
    if(length(or_cols) == 0){
      stop(df_name, " is missing expected columns: ",
           paste0(or_cols, collapse = " or "), call. = FALSE)
    }
  }
  
  if(!is.null(req_vals)){
    Map(function(x, nm){
      missing_vals <- setdiff(x, df[[nm]])
      if(length(missing_vals) > 0){
        stop(df_name, "$", nm, " is missing expected values: ",
             paste0(missing_vals, collapse = ", "), call. = FALSE)
      }
    }, req_vals, names(req_vals))
  }

  if(!is.null(acc_vals)){
    Map(function(x, nm){
      wrong_vals <- setdiff(df[[nm]], x)
      if(length(wrong_vals) > 0){
        stop(df_name, "$", nm, " contains unexpected values: ",
             paste0(wrong_vals, collapse = ", "), ".\n Expected values: ",
             paste0(x, collapse = ", "), call. = FALSE)
      }
    }, acc_vals, names(acc_vals))
  }
  
  if(!is.null(nrows)){
    if(nrow(df) != nrows){
      stop(df_name, "must have ", nrows, " rows", call. = FALSE)
    }
  }
  return(invisible(NULL))
}

# saves the cached version of the initial sims to a local file so it doesn't
# need to be re-run every time you restart
savePersistentCache <- function(env = cacheEnv){
  obj_nms <- ls(envir = env)
  lapply(obj_nms, function(x){
    obj <- get(x, envir=env)
    saveRDS(obj, paste0("results/", x, ".rds"))
  })
  return(invisible())
}

#add missing and change names to make data from bboutools models useable.
convertBbouData<-function(dat,year_start=formals(bboutools::bb_fit_survival)$year_start,StartTotalMissing = NA){
  inNames <- names(dat)
  if(!hasName(dat,"Annual")){
    return(dat)
  }
  dat <- as.data.frame(dat)
  
  if(is.factor(dat$PopulationName)){pops<-levels(dat$PopulationName)}else{pops<-unique(dat$PopulationName)}
  
  dat_add <- NULL
  if(hasName(dat,"StartTotal")){
    if(is.factor(dat$Month)){months<-levels(dat$Month)}else{
      if(length(unique(dat$Month))>1){months=seq(1,12)}else{months=unique(dat$Month)}
    }
    dat_add <- expand.grid(PopulationName=pops,
                           Month=months,
                           Annual=levels(dat$Annual))
  }
  if(hasName(dat,"Cows")){
    dat_add <- expand.grid(PopulationName=pops,
                            Annual=levels(dat$Annual))
  }
  
  if(!is.null(dat_add)){
    dat <- merge(dat,dat_add,all.x=T,all.y=T, sort = FALSE)
    dat <- select(dat, any_of(inNames), everything())
  }  
  if(hasName(dat,"StartTotal")){
    #combine any duplicates
    sumVars <- intersect(names(dat),c("StartTotal","Malfunctions","Mortalities","MortalitiesUncertain","MortalitiesCertain"))
    groupVars <- setdiff(names(dat),sumVars)
    dat <- dat |> group_by(across(any_of(groupVars))) |> 
      summarize_at(sumVars,function(x){ifelse(all(is.na(x)), NA, sum(x, na.rm=TRUE))})
    dat <- as.data.frame(dat)
    dat$StartTotal[is.na(dat$StartTotal)]=StartTotalMissing 
    for(sv in sumVars){
      dat[[sv]] <- as.numeric(dat[[sv]])
    }
  }
  
  dat$newYr <-  as.numeric(as.character(dat$Annual))
  if(hasName(dat,"Month")){
    survey_mnth <- ifelse(hasName(dat,"Cows"), year_start-1, year_start)
    dat$monthCheck <- as.numeric(as.character(dat$Month))
    dat$monthCheck[is.na(dat$monthCheck)]=survey_mnth
    dat$newYr[dat$monthCheck<year_start]=
      dat$newYr[dat$monthCheck<year_start]+1
  }
  dat$Year = dat$newYr
  dat$newYr = NULL; dat$monthCheck = NULL
  
  if(hasName(dat,"CaribouYear")){
    dat <- getCaribouYear(dat,year_start)
  }
  
  return(dat)
}

setBbouNAs <- function(dat,year_start=formals(bboutools::bb_fit_survival)$year_start){
  
  dat <- getCaribouYear(dat,year_start)
  if(!hasName(dat,"PopulationName")){
    dat$PopulationName="A"
  }
  
  if(hasName(dat,"StartTotal")){
    dat$StartTotal <- as.numeric(dat$StartTotal) #all NA columns are logical, and bboutools won't accept logical
    dat$Year[is.na(dat$StartTotal)] <- dat$CaribouYear[is.na(dat$StartTotal)]
    naSet<- c('Month','MortalitiesCertain','MortalitiesUncertain')
    for (n in naSet){
      if(!hasName(dat,n)){
        dat[[n]]<-NA
      }else{
        dat[[n]][is.na(dat$StartTotal)]<-NA
      }
      dat[[n]]<-as.numeric(dat[[n]])
    }
    dat<-unique(dat)
    return(dat)
  }
  
  if(hasName(dat,"Calves")){
    dat$Calves <- as.numeric(dat$Calves)
    dat$Year[is.na(dat$Calves)]<-dat$CaribouYear[is.na(dat$Calves)]+1
    naSet <- c('Month', 'Day', 'Bulls', 'UnknownAdults', 'Yearlings', 'Cows')
    for (n in naSet){
      if(!hasName(dat,n)){
        dat[[n]]<-NA
      }else{
        dat[[n]][is.na(dat$Calves)]<-NA
      }
      dat[[n]]<-as.numeric(dat[[n]])
    }
    # dat<-unique(dat) # this was removing observations on the same day with the 
    # same numbers. I don't think we want that.
    
    return(dat)
  }
  
  stop("Expecting survival or recruitment data in bboutools form")
  
}


#' Add missing years to bboudata formatted data.
#' 
#' Add years with missing values to bboudata formatted survival or recruitment
#' data. This will cause estimated rates to be returned for those years by 
#' fitted Bayesian Models. 
#' 
#' Note the function also fills any gaps in the existing time-series, even if addYears is not specified.
#' 
#' @param dat data.frame. Survival or recruitment data in bboudata format.
#' @param addYears numeric. Vector of years to add to the data. 
#' @inheritParams bboutools::bb_fit_recruitment 
#' 
#' @inheritSection timeDefaults Interpretation of Years
#' 
#' @returns a modified version of `dat` with additional rows for added missing Years.
#' 
#' @family demography
#' 
#' @export
addMissingYears<- function(dat, addYears=c(), year_start=formals(bboutools::bb_fit_recruitment)$year_start) {
  #dat <- surv_data; addYears <- union(distYrs,surv_data$CaribouYear)
  inNames <- names(dat)
  dat <- getCaribouYear(dat,year_start)
  dat$Annual <- factor(dat$CaribouYear,levels=sort(union(dat$CaribouYear,addYears)))
  dat <- convertBbouData(dat,year_start,StartTotalMissing=NA)
  rmNames <- setdiff(names(dat),inNames)
  for(rm in rmNames){
    dat[[rm]] <- NULL
  }
  return(dat)
}

#' Get caribou year from calendar year and month
#'
#' @param x A data frame containing Year and Month columns 
#' @inheritParams bboutools::bb_fit_recruitment 
#'
#' @returns
#' A data frame with a new column added for CaribouYear
#' 
#' @inheritSection timeDefaults Interpretation of Years
#' 
#' @family demography
#' 
#' @export
getCaribouYear <- function(x,
                           year_start = formals(bboutools::bb_fit_recruitment)$year_start){
  x$CaribouYear <- x$Year
  # if(length(unique(x$Month))>1){
     cMonth <- as.numeric(as.character(x$Month))
     survey_mnth <- ifelse(hasName(x, "Cows"), year_start-1, year_start)
     cMonth[is.na(cMonth)]= survey_mnth
     x$CaribouYear[cMonth<year_start] <- x$CaribouYear[cMonth<year_start]-1
  # }
  return(x)
}


#id differences between summaries  
#' @export
compareSummaries <- function(summary1, summary2,popName,doPlot=T){
  #summary1=bbouSimTrajPrep$summary;summary2=bbouSimTrajPrep2$summary;PopName="C";doPlot=T
  
  if(doPlot){    
    summary1$type = "summary1"
    summary2$type = "summary2"
    
    allD <- rbind(summary1,summary2)
    allD <- subset(allD,(PopulationName==popName))
    base <- ggplot2::ggplot(allD,
                            ggplot2::aes(x=Year,y=Mean,ymin=lower,ymax=upper,
                                         fill=type,colour=type,group=type))+
      ggplot2::geom_line(linewidth=2, na.rm = TRUE)+
      ggplot2::geom_ribbon(alpha=0.2,colour=NA, na.rm = TRUE)+
      ggplot2::facet_wrap(~MetricTypeID, scales = "free")
    plot(base)
    
    summary2$type = NULL
  }
  names(summary2)[4:9]<-paste0(names(summary2)[4:9],"2")
  
  sumAll <- merge(summary1,summary2)
  
  sumAll$meanD <- 100*(sumAll$Mean-sumAll$Mean2)/sumAll$Mean  
  sumAll$lowerD <- 100*(sumAll$lower-sumAll$lower2)/sumAll$Mean  
  sumAll$upperD <- 100*(sumAll$upper-sumAll$upper2)/sumAll$Mean  
  sumAll$fromBarMeansD <- 100*(sumAll$fromBarMeans-sumAll$fromBarMeans2)/sumAll$fromBarMeans
  return(sumAll)
}


