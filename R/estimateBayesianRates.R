#' Model demographic rates from survival and recruitment surveys
#'
#' Fit Bayesian models for survival and recruitment based on boreal caribou
#' survey data. If disturbance data is provided a Beta model is fitted with
#' disturbance covariates and priors informed by national
#' demographic-disturbance relationships. If disturbance data is NULL bboutools
#' logistic models are fit with [bboutools::bb_fit_survival()] and
#' [bboutools::bb_fit_recruitment()]. In both cases the fitted the models are
#' used to estimate recruitment and survival rates and return summary tables. 
#' 
#' See `vignette("compare-bayesian-models")` for more details on the differences 
#' between the two models.
#'
#' @param surv_data dataframe. Survival data in bboudata format.
#' @param recruit_data dataframe. Recruitment data in bboudata format.
#' @param N0 number or dataframe. Optional. Initial population size(s). If NA
#'   (default) then population growth rate is \eqn{\lambda_t=S_t*(1+cR_t)/s}. If a
#'   data frame N0 column is required, and PopulationName column is required if
#'   there is more than one row. Additional (optional) variation columns will be
#'   used by [addN0Variation()].
#' @param disturbance dataframe. Optional. If provided, fit a Beta model that
#'   includes disturbance covariates.
#' @param priors list. Optional. If disturbance is NULL, this should be
#'   list(priors_survival=c(...),priors_recruitment=c(...)); see
#'   [bboutools::bb_priors_survival()] and [bboutools::bb_priors_recruitment()] for
#'   details. If disturbance is not NULL, see [betaNationalPriors()] for details.
#' @param shiny_progress logical. Should shiny progress bar be updated. Only set
#'   to TRUE if using in an app.
#' @param return_mcmc boolean. If TRUE return fitted survival and recruitment
#'   models. Default FALSE.
#' @param niters integer. The number of iterations per chain after thinning and
#'   burn-in.
#' @param nthin integer. The number of the thinning rate.
#' @param quiet logical. Whether to suppress jags model fitting console output,
#'   including progress bar
#' @param ... Other parameters passed on to [bboutools::bb_fit_survival()] and
#'   [bboutools::bb_fit_recruitment()].
#' @param i18n NULL or function. Only used in shiny app to provide translation 
#'   function for messages.
#' 
#' @inheritSection timeDefaults Interpretation of Years
#' 
#' @return 
#' If `return_mcmc` FALSE a data.frame containing mean/median survival and recruitment
#' estimates, standard deviation, upper and lower credible intervals, and
#' interannual variability distribution parameters for each population
#' projected by the Bayesian model, as well as a summary of the amount of input
#' data.
#' 
#' If `return_mcmc` is TRUE then a list with elements:
#'   * parTab: the data.frame returned when `return_mcmc` FALSE
#'   * parList:  a list of data.frames Rbar, Sbar, Siv and Riv. Sbar and Rbar 
#'     contain yearly expected survival and recruitment estimates, standard
#'     deviation, and upper and lower credible intervals for each population.
#'     Estimates will only vary by year if disturbance was provided. Siv and Riv
#'     contains interannual variability distribution parameters for each population.
#'   * surv_fit and recruit_fit: fitted model objects containing samples and 
#'     input data

#' @export
#' @family demography
#'
#' @examples
#' s_data <- rbind(bboudata::bbousurv_a, bboudata::bbousurv_b)
#' r_data <- rbind(bboudata::bbourecruit_a, bboudata::bbourecruit_b)
#' estimateBayesianRates(s_data, r_data, N0 = 500)

estimateBayesianRates <-function(surv_data, recruit_data, N0=NA, disturbance = NULL, priors = NULL, shiny_progress = FALSE,
                                return_mcmc=FALSE,i18n = NULL, niters = formals(bboutools::bb_fit_survival)$niters,
                                nthin = formals(bboutools::bb_fit_survival)$nthin,
                                quiet = TRUE, ...){
  #shiny_progress = FALSE;return_mcmc=FALSE;i18n = NULL
  
  if(!is.null(disturbance)){
    testTable(
      disturbance,
      req_col_names = c(
        "Year",
        "Anthro",
        "Fire_excl_anthro"
      )
    )
  }
  
  if(!is.null(priors) &&
     !(all(c("priors_survival", "priors_recruitment") %in% names(priors))||
     all(c("R_b0_mu", "R_b0_sd", "R_b1_mu", "R_b1_sd", "R_b2_mu",
       "R_b2_sd", "R_cv_min", "R_cv_max", "S_b0_mu", "S_b0_sd",
       "S_b1_mu", "S_b1_sd", "S_cv_min", "S_cv_max") %in% names(priors)))){
    stop(
      "priors is missing expected list elements",
      call. = FALSE
    )
  }
  
  diff_pop_nms <- setdiff(unique(surv_data$PopulationName),
                          unique(recruit_data$PopulationName))
  
  if(length(diff_pop_nms) > 0){
    warning("The populations ", paste0(diff_pop_nms, sep = ", "), 
            "are only present in one of surv_data or recruit_data.",
            "They will be removed from both.")
    surv_data <- filter(surv_data, !PopulationName %in% diff_pop_nms)
    recruit_data <- filter(recruit_data, !PopulationName %in% diff_pop_nms)
  }
  
  N0 <- getN0Pars(N0,popNames=unique(surv_data$PopulationName))
  
  if(length(N0)>1){
    #fill any gaps in the time-series to avoid errors that crop up with multiple populations sampled in different years
    surv_data <- addMissingYears(surv_data) 
    recruit_data <- addMissingYears(recruit_data)
  }

  if(is.null(i18n)){
    i18n <- list(t = function(x)paste0(x))
  }


  # MCMC settings - (bboutools default: 1000 MCMC samples from 3 chains, number of )
  nc <- 3      # number of chains
  ni <- niters * nthin   # number of samples for each chain
  nb <- ni / 2    # number of samples to discard as burnin
  
  if(!is.null(disturbance)){
    if(is.null(priors)){
      priors=betaNationalPriors()
    }
    ret <- betaMakeSummaryTable(surv_data, recruit_data, disturbance, priors, nc,nthin,ni,nb, quiet = quiet, i18n = i18n, shiny_progress = shiny_progress) 
    
    ret$parList$N0 <- merge(N0,disturbance)
    
    if(nrow(unique(subset(disturbance,select=c(-Year))))==1){
      
      rbar <- unique(subset(ret$parList$Rbar,select=c(mean,sd,lower,upper,PopulationName,Anthro,Fire_excl_anthro)))
      names(rbar)[1:4] <- c("R_bar","R_sd","R_bar_lower","R_bar_upper")
      sbar <- unique(subset(ret$parList$Sbar,select=c(mean,sd,lower,upper,PopulationName)))
      names(sbar)[1:4] <- c("S_bar","S_sd","S_bar_lower","S_bar_upper")
      ivs <- data.frame(R_iv_mean=(ret$parList$Riv$R_cv_min+ret$parList$Riv$R_cv_max)/2,R_iv_shape=NA,
                        S_iv_mean=(ret$parList$Siv$S_cv_min+ret$parList$Siv$S_cv_max)/2,S_iv_shape=NA)
      ret$parTab <- merge(merge(merge(rbar,sbar),N0),ivs)
    }else{
       ret$parTab <- merge(N0,disturbance)
    }
    return(ret)
  }
  
  surv_data <- setBbouNAs(surv_data)
  recruit_data <- setBbouNAs(recruit_data)

  if(length(unique(surv_data$Year))<5){
    stop("At least 5 years of survival data are needed to estimate interannual variation using bboutools")
  }
  
  if(length(unique(recruit_data$Year))<5){
    stop("At least 5 years of recruitment data are needed to estimate interannual variation using bboutools")
  }
  
  n_yrs_surv <- surv_data |> filter(!is.na(MortalitiesCertain)) %>% 
    count(Year, PopulationName) %>% count(PopulationName)
  n_yrs_recruit <- recruit_data|> filter(!is.na(Cows)) %>% 
    count(Year, PopulationName) %>% count(PopulationName)
  
  if(any(n_yrs_recruit$n < 2)){
    pops_drop <- filter(n_yrs_recruit, n < 2) %>% pull(PopulationName)
    recruit_data <- filter(recruit_data, !PopulationName %in% pops_drop)
    surv_data <- filter(surv_data, !PopulationName %in% pops_drop)
    
    warning("At least two years of data per population is needed to fit a model. The population: ", 
             paste0(pops_drop, collapse = ", "), 
            " has less than 2 years of recruitment data and will be excluded from the model")
  }
  
  if(any(n_yrs_surv$n < 2)){
    pops_drop <- filter(n_yrs_surv, n < 2) %>% pull(PopulationName)
    recruit_data <- filter(recruit_data, !PopulationName %in% pops_drop)
    surv_data <- filter(surv_data, !PopulationName %in% pops_drop)
    
    warning("At least two years of data per population is needed to fit a model. The population: ", 
            pops_drop %>% paste0(collapse = ", "), 
            " has less than 2 years of survival data and will be excluded from the model")
  }
  
  
  if(shiny_progress && !rlang::is_installed("shiny")){
    warning("Package shiny is not installed. Setting shiny_progress to FALSE")
    shiny_progress <- FALSE
  }
  if(shiny_progress) shiny::setProgress(0.2, message = i18n$t("Fitting survival"))

  if(hasName(priors,"priors_survival")){
    surv_fit <- bboutools::bb_fit_survival(surv_data, priors=priors$priors_survival, allow_missing = TRUE, quiet = TRUE, niters = niters, nthin = nthin, min_random_year=0, ...)
  }else{
    surv_fit <- bboutools::bb_fit_survival(surv_data, allow_missing = TRUE, quiet = TRUE, niters = niters, nthin = nthin, min_random_year=0, ...)
  }

  if(shiny_progress) shiny::setProgress(0.4, message = i18n$t("Fitting recruitment"))
  if(hasName(priors,"priors_recruitment")){
    recruit_fit <- bboutools::bb_fit_recruitment(recruit_data, priors=priors$priors_recruitment, allow_missing = TRUE, quiet = TRUE, niters = niters, nthin = nthin, min_random_year=0, ...)
  }else{
    recruit_fit <- bboutools::bb_fit_recruitment(recruit_data, allow_missing = TRUE, quiet = TRUE, niters = niters, nthin = nthin, min_random_year=0, ...)
  }
  surv_pred_bar <- bboutools::bb_predict_survival(surv_fit, year = FALSE, month = FALSE)
  rec_pred_bar <- bboutools::bb_predict_calf_cow_ratio(recruit_fit,year = FALSE)

  # summarize model output
  surv_samples <- bboutools::bb_predict_survival_samples(surv_fit, year = FALSE, month = FALSE)
  rec_samples <- bboutools::bb_predict_calf_cow_ratio_samples(recruit_fit,year = FALSE)
  
  data_sur <- surv_samples$data
  data_rec <- rec_samples$data

  # Force matrix b/c if only one it is numeric
  S_samp <- mcmcr::collapse_chains(surv_samples$samples)[, , ] %>% as.matrix()
  R_samp <- mcmcr::collapse_chains(rec_samples$samples)[, , ] %>% as.matrix()
  rownames(S_samp) <- seq(1, nrow(S_samp))
  colnames(S_samp) <- levels(data_sur$PopulationName)
  rownames(R_samp) <- seq(1:nrow(R_samp))
  colnames(R_samp) <- levels(data_rec$PopulationName)
  
  pops <- levels(data_sur$PopulationName)

  #characterize distribution of sAnnual
  x = mcmcr::collapse_chains(surv_fit$samples$sAnnual)[, , ]
  #descdist(x, discrete = FALSE)
  s_dist <- fitdistrplus::fitdist(x, "gamma", optim.method = "L-BFGS-B", lower = 0.00001)
  
  #plot(gamma_dist)
  S_annual_mean <- s_dist$estimate[1]/s_dist$estimate[2]
  S_annual_shape <- s_dist$estimate[1]
  
  x = mcmcr::collapse_chains(recruit_fit$samples$sAnnual)[, , ]
  #descdist(x, discrete = FALSE)
  r_dist <- fitdistrplus::fitdist(x, "gamma", optim.method = "L-BFGS-B", lower = 0.0001)
  #plot(r_dist)
  R_annual_mean <- r_dist$estimate[1]/r_dist$estimate[2]
  R_annual_shape <- r_dist$estimate[1]
  
  for (i in 1:length(pops)) {
    # i=2
    p <- pops[i]
    R_samp_long <- R_samp[, i]
    S_samp_long <- S_samp[, i]
    R_bar <- inv.logit(mean(logit(R_samp_long)))
    R_sd <- sd(logit(R_samp_long))
    R_qt <- quantile(R_samp_long, probs=c(0.025, 0.975))
    
    S_bar <- inv.logit(mean(logit(S_samp_long)))
    S_sd <- sd(logit(S_samp_long))
    S_qt <- quantile(S_samp_long, probs=c(0.025, 0.975))
    
    if (i == 1) {
      parTab <- data.frame(
        PopulationName = p,
        R_bar = R_bar, R_sd = R_sd, R_iv_mean = R_annual_mean,R_iv_shape = R_annual_shape, R_bar_lower = R_qt[1], R_bar_upper = R_qt[2],
        S_bar = S_bar, S_sd = S_sd, S_iv_mean = S_annual_mean,S_iv_shape = S_annual_shape, S_bar_lower = S_qt[1], S_bar_upper = S_qt[2]
      )
    } else {
      parTab <- rbind(parTab, data.frame(
        PopulationName = p,
        R_bar = R_bar, R_sd = R_sd, R_iv_mean = R_annual_mean,R_iv_shape = R_annual_shape, R_bar_lower = R_qt[1], R_bar_upper = R_qt[2],
        S_bar = S_bar, S_sd = S_sd, S_iv_mean = S_annual_mean,S_iv_shape = S_annual_shape, S_bar_lower = S_qt[1], S_bar_upper = S_qt[2]
      ))
    }
  }

  # dplyr version, not using but might want to some day...
  # R_samp %>% as_tibble(rownames = "id") %>%
  #   # move PopulationName from column name to value
  #   pivot_longer(-id, names_to = "PopulationName", values_to = "R") %>%
  #   # do the same to S and add it
  #   full_join(
  #     S_samp %>% as_tibble(rownames = "id") %>%
  #       pivot_longer(-id, names_to = "PopulationName", values_to = "S"),
  #     by = c("id", "PopulationName")
  #   ) %>%
  #   # calculate mean and sd of recruitment and survival for each pop
  #   group_by(PopulationName) %>%
  #   summarise(across(c(R, S), .fns = list(bar = \(x)inv.logit(mean(logit(x))),
  #                                         sd = \(x)sd(logit(x))))) %>%
  #   # add annual columns
  #   mutate(N0 = N0, R_iv_par = R_Annual,
  #          S_iv_par = S_Annual) %>%
  #   # reorder columns
  #   select(PopulationName, N0, matches("^R"), matches("^S"))
  
  # data amount summary
  surv_data_amt <- surv_data %>% group_by(PopulationName, Year) %>%
    summarise(nCollars = max(StartTotal)) %>%
    summarise(nCollarYears = sum(nCollars),
              nSurvYears = n_distinct(Year))
  
  recruit_data_amt <- recruit_data %>% group_by(PopulationName, Year) %>%
    summarise(nCows = sum(Cows)) %>%
    summarise(nCowsAllYears = sum(nCows),
              nRecruitYears = n_distinct(Year))
  
  data_amt <- merge(surv_data_amt, recruit_data_amt)
  nr <- nrow(parTab)
  parTab = merge(parTab,N0)
  if(nrow(parTab)>nr){stop("Unexpected rows in N0")}
  parTab = merge(parTab, data_amt)

  parList = list()
  yrs <- data.frame(Annual = intersect(as.numeric(levels(surv_fit$data$Annual)),as.numeric(levels(recruit_fit$data$Annual))))
  yrs$Year <- yrs$Annual
  parList$Rbar <- subset(parTab,select=c(R_bar,R_sd,R_bar_lower,R_bar_upper,PopulationName))
  names(parList$Rbar)[1:4] = c("mean","sd","lower","upper")
  parList$Rbar <- merge(parList$Rbar,yrs)
  parList$Sbar <- subset(parTab,select=c(S_bar,S_sd,S_bar_lower,S_bar_upper,PopulationName))
  names(parList$Sbar)[1:4] = c("mean","sd","lower","upper")
  parList$Sbar <- merge(parList$Sbar,yrs)
  parList$Siv <- subset(parTab,select=c(S_iv_mean,S_iv_shape))
  parList$Riv <- subset(parTab,select=c(R_iv_mean,R_iv_shape))
  parList$type <- "bbou"
  
  if(return_mcmc){
    if(length(unique(surv_fit$data$Month))>1){
      newYr =  surv_fit$data$Year
      newYr[(surv_fit$data$Year==surv_fit$data$Annual)&(as.numeric(as.character(surv_fit$data$Month))<formals(bboutools::bb_fit_survival)$year_start)]=
      newYr[(surv_fit$data$Year==surv_fit$data$Annual)&(as.numeric(as.character(surv_fit$data$Month))<formals(bboutools::bb_fit_survival)$year_start)]+1
      surv_fit$data$Year = newYr
    }
    return(list(parTab=parTab,parList=parList,surv_fit=surv_fit,recruit_fit=recruit_fit))
  }else{
    return(parTab)
  }
  
}
