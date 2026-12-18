#' Get a set of simulation results from fitted demographic models in raw form
#'
#' This function is used inside [`trajectoriesFromBayesian()`] to simulate
#' trajectories from Bayesian model results.
#' Assumes that rec_pred and surv_pred each include the same years and
#' populations.
#' 
#' If correlateRates is true samples are rearranged so ids are ordered from lowest mean recruitment/survival 
#' (over all years) to highest mean recruitment/survival. This means that id 1 has the lowest mean 
#' survival/recruitment, and so on, making it possible to identify and select trajectories that have particularly low or high lambda.
#' 
#' @param popInfo If NA (default) predictions are made without populations size, density dependence, or demographic stochasticity. See [caribouPopGrowth()] for details.
#' @param rec_pred results returned by [bb_fit_recruitment()] or [bb_predict_calf_cow_ratio()] functions of bboutools R package, or recruit_fit returned by [estimateBayesianRates()].
#' @param surv_pred bboufit object return by [bb_fit_survival()] or [bb_predict_survival()] functions of bboutools R package, or surv_fit returned by [estimateBayesianRates()].
#' @param initYear numeric. Initial year.
#' @param correlateRates logical. Set TRUE to force correlation between mean recruitment and mean survival. 
#' @param returnExpected logical. Default FALSE. Set TRUE to return expected values of R, S, and lambda (without interannual variation). Ignored if rec_pred/surv_pred are [bb_predict_calf_cow_ratio()]/[bb_predict_survival()] results.
#' @inheritParams caribouPopGrowth
#' @param ... Other parameters passed to `caribouPopGrowth()`
#'
#' @inheritSection timeDefaults Interpretation of Years
#' 
#' @return simulateTrajectoriesFromPosterior: a data frame with results from [caribouPopGrowth()] for each set of survival/recruitment predictions.
#' 
#' @family demography
#' @export
#' 
#' @examples
#' \donttest{
#'   # Note these examples take a long time to run!
#'   mod <- estimateBayesianRates(
#'     surv_data = bboudata::bbousurv_a,
#'     recruit_data = bboudata::bbourecruit_a, 
#'     N0 = NA, return_mcmc = TRUE
#'   )
#'                            
#'   outmcmc = simulateTrajectoriesFromPosterior(popInfo=NA,mod$recruit_fit,mod$surv_fit)
#'   names(outmcmc)
#' 
#'   #get 95% prediction intervals from demographic trajectories
#'   PImcmc <- summarizeTrajectories(convertTrajectories(outmcmc))
#'   str(PImcmc, max.level = 3, give.attr = FALSE)
#' }
#' 
#'
simulateTrajectoriesFromPosterior <- function(popInfo=NA, rec_pred, surv_pred, initYear=NULL,correlateRates=FALSE,returnExpected=FALSE,c=formals(caribouPopGrowth)$c,K=FALSE,...) {
  
  
  
  if(!hasName(surv_pred, "data")){
    stop("surv_pred must have an element called 'data'")
  }
  if(!hasName(rec_pred, "data")){
    stop("rec_pred must have an element called 'data'")
  }
  
  testTable(surv_pred$data, req_col_names = c("Annual", "PopulationName"))
  testTable(rec_pred$data, req_col_names = c("Annual", "PopulationName"))
  
  inyears<-unique(c(levels(rec_pred$data$Annual),levels(surv_pred$data$Annual)))
  if(!is.null(initYear)){
    inyears<-inyears[inyears>=initYear]
  }
  
  if(length(setdiff(levels(rec_pred$data$Annual), levels(surv_pred$data$Annual))) > 0){
    warning("rec_pred and surv_pred do not contain the same years")
  }
  
  if(length(setdiff(unique(rec_pred$data$PopulationName), unique(surv_pred$data$PopulationName))) > 0){
    stop("rec_pred and surv_pred must contain the same PopulationNames")
  }
  
  if(returnExpected&&(is.element("bboufit",class(rec_pred))!=is.element("bboufit",class(surv_pred)))){
    stop("To get expected values rec_pred and surv_pred should be [bb_fit_recruitment()]/[bb_fit_survival()] results")
  }
  if(is.element("bboufit",class(rec_pred))){
    if(returnExpected){
      rec_pred <- bboutools::bb_predict_calf_cow_ratio_samples(rec_pred,year=F)
    }else{
      rec_pred <- bboutools::bb_predict_calf_cow_ratio_samples(rec_pred,year=T)
    }
  }else{
    if(!is.element("list",class(rec_pred))){
      returnExpected=F
    }
  }
  
  if(is.element("bboufit",class(surv_pred))){
    if(returnExpected){
      surv_pred <- bboutools::bb_predict_survival_samples(surv_pred,year=F)
    }else{
      surv_pred <- bboutools::bb_predict_survival_samples(surv_pred,year=T)
    }
  }

  if(is.element(NA,rec_pred$data$Annual)){
    rec_pred$data$Annual=0
    years = 0
  }else{
    years = levels(rec_pred$data$Annual)
  }
  if(is.element(NA,surv_pred$data$Annual)){
    surv_pred$data$Annual=0
  }
  
  surv_pred$data$Annual = as.numeric(as.character(surv_pred$data$Annual))
  rec_pred$data$Annual = as.numeric(as.character(rec_pred$data$Annual))  
  data_sur = surv_pred$data
  data_rec = rec_pred$data

  S_lookup = unique(subset(data_sur,select=c(Annual,PopulationName)))
  R_lookup =  unique(subset(data_rec,select=c(Annual,PopulationName)))
  
  if(!hasName(surv_pred, "samples")){
    stop("surv_pred must have an element called 'samples'")
  }
  if(!hasName(rec_pred, "samples")){
    stop("rec_pred must have an element called 'samples'")
  }
  
  if(inherits(surv_pred$samples, "mcmc.list")){
    nns <- colnames(surv_pred$samples[[1]])
    nni <- seq(1,length(nns))
    if(returnExpected){nni <- nni[grepl("bar",nns,fixed=T)]}else{nni <- nni[!grepl("bar",nns,fixed=T)]}
    for(i in 1:length(surv_pred$samples)){
      surv_pred$samples[[i]]<-surv_pred$samples[[i]][,nni]
    }
  }
  if(inherits(rec_pred$samples, "mcmc.list")){
    nns <- colnames(rec_pred$samples[[1]])
    nni <- seq(1,length(nns))
    if(returnExpected){nni <- nni[grepl("bar",nns,fixed=T)]}else{nni <- nni[!grepl("bar",nns,fixed=T)]}
    for(i in 1:length(rec_pred$samples)){
      rec_pred$samples[[i]]<-rec_pred$samples[[i]][,nni]
    }
  }
  
  if(inherits(surv_pred$samples, "mcmcarray")){
    sur = mcmcr::collapse_chains(surv_pred$samples)
  }else{
    sur2 <- as.matrix(data.table::rbindlist(lapply(surv_pred$samples, as.data.frame)))
    sur <- array(0,dim=c(1,dim(sur2)))
    sur[1,1:nrow(sur2),1:ncol(sur2)]<-sur2[1:nrow(sur2),1:ncol(sur2)]
    S_lookup = S_lookup[order(S_lookup$PopulationName,S_lookup$Annual),]
  }
  
  if(inherits(rec_pred$samples, "mcmcarray")){
    rec = mcmcr::collapse_chains(rec_pred$samples)
  }else{
    rec2 <- as.matrix(data.table::rbindlist(lapply(rec_pred$samples, as.data.frame)))
    rec <- array(0,dim=c(1,dim(rec2)))
    rec[1,1:nrow(rec2),1:ncol(rec2)]<-rec2[1:nrow(rec2),1:ncol(rec2)]
    R_lookup = R_lookup[order(R_lookup$PopulationName,R_lookup$Annual),]
  }
  
  #force correlation between mean recruitment and mean survival
  if(correlateRates){
    recMeans = matrix(0,nrow=dim(rec)[2],ncol=length(unique(R_lookup$PopulationName)))
    surMeans = matrix(0,nrow=dim(sur)[2],ncol=length(unique(S_lookup$PopulationName)))
    for(j in 1:ncol(recMeans)){
      if(length(years)>1){
        recMeans[,j] = recMeans[,j] + rowSums(rec[,,as.numeric(R_lookup$PopulationName) %in% j])
        surMeans[,j] = surMeans[,j] + rowSums(sur[,,as.numeric(S_lookup$PopulationName) %in% j])
      }else{
        recMeans[,j] = recMeans[,j] + rec[,,as.numeric(R_lookup$PopulationName) %in% j]
        surMeans[,j] = surMeans[,j] + sur[,,as.numeric(S_lookup$PopulationName) %in% j]
      }
    }
  }
  
  if(is.null(initYear)){initYear = as.numeric(as.character(years))}
  years = years[as.numeric(as.character(years))>=initYear]
  

  if(length(popInfo)>1){
    popInfo=merge(popInfo,data.frame(id=1:dim(rec)[2]))
    if(!is.element("PopulationName",names(popInfo))){popInfo$PopulationName="A"}
    popInfo <- popInfo[order(popInfo$PopulationName, popInfo$id),]
    popInfo <- addN0Variation(popInfo)  
    for(nn in setdiff(names(popInfo),c("PopulationName","id"))){
      txt  = paste0(nn," = popInfo[['",nn,"']]")
      eval(parse(text=txt))
    }
  }else{
    N0=popInfo
  }
  
  if(is.null(c)){c<-1}
  first=T
  
  for (ts in 1:length(years)) {
    #ts=1
    yr <- years[ts]
    
    S_samp <- sur[,,S_lookup$Annual %in% yr]
    R_samp <- rec[,,R_lookup$Annual %in% yr]
    
    if(is.element("numeric",class(S_samp))){S_samp<-as.matrix(S_samp,ncol=1)}
    if(is.element("numeric",class(R_samp))){R_samp<-as.matrix(R_samp,ncol=1)}
    
    if((ncol(S_samp)==0)|(ncol(R_samp)==0)){next}
    
    if(correlateRates){
      for(j in 1:ncol(recMeans)){
        R_samp[,j] =  R_samp[,j][order(recMeans[,j])]   
        S_samp[,j] =  S_samp[,j][order(surMeans[,j])]   
      }
    }
    
    if(is.null(dim(S_samp))|is.null(dim(R_samp))){
      if(!is.null(dim(R_samp))&is.null(dim(S_samp))){stop("Handle this case")}
      minDim <- min(length(S_samp),length(R_samp))
      if(minDim==0){next}
      S_samp_long <- S_samp[1:minDim]
      R_samp_long <- R_samp[1:minDim]
      #lab <- paste(levels(data_sur$PopulationName),seq(1:length(S_samp_long)))
      labs <- paste(levels(data_rec$PopulationName),seq(1:length(R_samp_long)))
    }else{
      minDim = min(dim(R_samp)[1],dim(S_samp)[1])
      if(minDim==0){next}

      S_samp <- as.matrix(S_samp[1:minDim,],ncol=ncol(S_samp))
      rownames(S_samp)=seq(1,nrow(S_samp))
      colnames(S_samp)=levels(data_sur$PopulationName)
      S_samp_long = matrix(S_samp,dimnames=list(t(outer(colnames(S_samp), rownames(S_samp), FUN=paste)), NULL))

      R_samp <- as.matrix(R_samp[1:minDim,],ncol=ncol(R_samp))
      rownames(R_samp)=seq(1:nrow(R_samp))
      colnames(R_samp)=levels(data_rec$PopulationName)
      R_samp_long = matrix(R_samp,dimnames=list(t(outer(colnames(R_samp), rownames(R_samp), FUN=paste)), NULL))
      
      labs <- matrix(rownames(R_samp_long),ncol=1)
    }
    
    if(length(N0)==1){N0=rep(N0,length(S_samp_long))}
    
    if (first) {
      out <- caribouPopGrowth(N0=N0,
                              numSteps = 1,
                              interannualVar = F,
                              R_bar = R_samp_long, S_bar = S_samp_long,c=c, l_S = 0, h_R = 1,K=K,...
      )
      out$lab <- labs 
      out$Year <- yr
      out$time <- ts
      outBit <- out
      first <- F
    } else {
      outBit <- caribouPopGrowth(outBit$N,
                                 numSteps = 1, interannualVar = F,
                                 R_bar = R_samp_long, S_bar = S_samp_long,c=c, l_S = 0, h_R = 1,K=K,...)
      
      outBit$lab <- labs
      outBit$Year <- yr
      outBit$time <- ts
      out <- rbind(out, outBit)
    }
  }

  if(min(out$Year)==0){
    out$Year=NULL
    out=merge(out,data.frame(Year=inyears))
  }
  
  for (cc in names(out)){
    #cc = "lambda"
    if(is.element("matrix",class(out[[cc]]))){
      if(dim(out[[cc]])[2]>1){
        stop("Unexpected dimensions from simulateTrajectoriesFromPosterior. Handle this error.")
      }
      out[[cc]] <- out[[cc]][,1]
    }
  }
  out[c("PopulationName", "id")] <- do.call(rbind, strsplit(out$lab, " "))
  out$id=as.numeric(out$id)
  out$time=NULL
  
  if(max(table(subset(out,select=c(Year,PopulationName,id))))>1){stop("Error in simulateTrajectoriesFromPosterior: trajectories are not uniquely identified.")}

  if(returnExpected){
    changeNames <- names(out)
    changeNames[!is.element(changeNames,c("Year","lab","id","PopulationName"))] <-
      paste0(changeNames[!is.element(changeNames,c("Year","lab","id","PopulationName"))],"_bar")
    changeNames <- gsub("_t","",changeNames,fixed=T)
    names(out) <- changeNames  
  }    
  return(out)
}


# trying a new version that uses simPopsOverTime for speed
simulateTrajectoriesFromPosterior2 <- function(popInfo=NA, rec_pred, surv_pred, initYear=NULL,correlateRates=FALSE,returnExpected=FALSE,c=formals(caribouPopGrowth)$c,K=FALSE,...) {
  
  if(!hasName(surv_pred, "data")){
    stop("surv_pred must have an element called 'data'")
  }
  if(!hasName(rec_pred, "data")){
    stop("rec_pred must have an element called 'data'")
  }
  
  testTable(surv_pred$data, req_col_names = c("Annual", "PopulationName"))
  testTable(rec_pred$data, req_col_names = c("Annual", "PopulationName"))
  
  inyears<-unique(c(levels(rec_pred$data$Annual),levels(surv_pred$data$Annual)))
  if(!is.null(initYear)){
    inyears<-inyears[inyears>=initYear]
  }
  
  if(length(setdiff(levels(rec_pred$data$Annual), levels(surv_pred$data$Annual))) > 0){
    warning("rec_pred and surv_pred do not contain the same years")
  }
  
  if(length(setdiff(unique(rec_pred$data$PopulationName), unique(surv_pred$data$PopulationName))) > 0){
    stop("rec_pred and surv_pred must contain the same PopulationNames")
  }
  
  if(returnExpected&&(is.element("bboufit",class(rec_pred))!=is.element("bboufit",class(surv_pred)))){
    stop("To get expected values rec_pred and surv_pred should be [bb_fit_recruitment()]/[bb_fit_survival()] results")
  }
  if(is.element("bboufit",class(rec_pred))){
    if(returnExpected){
      rec_pred <- bboutools::bb_predict_calf_cow_ratio_samples(rec_pred,year=F)
    }else{
      rec_pred <- bboutools::bb_predict_calf_cow_ratio_samples(rec_pred,year=T)
    }
  }else{
    if(!is.element("list",class(rec_pred))){
      returnExpected=F
    }
  }
  
  if(is.element("bboufit",class(surv_pred))){
    if(returnExpected){
      surv_pred <- bboutools::bb_predict_survival_samples(surv_pred,year=F)
    }else{
      surv_pred <- bboutools::bb_predict_survival_samples(surv_pred,year=T)
    }
  }
  
  if(is.element(NA,rec_pred$data$Annual)){
    rec_pred$data$Annual=0
    years = 0
  }else{
    years = levels(rec_pred$data$Annual)
  }
  if(is.element(NA,surv_pred$data$Annual)){
    surv_pred$data$Annual=0
  }
  
  surv_pred$data$Annual = as.numeric(as.character(surv_pred$data$Annual))
  rec_pred$data$Annual = as.numeric(as.character(rec_pred$data$Annual))  
  data_sur = surv_pred$data
  data_rec = rec_pred$data
  
  S_lookup = unique(subset(data_sur,select=c(Annual,PopulationName)))
  R_lookup =  unique(subset(data_rec,select=c(Annual,PopulationName)))
  
  if(!hasName(surv_pred, "samples")){
    stop("surv_pred must have an element called 'samples'")
  }
  if(!hasName(rec_pred, "samples")){
    stop("rec_pred must have an element called 'samples'")
  }
  
  if(inherits(surv_pred$samples, "mcmc.list")){
    nns <- colnames(surv_pred$samples[[1]])
    nni <- seq(1,length(nns))
    if(returnExpected){nni <- nni[grepl("bar",nns,fixed=T)]}else{nni <- nni[!grepl("bar",nns,fixed=T)]}
    for(i in 1:length(surv_pred$samples)){
      surv_pred$samples[[i]]<-surv_pred$samples[[i]][,nni]
    }
  }
  if(inherits(rec_pred$samples, "mcmc.list")){
    nns <- colnames(rec_pred$samples[[1]])
    nni <- seq(1,length(nns))
    if(returnExpected){nni <- nni[grepl("bar",nns,fixed=T)]}else{nni <- nni[!grepl("bar",nns,fixed=T)]}
    for(i in 1:length(rec_pred$samples)){
      rec_pred$samples[[i]]<-rec_pred$samples[[i]][,nni]
    }
  }
  
  if(inherits(surv_pred$samples, "mcmcarray")){
    sur = mcmcr::collapse_chains(surv_pred$samples)
  }else{
    sur2 <- as.matrix(data.table::rbindlist(lapply(surv_pred$samples, as.data.frame)))
    sur <- array(0,dim=c(1,dim(sur2)))
    sur[1,1:nrow(sur2),1:ncol(sur2)]<-sur2[1:nrow(sur2),1:ncol(sur2)]
    S_lookup = S_lookup[order(S_lookup$PopulationName,S_lookup$Annual),]
  }
  
  if(inherits(rec_pred$samples, "mcmcarray")){
    rec = mcmcr::collapse_chains(rec_pred$samples)
  }else{
    rec2 <- as.matrix(data.table::rbindlist(lapply(rec_pred$samples, as.data.frame)))
    rec <- array(0,dim=c(1,dim(rec2)))
    rec[1,1:nrow(rec2),1:ncol(rec2)]<-rec2[1:nrow(rec2),1:ncol(rec2)]
    R_lookup = R_lookup[order(R_lookup$PopulationName,R_lookup$Annual),]
  }
  
  #force correlation between mean recruitment and mean survival
  if(correlateRates){
    recMeans = matrix(0,nrow=dim(rec)[2],ncol=length(unique(R_lookup$PopulationName)))
    surMeans = matrix(0,nrow=dim(sur)[2],ncol=length(unique(S_lookup$PopulationName)))
    for(j in 1:ncol(recMeans)){
      if(length(years)>1){
        recMeans[,j] = recMeans[,j] + rowSums(rec[,,as.numeric(R_lookup$PopulationName) %in% j])
        surMeans[,j] = surMeans[,j] + rowSums(sur[,,as.numeric(S_lookup$PopulationName) %in% j])
      }else{
        recMeans[,j] = recMeans[,j] + rec[,,as.numeric(R_lookup$PopulationName) %in% j]
        surMeans[,j] = surMeans[,j] + sur[,,as.numeric(S_lookup$PopulationName) %in% j]
      }
      
      # do ordering across all years
      rec[,,as.numeric(R_lookup$PopulationName) %in% j] <- 
        rec[,,as.numeric(R_lookup$PopulationName) %in% j][order(recMeans[,j]), ,drop = FALSE]
      
      sur[,,as.numeric(S_lookup$PopulationName) %in% j] <- 
        sur[,,as.numeric(S_lookup$PopulationName) %in% j][order(surMeans[,j]), ,drop = FALSE]
    }
  }
  
  if(is.null(initYear)){initYear = as.numeric(as.character(years))}
  years = years[as.numeric(as.character(years))>=initYear]

  # converting to populations in rows and years in columns for use with simPopsOverTime
  sur_mat <- reshape_mcmc_matrix(sur[1, , ], S_lookup, "S")
  
  rec_mat <- reshape_mcmc_matrix(rec[1, , ], R_lookup, "R")
  
  if(length(popInfo)>1){
    popInfo=merge(popInfo,data.frame(id=1:dim(rec)[2]))
    if(!is.element("PopulationName",names(popInfo))){popInfo$PopulationName="A"}
    popInfo <- popInfo[order(popInfo$PopulationName, popInfo$id),]
    popInfo <- addN0Variation(popInfo)  %>% 
      mutate(PopulationName = paste0(PopulationName, "_", id))
    for(nn in setdiff(names(popInfo),c("PopulationName","id"))){
      txt  = paste0(nn," = popInfo[['",nn,"']]")
      eval(parse(text=txt))
    }
  }else{
    popInfo <- getN0Pars(popInfo, popNames = rownames(rec_mat))
  }
  
  if(is.null(c)){c<-1}

  out <- simPopsOverTime(N0 = popInfo %>% 
                           filter(PopulationName %in% rownames(rec_mat)),
                         R_samp = rec_mat, S_samp = sur_mat,
                         numSteps = ncol(sur_mat), dynamicRates = TRUE,
                         interannualVar = FALSE,
                         c=c, l_S = 0, h_R = 1, K = K, ...)
  
  out <- out %>% mutate(Year = gsub("R", "", time) |> as.numeric())
  
  if(min(out$Year)==0){
    out$Year=NULL
    out=merge(out,data.frame(Year=inyears))
  }
  
  for (cc in names(out)){
    #cc = "lambda"
    if(is.element("matrix",class(out[[cc]]))){
      if(dim(out[[cc]])[2]>1){
        stop("Unexpected dimensions from simulateTrajectoriesFromPosterior. Handle this error.")
      }
      out[[cc]] <- out[[cc]][,1]
    }
  }
  out[c("PopulationName", "id")] <- do.call(rbind, strsplit(out$id, "_"))
  out$id=as.numeric(out$id)
  out$time=NULL
  
  if(max(table(subset(out,select=c(Year,PopulationName,id))))>1){stop("Error in simulateTrajectoriesFromPosterior: trajectories are not uniquely identified.")}
  
  if(returnExpected){
    changeNames <- names(out)
    changeNames[!is.element(changeNames,c("Year","lab","id","PopulationName"))] <-
      paste0(changeNames[!is.element(changeNames,c("Year","lab","id","PopulationName"))],"_bar")
    changeNames <- gsub("_t","",changeNames,fixed=T)
    names(out) <- changeNames  
  }    
  return(out)
}

# converting to populations in rows and years in columns for use with simPopsOverTime
reshape_mcmc_matrix <- function(mat, lookup, col_prefix = "S") {
  n_reps <- nrow(mat)
  
  years   <- unique(lookup$Annual)
  pops    <- unique(lookup$PopulationName)
  row_ids <- paste0(rep(pops, times = n_reps), "_", 
                    rep(seq_len(n_reps), each = length(pops)))
  
  out <- matrix(
    NA_real_,
    nrow = length(row_ids),
    ncol = length(years),
    dimnames = list(row_ids, paste0(col_prefix, years))
  )
  
  dest_rows <- match(
    paste0(rep(lookup$PopulationName, each = n_reps), "_",
           rep(seq_len(n_reps), times = nrow(lookup))),
    row_ids
  )
  dest_cols <- rep(match(lookup$Annual, years), each = n_reps)
  
  out[cbind(dest_rows, dest_cols)] <- as.vector(mat)
  out
}

