prepareTrajectories <- function(trajs, returnSamples, N0 = NULL){
  #get the lambda percentile for each id - to allow users to select extreme examples
  simSum <- trajs  %>%
    group_by(id) %>%
    summarize(MeanLam = mean(lambda,na.rm=T))
  simSum <-simSum[order(simSum$MeanLam),]
  simSum$lamPercentile <- round(100*seq(1:nrow(simSum))/nrow(simSum))
  simSum$MeanLam=NULL
  trajs <- merge(trajs,simSum)
  
  #get N0 info from trajs if available
  if(hasName(trajs,"N0")){
    N0p <- subset(trajs,Year==min(trajs$Year),select=c(id,PopulationName,N0)) |> group_by(PopulationName) |>
      summarize(N0 = median(N0))
    if(is.null(N0)){
      N0 <- N0p 
    }
  }
  #TO DO: reconsider N0 inputs argument - it is difficult to imagine a case where it makes sense to add new N0 
  #info after trajectories have been simulated, instead of using the N0 info in the trajectories.
  
  trajs <- convertTrajectories(trajs)
  
  simSum <- summarizeTrajectories(trajs, returnSamples = returnSamples, N0)
  return(simSum)
}
