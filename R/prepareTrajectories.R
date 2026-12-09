prepareTrajectories <- function(trajs, returnSamples, useN0 = T){
  #get the lambda percentile for each id - to allow users to select extreme examples
  simSum <- trajs  %>%
    group_by(id) %>%
    summarize(MeanLam = mean(lambda,na.rm=T))
  simSum <-simSum[order(simSum$MeanLam),]
  simSum$lamPercentile <- round(100*seq(1:nrow(simSum))/nrow(simSum))
  simSum$MeanLam=NULL
  trajs <- merge(trajs,simSum)
  
  #get N0 info from trajs if useN0
  if(useN0){
    if(hasName(trajs,"N0")){
      N0 <- subset(trajs,Year==min(trajs$Year),select=c(id,PopulationName,N0)) |> group_by(PopulationName) |>
        summarize(N0 = median(N0))
    }else{
      N0 <- useN0
    }
  }else{
    N0 <- NULL
  }

  trajs <- convertTrajectories(trajs)
  
  simSum <- summarizeTrajectories(trajs, returnSamples = returnSamples, N0)
  return(simSum)
}
