# Copyright 2025 His Majesty the King in Right of Canada as represented by the Minister of the Environment
# License GPL-3

#' Plot and compare Bayesian population model results
#'
#' Plot Bayesian population model results, with (optionally) the 
#' distribution of outcomes from the initial model, local observations, 
#' and true local state for comparison. 
#' 
#' `plotCompareTrajectories` and `plotTrajectories` both plot Bayesian
#' population model results over time but `plotCompareTrajectories` can to show
#' results of the whole `[bayesianScenariosWorkflow()]` including simulation of
#' observations, model fit and comparison to an initial model. See
#' `[plotTrajectories()]` the ability to show multiple sample trajectories from
#' one model
#'
#' @param modTables list. A list of model results tables created using
#'   `[compareTrajectories()]`.
#' @param metric character. Which metric to plot, if more than one, a list
#'   of plots is returned.
#' @param lowBound,highBound numeric. Lower and upper y axis limits
#' @param facetVars character. Optional. Vector of column names to facet by
#' @param labFontSize numeric. Optional. Label font size if there are not
#'   facets. Font size is 10 pt if facets are used.
#' @param legendPosition "bottom", "right", "left","top", or "none". Legend position.
#' @param breakInterval number. How many years between x tick marks?
#' @param typeLabels vector of two labels. Default c("Bayesian","initial"). Names of models to be compared.
#'
#' @return a ggplot object or list of ggplot objects if a vector of metrics
#'   was given.
#' @export
#' 
#' @family demography
#' @examples
#' scns <- getScenarioDefaults(projYears = 10, obsYears = 10,
#'                             obsAnthroSlope = 1, projAnthroSlope = 5,
#'                             collarCount = 20, cowMult = 5)
#'
#' simO <- simulateObservations(scns)
#'
#' out <- bayesianTrajectoryWorkflow(surv_data = simO$simSurvObs, recruit_data = simO$simRecruitObs,
#'                           disturbance = simO$simDisturbance,
#'                           startYear = 2014, niters=10)
#'
#' out_tbl <- compareTrajectories(out, exData = simO$exData, paramTable = simO$paramTable,
#'                            simInitial = trajectoriesFromNational())
#'
#' plotCompareTrajectories(out_tbl, metric = "Recruitment")
plotCompareTrajectories <- function(modTables, metric, lowBound = 0, highBound = 1,
                   facetVars = NULL, labFontSize = 14, legendPosition="right",breakInterval=1,
                   typeLabels = c("Bayesian","initial"),centralTendency="Mean") {
  # modTables= posteriorResult; metric = "Recruitment"; lowBound=0; highBound = 0.85
  # legendPosition="none";breakInterval=breakInterval;labFontSize=labFontSize
  # facetVars = NULL
  
  if(length(metric) > 1){
    allPlots <- lapply(metric, function(x) {
      plotCompareTrajectories(modTables, x,  lowBound, highBound, facetVars, labFontSize)
    })
    
    names(allPlots) <- metric
    return(allPlots)
  }
  
  allRes <- modTables$rr.summary.all
  obs <- modTables$obs.all
  simRange <- modTables$sim.all
  if(!is.null(simRange)&&nrow(simRange)==0){simRange=NULL}
  
  if(is.null(facetVars)&&length(unique(allRes$PopulationName))>1){
    facetVars = "PopulationName"
  }
  
  pal2 = c("#EF8A62","#67A9CF")#brewer.pal(7,"RdBu")[c(2,6)]
  
  if(!is.data.frame(allRes)){
    stop("allRes must be a data.frame not a ", class(allRes), call. = FALSE)
  }
  
  exp_param_nms <- c(
    "Adult female survival","Recruitment","Adjusted recruitment",
    "Population growth rate","Female population size","c",
    "Expected survival","Expected recruitment","Expected adjusted recruitment","Expected growth rate"
  )
  
  if(!metric %in% exp_param_nms){
    stop("metric ", metric, " is not one of the expected values: '",
         paste0(exp_param_nms, collapse = "', '"), call. = FALSE)
  }

  testTable(allRes, req_col_names = c("Year", "Metric", "Mean", 
                                      "lower", "upper","median"),
            acc_vals = list(Metric = exp_param_nms))
  
  if (is.null(facetVars)) {
    titleFontSize <- 16*labFontSize/14
    # labFontSize <- 14
  } else {
    titleFontSize <- 11
    labFontSize <- 10
    if(breakInterval==1){
      breakInterval <- 2
    }
  }

  df <- subset(allRes, allRes$Metric == metric)
  
  if (nrow(df) < 1) {
    stop("The metric: ", metric, " is not present in the data provided")
  }
  
  if (!is.null(obs)) {
    pr <- metric
    obs <- subset(obs, Metric == pr)
  }
  
  if(!is.null(simRange)){
    pr <- metric
    simRange <- subset(simRange, Metric == pr)
    if(nrow(simRange) == 0){
     simRange <- NULL  
    }
  }
  
  if (!is.null(simRange)) {
    
    df$Type <- typeLabels[1]
    simRange$Type <- typeLabels[2]
    
    missing=setdiff(facetVars,names(simRange))
    if(length(missing)>0){
      mergeBit <- unique(subset(df,select=missing))
      simRange <- merge(unique(simRange),mergeBit)
    }
    nameSel <- c(c("Year", centralTendency, "lower", "upper", "Type"), facetVars)
    df <- rbind(subset(df, select = nameSel), subset(simRange, select = nameSel))
    
    df$grp <- df$Type
    if (!is.null(facetVars)) {
      for (i in facetVars) {
        df$grp <- paste0(df$grp, df[[i]])
      }
    }
    
    dups <- df %>% count(Year, grp) %>% filter(n > 1)
    if(nrow(dups) > 0){
      warning("modTables contains duplicate observations of the same metric,",
              " year and type (eg observed or simulated). If there are multiple",
              " scenarios identify them using the facetVars")
    }
    
    x1 <- ggplot2::ggplot(df, ggplot2::aes(x = .data[["Year"]], y = .data[[centralTendency]], 
                                           fill = .data[["Type"]], col = .data[["Type"]]))
  } else {
    x1 <- ggplot2::ggplot(df, ggplot2::aes(x = .data[["Year"]], y = .data[[centralTendency]]))
  }
  x2 <- x1 + ggplot2::theme_classic() + ggplot2::xlab("Year") +
    ggplot2::ylab(metric) +
    ggplot2::geom_line(ggplot2::aes(x = .data[["Year"]], y = .data[[centralTendency]]), 
                       linewidth = 1.75) +
    ggplot2::scale_color_discrete(type=pal2, name = NULL)+
    ggplot2::theme(
      legend.position = legendPosition,
      axis.text.y = ggplot2::element_text(size = labFontSize),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, size = labFontSize),
      axis.title.x = ggplot2::element_text(size = titleFontSize, face = "bold"),
      axis.title.y = ggplot2::element_text(size = titleFontSize, face = "bold")
    ) +
    ggplot2::scale_x_continuous(breaks = seq(
      min(df$Year, na.rm = TRUE),
      max(df$Year, na.rm = TRUE), breakInterval
    ))
  
  x2 <- x2 + ggplot2::geom_ribbon(ggplot2::aes(ymin = lower,
                                               ymax = upper),
                                  show.legend = FALSE, alpha = 0.25, colour = NA
  ) +ggplot2::scale_fill_discrete(type=pal2, name = NULL)+
    ggplot2::scale_y_continuous(limits = c(
      ifelse(any(df$`Lower 95% CRI` < lowBound), NA, lowBound),
      ifelse(any(df$`Upper 95% CRI` > 1), NA, highBound)
    ))
  
  if (!is.null(obs)) {
    if(nrow(obs) > 0){
      obs$obsError <- FALSE
      obs$obsError[obs$Type == "observed"] <- TRUE
      obs <- filter(obs, !is.na(.data$Mean))
      x2 <- x2 + ggplot2::geom_point(data = obs,
                                     ggplot2::aes(x = .data[["Year"]], y = .data[[centralTendency]],
                                                  shape = .data[["obsError"]]), 
                                     col = "black", fill = "black", inherit.aes = FALSE,
                                     show.legend = TRUE) +
        ggplot2::scale_shape_manual(values = c(16, 2), 
                                    labels = c(`TRUE` = "observation", 
                                               `FALSE` = "trajectory"), 
                                    name = NULL)
    }
  }
  
  if (!is.null(facetVars)) {
    if (length(facetVars) == 2) {
      x2 <- x2 + ggplot2::facet_grid(as.formula(paste(facetVars[1], "~", facetVars[2])),
                                     labeller = "label_both")
    } else {
      x2 <- x2 + ggplot2::facet_wrap(as.formula(paste0("~", facetVars[1])),
                                     labeller = "label_value")
    }
  }
  if (grepl("growth rate",metric,fixed=T)) {
    x2 <- x2 + ggplot2::geom_hline(yintercept = 1, color = "black")
  }
  
  x2
}

#' Plot Bayesian population model trajectories
#'
#' Plot Bayesian population model results including multiple sample trajectories
#' to show variation within the model. If results include multiple populations
#' each population is shown with a different colour.
#'
#' `plotTrajectories` and `plotCompareTrajectories` both plot Bayesian
#' population model results over time but `plotTrajectories` creates a faceted
#' plot of several metrics with the ability to show sample trajectories along
#' with the overall model prediction. See `[plotCompareTrajectories]` for
#' displaying the results of `[bayesianScenariosWorkflow()]`.
#'
#' @param caribouBayesDemogMod list. Caribou Bayesian demographic model results
#'   produced by calling [bayesianTrajectoryWorkflow()],
#'   [trajectoriesFromNational()], [trajectoriesFromBayesian()], or
#'   [trajectoriesFromSummary()].
#' @param replicates integer. Number of replicate populations. Ignored if
#'   samples not included in `caribouBayesDemogMod`.
#' @param metrics character. A vector of Metrics to be included as facets
#'   in the plot.
#' @inheritParams estimateBayesianRates
#' @param multicolour_samples logical. Should sample trajectories be shown in
#'   different colours when there is only one population?
#' @param ribbon logical. Should a ribbon be plotted using the upper and lower
#'   bounds?
#' @param add_N0 logical. Should year 0 be added to plots of Female population
#'   size based on N0?
#'
#' @export
#' 
#' @family demography
#'
#' @examples
#' # trajectories from arbitrary demographic rates
#'
#' traj <- trajectoriesFromSummary(replicates = 35, N0 = 100,
#'                         Rbar = data.frame(mean = 0.19, sd = 0.23, lower = 0.13,
#'                                           upper = 0.27, Annual = 2010:2015, Year = 2010:2015,
#'                                           PopulationName = "A"),
#'                         Sbar = data.frame(mean = 0.94, sd = 0.61, lower = 0.86,
#'                                           upper = 0.98, Annual = 2010:2015, Year = 2010:2015,
#'                                           PopulationName = "A"),
#'                         Riv = data.frame(R_iv_mean = 0.36, R_iv_shape = 2),
#'                         Siv = data.frame(S_iv_mean = 0.63, S_iv_shape = 1.4),
#'                         type = "bbou")
#' plotTrajectories(traj)

plotTrajectories <- function(caribouBayesDemogMod,
                             replicates = 35,
                             metrics = c("Adult female survival","Recruitment","Adjusted recruitment",
                                         "Population growth rate","Female population size","c",
                                         "Expected survival","Expected recruitment",
                                         "Expected adjusted recruitment","Expected growth rate"), 
                             i18n = NULL, 
                             multicolour_samples = TRUE, 
                             ribbon = TRUE, 
                             add_N0 = FALSE,
                             centralTendency = "Mean"){
  if(is.null(i18n)){
    i18n <- list(t = function(x)paste0(x))
  }
  
  if(!hasName(caribouBayesDemogMod, "summary")){
    stop("caribouBayesDemogMod must contain a summary table.")
  }
  
  no_match <- setdiff(metrics, unique(caribouBayesDemogMod$summary$Metric))
  if(length(no_match) > 0){
    stop(paste0(no_match, collapse = ", "), " metrics do not match the expected metrics")
  }
  
  caribouBayesDemogMod$summary <- caribouBayesDemogMod$summary %>%
    filter(Metric %in% metrics)
  names <- caribouBayesDemogMod$summary %>% select(MetricTypeID, Metric) %>% unique()
  
  if(is.null(caribouBayesDemogMod$summary$Year)){
    caribouBayesDemogMod$summary$Year <- caribouBayesDemogMod$summary$Timestep 
  }
  
  if(add_N0){
    caribouBayesDemogMod$summary <- caribouBayesDemogMod$summary %>%
      bind_rows(
        caribouBayesDemogMod$popInfo |>
          summarise(.by = PopulationName, Mean = mean(N0),
                    median = median(N0), 
                    MetricTypeID = "N", 
                    Metric = "Female population size") |> 
          bind_rows(caribouBayesDemogMod$popInfo |>
                      summarise(.by = PopulationName, fromRates = mean(N0), 
                                MetricTypeID = "Nbar",
                                Metric = "Expected female population size")) |> 
          full_join(caribouBayesDemogMod$summary %>% 
                      summarise(.by = PopulationName, Year = min(Year) - 1), 
                    by = "PopulationName")
      ) 
  }
  
  if(length(metrics) == 1){
    base <- ggplot2::ggplot(data = caribouBayesDemogMod$summary)+
      ggplot2::ylab(metrics)
  } else {
    base <- ggplot2::ggplot(data = caribouBayesDemogMod$summary)+
      ggplot2::facet_wrap(~Metric, scales = "free") +
      ggplot2::ylab("") 
  }
  
  if(hasName(caribouBayesDemogMod,"samples")){
    caribouBayesDemogMod$samples <- caribouBayesDemogMod$samples %>%
      filter(Metric %in% metrics) %>%
      merge(names) %>%
      filter(as.numeric(as.factor(Replicate))<=replicates)
    
    if(is.null(caribouBayesDemogMod$samples$Year)){
      caribouBayesDemogMod$samples$Year <- caribouBayesDemogMod$samples$Timestep 
    }
    
    if(add_N0){
      caribouBayesDemogMod$samples <- caribouBayesDemogMod$samples %>%
        bind_rows(
          caribouBayesDemogMod$samples %>% 
            filter(Year == min(Year)) %>% 
            distinct(PopulationName, Replicate, Year = min(Year) - 1, MetricTypeID = "N") %>%
            left_join(caribouBayesDemogMod$popInfo %>% 
                        mutate(Replicate = paste0("x", id),
                               PopulationName, Amount = N0, .keep = "none"),
                      by = join_by(PopulationName, Replicate))
        )
    }
    
    if(n_distinct(caribouBayesDemogMod$summary$PopulationName) < 2 && multicolour_samples){
      proj_samp <- base+
        ggplot2::geom_line(data=caribouBayesDemogMod$samples,
                           ggplot2::aes(x=Year,y=Amount,colour=Replicate,group=Replicate,
                                        linewidth = 1), 
                           inherit.aes = FALSE)   
    } else {
      proj_samp <- base+
        ggplot2::geom_line(data=caribouBayesDemogMod$samples,
                           ggplot2::aes(x=Year,y=Amount,colour=PopulationName, 
                                        group=interaction(Replicate, PopulationName),
                                        linewidth = 1), 
                           inherit.aes = FALSE, alpha = 0.4) 
    }
  } else {
    proj_samp <- base
  }
  
  if(n_distinct(caribouBayesDemogMod$summary$PopulationName) < 2 && multicolour_samples){
    proj <- proj_samp+
      ggplot2::aes(x=Year,y=.data[[centralTendency]],ymin=lower,ymax=upper) +
      ggplot2::geom_line(colour="black",ggplot2::aes(linewidth=2))+
      ggplot2::theme(legend.position = "none")
    
    if(ribbon){
      proj <- proj +
        ggplot2::geom_ribbon(fill="grey", alpha = 0.4, colour = NA)
    }
  } else {
    proj <- proj_samp+
      ggplot2::aes(x=Year,y=.data[[centralTendency]],ymin=lower,ymax=upper, 
                   group = PopulationName, colour = PopulationName, 
                   fill = PopulationName) +
      ggplot2::geom_line(ggplot2::aes(linewidth=2))
    if(ribbon){
      proj <- proj +
        ggplot2::geom_ribbon(alpha = 0.2, colour = NA)
    }
  }
  
  proj+
    ggplot2::labs(linewidth = "Trajectory")+
    ggplot2::scale_linewidth_continuous(range = c(1, 2), breaks = c(1,2),
                                      labels = c("Plausible",
                                                stringr::str_to_sentence(centralTendency)))
  
}

