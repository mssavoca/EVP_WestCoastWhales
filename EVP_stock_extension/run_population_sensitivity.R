# Revision 2.5: revised manuscript figures and optional single-event catastrophe experiment.
run_population_sensitivity <- function(n=1000L,seed=42L,
  horizons=c(10L,25L,50L,75L,100L),outdir="outputs/sensitivity_R_registry",
  plots=FALSE,plotdir="plots/catastrophe",save=TRUE,
  single_event_window=NULL,single_event_severities=c(.10,.20,.30),
  single_event_environment_mode="fixed") {
  stopifnot(is.logical(save),length(save)==1L,!is.na(save),n>=1,n==as.integer(n),all(horizons>=1),all(horizons==as.integer(horizons)))
  years <- max(horizons); n <- as.integer(n)
  single <- !is.null(single_event_window)
  if(single) {
    stopifnot(!save,length(single_event_window)==1L,is.finite(single_event_window),
      single_event_window>=1,single_event_window==as.integer(single_event_window),
      single_event_window<=years, length(single_event_severities)>0L,
      all(is.finite(single_event_severities)),all(single_event_severities>0 & single_event_severities<=1),
      !anyDuplicated(single_event_severities),length(single_event_environment_mode)==1L,
      single_event_environment_mode %in% c("fixed","iid","persistent"))
  }
  read <- function(f) read.csv(file.path("metadata/scenarios",paste0(f,".csv")),stringsAsFactors=FALSE)
  d <- read("stock_parameters"); d <- d[tolower(as.character(d$project_population))=="true",]
  m <- read("mortality_scenarios"); a <- read("stock_apportionment")
  q <- subset(read("experiment_settings"),experiment=="sustained")$quasi_extinction_fraction_N0
  stocks <- c("CASM","HI","MX-COW","MX-NP")
  states <- c("good","typical","bad")
  ep <- setNames(a$probability,a$stock)[stocks]
  stopifnot(all(is.finite(ep)),all(ep>=0),abs(sum(ep)-1)<1e-7,length(q)==1,all(d$N0>0),all(d$K>0))
  # Validate the original pinned apportionment if the project cache is available.
  cachefile <- "metadata/derived/entanglement_apportionment.rds"
  if(file.exists(cachefile)) {
    cache <- readRDS(cachefile)
    stopifnot(requireNamespace("ApportionMnStocks",quietly=TRUE),
      identical(utils::packageDescription("ApportionMnStocks")$RemoteSha,cache$sha),
      all(a$commit_sha==cache$sha),max(abs(ep-cache$prob[stocks]))<1e-7)
  } else warning("Using saved apportionment CSV; original cache not available for verification.")
  warning("Vessel strike allocation uses provisional entanglement geography.")
  # One registry row per treatment; preserve legacy anthropogenic mortality rows.
  rows <- function(src) m[m$source==src, , drop=FALSE]
  ee_tab <- rows("entanglement"); vv_tab <- rows("vessel_strike")
  cl <- rows("climate"); sc <- rows("scaling"); ca <- rows("catastrophe")
  for(tab in list(ee_tab,vv_tab,ca))
    stopifnot(nrow(tab)>0,!anyNA(tab$mortality_state),!anyDuplicated(tab$mortality_state))
  stopifnot(nrow(cl)>0,!anyDuplicated(cl[,c("mortality_state","environment_mode")]),
    all(cl$environment_mode %in% c("fixed","iid","persistent")),
    !anyDuplicated(ca[,c("recurrence_years","severity")]),
    all(is.finite(ca$severity)),all(ca$severity>=0 & ca$severity<=1),
    all(ca$recurrence_years>=1),
    all((ca$severity>0)==is.finite(ca$recurrence_years)),
    sum(ca$severity==0 & is.infinite(ca$recurrence_years))==1)
  # Cross source-specific scaling rows; shared legacy rows add diagonal
  # treatments without duplicating any already present in the factorial.
  es <- rows("scaling_entanglement"); vs <- rows("scaling_strike")
  for(tab in list(sc,es,vs)) {
    stopifnot(!anyNA(tab$mortality_state),!anyDuplicated(tab$mortality_state),
      all(is.finite(tab$alpha)),all(tab$alpha>=0),!anyDuplicated(tab$alpha))
  }
  if(nrow(es)>0L || nrow(vs)>0L) {
    stopifnot(nrow(es)>0L,nrow(vs)>0L,0 %in% es$alpha,0 %in% vs$alpha)
    pairs <- expand.grid(alpha_entanglement=es$alpha,alpha_strike=vs$alpha,
      KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  } else {
    stopifnot(nrow(sc)>0L)
    pairs <- data.frame(alpha_entanglement=numeric(),alpha_strike=numeric())
  }
  pairs <- unique(rbind(pairs,data.frame(alpha_entanglement=sc$alpha,alpha_strike=sc$alpha)))
  if(single) {
    # Focused 108-scenario experiment: retain original reference distributions,
    # but exactly one catastrophe is scheduled uniformly in years 1:window.
    stopifnot(all(single_event_severities %in% ca$severity))
    ee_tab <- ee_tab[match(c("good","bad"),ee_tab$mortality_state),,drop=FALSE]
    vv_tab <- vv_tab[match(c("good","bad"),vv_tab$mortality_state),,drop=FALSE]
    stopifnot(!anyNA(ee_tab$mortality_state),!anyNA(vv_tab$mortality_state))
    cl <- cl[cl$environment_mode==single_event_environment_mode &
      cl$mortality_state %in% states,,drop=FALSE]
    stopifnot(nrow(cl)==3L)
    pairs <- pairs[pairs$alpha_strike==0 & pairs$alpha_entanglement %in% c(0,.5,1),,drop=FALSE]
    stopifnot(nrow(pairs)==3L)
    ca <- ca[match(c(0,sort(single_event_severities)),ca$severity),,drop=FALSE]
    ca$recurrence_years <- Inf  # not a recurring process
    ca$mortality_state <- c("none",paste0("single_",100*ca$severity[-1],"pct"))
    d <- d[d$stock %in% c("HI","MX-COW","CASM"),,drop=FALSE]
    stopifnot(nrow(d)==3L)
  }
  pairs$alpha <- ifelse(pairs$alpha_entanglement==pairs$alpha_strike,
    pairs$alpha_entanglement,NA_real_)
  pairs$scaling_state <- paste0("ent_",pairs$alpha_entanglement,"__strike_",pairs$alpha_strike)
  old <- match(pairs$alpha,sc$alpha)
  pairs$scaling_state[!is.na(old)] <- sc$mortality_state[old[!is.na(old)]]
  zero_a <- which(pairs$alpha_entanglement==0 & pairs$alpha_strike==0)
  stopifnot(length(zero_a)==1L)
  hz <- data.frame(recurrence_years=ca$recurrence_years,severity=ca$severity,
                   catastrophe_state=ca$mortality_state)
  grid <- do.call(rbind,lapply(seq_len(nrow(pairs)),function(j)
    transform(hz,alpha_entanglement=pairs$alpha_entanglement[j],
      alpha_strike=pairs$alpha_strike[j],alpha=pairs$alpha[j],
      scaling_state=pairs$scaling_state[j])))
  J <- nrow(grid); H <- nrow(hz)
  zero_h <- which(hz$severity==0)
  e_names <- ee_tab$mortality_state; v_names <- vv_tab$mortality_state
  set.seed(seed)
  u <- matrix(runif(n*years),n,years); keep <- matrix(runif(n*years),n,years)
  envs <- vector("list",nrow(cl))
  for(j in seq_len(nrow(cl))) {
    z <- cl[j,]; p <- as.numeric(unlist(z[c("p_good","p_typical","p_bad")]))
    stopifnot(all(is.finite(p)),all(p>=0),abs(sum(p)-1)<1e-8,
      is.finite(z$persistence),z$persistence>=0,z$persistence<=1)
    if(z$environment_mode=="fixed") {
      stopifnot(z$fixed_state %in% states)
      ix <- match(z$fixed_state,states); state <- matrix(ix,n,years)
      p <- as.numeric(seq_along(states)==ix)
    } else {
      cp <- cumsum(p); sampled <- 1L+(u>=cp[1])+(u>=cp[2]); state <- sampled
      rho <- if(z$environment_mode=="iid") 0 else z$persistence
      if(years>1 && rho>0) for(t in 2:years)
        state[,t] <- ifelse(keep[,t]<rho,state[,t-1],sampled[,t])
    }
    envs[[j]] <- list(state=state,p=p)
  }
  draw <- function(z) {
    stopifnot(nrow(z)==1,z$normal_sd>0,z$min<=z$max,z$min>=0,
      all(is.finite(c(z$min,z$max,z$normal_location,z$normal_sd))))
    if(z$min==z$max) x <- rep(round(z$min),n*years) else
      x <- round(qnorm(runif(n*years,pnorm(z$min,z$normal_location,z$normal_sd),
        pnorm(z$max,z$normal_location,z$normal_sd)),z$normal_location,z$normal_sd))
    vapply(x,function(k) as.numeric(rmultinom(1,k,ep)),numeric(4))
  }
  ee <- setNames(lapply(seq_len(nrow(ee_tab)),function(j) draw(ee_tab[j,])),e_names)
  vv <- setNames(lapply(seq_len(nrow(vv_tab)),function(j) draw(vv_tab[j,])),v_names)
  records <- list(); k <- 0L
  for(i in seq_len(nrow(d))) {
    z <- d[i,]; ix <- match(z$stock,stocks); N0 <- z$N0; K <- z$K
    rvec <- as.numeric(unlist(z[paste0("r_",states)]))
    hu <- matrix(runif(n*years),n,years)
    if(single) event_year <- 1L+floor(hu[,1L]*single_event_window)
    for(cj in seq_len(nrow(cl))) {
      p <- cl$mortality_state[cj]; mode <- cl$environment_mode[cj]; probs <- envs[[cj]]$p
      r <- matrix(rvec[envs[[cj]]$state],n,years)
      for(ent in e_names) for(strike in v_names) {
        mort <- if(ent==strike) ent else paste(ent,strike,sep="__")
        e <- matrix(ee[[ent]][ix,],n,years); v <- matrix(vv[[strike]][ix,],n,years)
        N <- minimum <- matrix(N0,n,J); ed <- vd <- cd <- matrix(0,n,J)
        # Each column is a matched treatment; same mortality and catastrophe uniforms.
        for(t in seq_len(years)) {
          available <- pmax(N+r[,t]*N*(1-N/K),0)
          factor_e <- sweep(N/N0,2,grid$alpha_entanglement,"^")
          factor_v <- sweep(N/N0,2,grid$alpha_strike,"^")
          E <- e[,t]*factor_e; V <- v[,t]*factor_v; total <- E+V
          cap <- pmin(available/ifelse(total>0,total,1),1)
          E <- E*cap; V <- V*cap
          remaining <- pmax(available-E-V,0)
          event <- if(single) outer(event_year==t,grid$severity>0,"&") else
            outer(hu[,t],1/grid$recurrence_years,"<")
          C <- sweep(remaining*event,2,grid$severity,"*")
          N <- remaining-C
          ed <- ed+E; vd <- vd+V; cd <- cd+C
          minimum <- pmin(minimum,N)
          stopifnot(all(N>=0),all(is.finite(N)))
          if(!t %in% horizons) next
          nocat <- N[,rep(seq(zero_h,J,by=H),each=H),drop=FALSE]
          constant <- N[,rep(seq_len(H)+(zero_a-1L)*H,nrow(pairs)),drop=FALSE]
          qq <- apply(N,2,quantile,c(.1,.5,.9))
          k <- k+1L
          records[[k]] <- cbind(data.frame(stock=z$stock,environment=p,environment_mode=mode,
            mortality=mort,entanglement_state=ent,strike_state=strike,
            entanglement_reference=ee_tab$normal_location[match(ent,e_names)],
            strike_reference=vv_tab$normal_location[match(strike,v_names)],
            p_good=probs[1],p_typical=probs[2],p_bad=probs[3],persistence=cl$persistence[cj]),
            grid,data.frame(horizon=t,replicates=n,
            q10=qq[1,],median_abundance=qq[2,],q90=qq[3,],median_relative=qq[2,]/N0,
            annualized_median_growth_pct=ifelse(qq[2,]>0,100*((qq[2,]/N0)^(1/t)-1),NA_real_),
            mean_annualized_growth_pct=100*colMeans((N/N0)^(1/t)-1),
            quasi_extinction_risk=colMeans(minimum<=q*N0),extinction_risk=colMeans(minimum<=0),
            decline50=colMeans(N<=.5*N0),mean_entanglement_deaths=colMeans(ed),
            mean_strike_deaths=colMeans(vd),mean_catastrophe_deaths=colMeans(cd),
            mean_paired_catastrophe_loss=colMeans(nocat-N),
            mean_paired_scaling_difference=colMeans(N-constant)))
        }
      }
    }
  }
  result <- do.call(rbind,records)
  stopifnot(nrow(result)==nrow(d)*nrow(cl)*length(e_names)*length(v_names)*J*length(unique(horizons)),
    all(abs(result$mean_paired_catastrophe_loss[result$severity==0])<1e-7),
    all(abs(result$mean_paired_scaling_difference[
      result$alpha_entanglement==0 & result$alpha_strike==0])<1e-7),
    !anyDuplicated(result[,c("stock","environment","environment_mode","entanglement_state",
      "strike_state","alpha_entanglement","alpha_strike","recurrence_years","severity","horizon")]))
  if(single) {
    result$catastrophe_process <- "single_uniform"
    result$event_window <- single_event_window
  }
  if(save) {
    dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
    write.csv(result,file.path(outdir,"sensitivity_summary.csv"),row.names=FALSE)
    write.csv(cl,file.path(outdir,"environment_profiles.csv"),row.names=FALSE)
    write.csv(m,file.path(outdir,"scenario_registry.csv"),row.names=FALSE)
    write.csv(data.frame(seed=seed,replicates=n,quasi_extinction_fraction=q,
      engine="R"),file.path(outdir,"sensitivity_settings.csv"),row.names=FALSE)
  }
  # No automatic sensitivity figures. Retain the old arguments for
  # backward compatibility; they do not enable bulk plot generation.
  if(isTRUE(plots)) message("Sensitivity run completed. Call plot_sensitivity_surface_3d() explicitly for a requested figure.")
  invisible(result)
}


# Presentation labels only: retain raw registry keys for reproducibility.
.evp_label <- function(key,value) {
  map <- switch(key,
    stock=c(HI="Hawaii",`MX-COW`="Mexico",CASM="Central America",`MX-NP`="Mexico-North Pacific"),
    environment=c(good="Favorable",typical="Typical",bad="Unfavorable"),
    entanglement_state=c(good="Improved",typical="Typical",bad="Heightened"),
    strike_state=c(good="Improved",typical="Typical",bad="Heightened"),
    mortality=c(good="Improved",typical="Typical",bad="Heightened"),
    alpha=c(`0`="Density independent",`0.5`="Partial density dependence",`1`="Proportional density dependence"),
    NULL)
  out <- as.character(value)
  if(!is.null(map)) {
    idx <- match(out,names(map)); ok <- !is.na(idx)
    out[ok] <- unname(map[idx[ok]])
  }
  out
}
.evp_beta_legend <- expression(
  paste("Density independent (",beta," = 0)"),
  paste("Partial density dependence (",beta," = 0.5)"),
  paste("Proportional density dependence (",beta," = 1)"))
.evp_filter_label <- function(k,v) {
  nm <- switch(k,stock="Population",environment="Environment",
    environment_mode="Environmental process",entanglement_state="Entanglement mortality",
    strike_state="Vessel-strike mortality",mortality="Anthropogenic mortality",
    alpha="Shared beta",alpha_entanglement="Entanglement beta",
    alpha_strike="Vessel-strike beta",horizon="Years",
    recurrence_years="Mean catastrophe recurrence (years)",
    severity="Catastrophe intensity",k)
  val <- if(k %in% c("alpha","alpha_entanglement","alpha_strike")) as.character(v) else .evp_label(k,v)
  paste(nm,val,sep=" = ")
}

# Select Matt's 108 no-catastrophe combinations from the COMPLETE simulation.
# Choose exactly one environmental annual process; fixed matches sustained productivity.
# This function never pools stochastic and fixed environments or modifies the full data.
summarize_management_scenarios <- function(result,environment_mode="fixed",
  outdir="outputs/sensitivity_R_registry",save=TRUE) {
  stopifnot(environment_mode %in% c("fixed","iid","persistent"),length(environment_mode)==1L)
  keys <- c("stock","environment","entanglement_state","strike_state",
            "alpha_entanglement","alpha_strike","horizon")
  stopifnot(all(c(keys,"environment_mode","severity","recurrence_years") %in% names(result)))
  target <- c("HI","MX-COW","CASM")
  d <- subset(result,stock %in% target & environment %in% c("good","typical","bad") &
    entanglement_state %in% c("good","bad") & strike_state %in% c("good","bad") &
    alpha_entanglement %in% c(0,.5,1) & alpha_strike==0 &
    severity==0 & is.infinite(recurrence_years))
  d <- d[!is.na(d$environment_mode) & d$environment_mode==environment_mode,,drop=FALSE]
  h <- sort(unique(result$horizon))
  expected <- expand.grid(stock=target,environment=c("good","typical","bad"),
    entanglement_state=c("good","bad"),strike_state=c("good","bad"),
    alpha_entanglement=c(0,.5,1),alpha_strike=0,horizon=h,
    KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  if(!length(h) || anyDuplicated(d[,keys]) || nrow(d)!=nrow(expected) ||
     nrow(merge(d[,keys],expected,by=keys))!=nrow(expected))
    stop("Incomplete or duplicated 108-scenario grid. Verify that the independent-exponent registry was used and rerun the full simulation.")
  d <- d[order(match(d$stock,target),match(d$environment,c("good","typical","bad")),
    match(d$strike_state,c("good","bad")),match(d$entanglement_state,c("good","bad")),
    d$alpha_entanglement,d$horizon),,drop=FALSE]
  d$population <- .evp_label("stock",d$stock)
  d$environment_label <- .evp_label("environment",d$environment)
  d$vessel_strike_mortality <- .evp_label("strike_state",d$strike_state)
  d$entanglement_mortality <- .evp_label("entanglement_state",d$entanglement_state)
  d$beta_entanglement <- d$alpha_entanglement
  d$beta_strike <- d$alpha_strike
  d$entanglement_density_dependence <- .evp_label("alpha",d$beta_entanglement)
  d$strike_density_dependence <- .evp_label("alpha",d$beta_strike)
  # Stable figure/panel IDs follow the agreed management figure order.
  d$figure <- 3L*(2L*(match(d$strike_state,c("good","bad"))-1L)+
    match(d$entanglement_state,c("good","bad"))-1L)+match(d$beta_entanglement,c(0,.5,1))
  d$panel <- 3L*(match(d$stock,target)-1L)+match(d$environment,c("good","typical","bad"))
  d <- d[order(d$figure,d$panel,d$horizon),,drop=FALSE]
  first <- c("figure","panel","population","environment_label","vessel_strike_mortality","entanglement_mortality",
             "beta_strike","beta_entanglement","strike_density_dependence","entanglement_density_dependence","horizon")
  d <- d[,c(first,setdiff(names(d),first)),drop=FALSE]
  rownames(d) <- NULL
  if(save) {
    dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
    write.csv(d,file.path(outdir,paste0("management_summary_",environment_mode,".csv")),row.names=FALSE)
  }
  message("Selected 108 scenarios across ",length(h)," reporting horizons (",nrow(d)," rows).")
  invisible(d)
}

# Explicit focused plot only: one three-page PDF, one page per population.
# Columns = environmental conditions; rows = vessel-strike mortality;
# color = entanglement beta; line type = entanglement mortality intensity.
# Use actual simulated horizon points, not reconstructed yearly trajectories.
plot_management_comparison <- function(result,environment_mode="fixed",
  metric="median_abundance",plotdir="plots/sensitivity",file=NULL) {
  d <- summarize_management_scenarios(result,environment_mode=environment_mode,save=FALSE)
  allowed <- c("median_abundance","median_relative","mean_annualized_growth_pct",
               "quasi_extinction_risk","extinction_risk","decline50")
  stopifnot(metric %in% allowed,metric %in% names(d),all(is.finite(d[[metric]])))
  if(length(unique(d$horizon))<2L) stop("Plot requires at least two reporting horizons.")
  if(is.null(file)) file <- paste0("management_",metric,"_",environment_mode,".pdf")
  if(dirname(file)==".") file <- file.path(plotdir,file)
  dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
  risk <- metric %in% c("quasi_extinction_risk","extinction_risk","decline50")
  ylabel <- switch(metric,median_abundance="Median population abundance (whales)",
    median_relative="Median abundance / initial abundance",
    mean_annualized_growth_pct="Mean annualized population growth (%)",
    quasi_extinction_risk="Quasi-extinction probability",
    extinction_risk="Extinction probability",decline50="Probability of terminal decline >= 50%")
  colors <- c("#345E80","#927331","#A62F33")
  betas <- c(0,.5,1)
  grDevices::pdf(file,width=12,height=8,onefile=TRUE)
  on.exit(grDevices::dev.off(),add=TRUE)
  for(pop in c("HI","MX-COW","CASM")) {
    z <- d[d$stock==pop,,drop=FALSE]
    # Comparable y limits within a population; different populations can differ in size.
    yr <- if(risk) c(0,1) else range(c(0,z[[metric]]))
    if(diff(yr)==0) yr <- yr+c(0,1)
    layout(matrix(c(1:6,7,7,7),nrow=3,byrow=TRUE),heights=c(1,1,.26))
    par(oma=c(2.2,4,3.8,1),mar=c(3,3.8,2.4,.7),las=1)
    for(v in c("good","bad")) for(e in c("good","typical","bad")) {
      a <- z[z$strike_state==v & z$environment==e,,drop=FALSE]
      plot(range(a$horizon),yr,type="n",xlab="",ylab="",xaxt="n",
           main=paste(.evp_label("environment",e),"environment"),cex.main=1.05)
      axis(1,at=sort(unique(a$horizon)))
      if(e=="good") mtext(paste("Vessel strike:",.evp_label("strike_state",v)),
        side=2,line=2.5,cex=.8)
      if(metric %in% c("median_relative","mean_annualized_growth_pct"))
        abline(h=if(metric=="median_relative") 1 else 0,col="grey70",lty=3)
      for(j in seq_along(betas)) for(ent in c("good","bad")) {
        b <- a[a$beta_entanglement==betas[j] & a$entanglement_state==ent,,drop=FALSE]
        b <- b[order(b$horizon),,drop=FALSE]
        lines(b$horizon,b[[metric]],col=colors[j],lwd=2,
              lty=if(ent=="good") 1 else 2,pch=if(ent=="good") 16 else 1,type="b",cex=.7)
      }
    }
    par(mar=c(0,0,0,0))
    plot.new()
    legend("top",legend=.evp_beta_legend,col=colors,lwd=2,horiz=TRUE,bty="n",cex=.85)
    legend("bottom",legend=c("Improved entanglement mortality","Heightened entanglement mortality"),
      col="grey20",lty=c(1,2),pch=c(16,1),lwd=2,horiz=TRUE,bty="n",cex=.85)
    mtext(paste(.evp_label("stock",pop),"- Anthropogenic mortality scenarios"),side=3,
      outer=TRUE,line=2,font=2,cex=1.25)
    mtext(paste(environment_mode,"environmental process | Vessel strike density independent | No catastrophe"),
      side=3,outer=TRUE,line=.6,cex=.85)
    mtext(ylabel,side=2,outer=TRUE,line=2.4,cex=1)
    mtext("Projection horizon (years; points are simulated horizons)",side=1,outer=TRUE,line=.8)
  }
  invisible(file)
}


# Match selected catastrophe treatments to the 108 no-catastrophe scenarios.
# The recurrence interval is a mean Bernoulli recurrence, not a scheduled event.
summarize_management_catastrophe_scenarios <- function(result,environment_mode="fixed",
  recurrence=25,severities=c(.10,.20,.30),save=FALSE,
  outdir="outputs/sensitivity_R_registry") {
  stopifnot(length(recurrence)==1L,is.finite(recurrence),recurrence>=1,
    is.numeric(severities),length(severities)>0L,all(is.finite(severities)),
    all(severities>0 & severities<=1),!anyDuplicated(severities))
  severities <- sort(severities)
  base <- summarize_management_scenarios(result,environment_mode=environment_mode,save=FALSE)
  keys <- c("stock","environment","environment_mode","entanglement_state","strike_state",
            "alpha_entanglement","alpha_strike","horizon")
  labels <- c("figure","panel","population","environment_label","vessel_strike_mortality",
              "entanglement_mortality","beta_strike","beta_entanglement",
              "strike_density_dependence","entanglement_density_dependence")
  h <- result[which(result$environment_mode==environment_mode &
    result$recurrence_years==recurrence & result$severity %in% severities),
    setdiff(names(result),labels),drop=FALSE]
  hazard <- merge(base[,c(keys,labels),drop=FALSE],h,by=keys,sort=FALSE)
  expected <- do.call(rbind,lapply(severities,function(v)
    transform(base[,keys,drop=FALSE],severity=v)))
  id <- c(keys,"severity")
  if(nrow(hazard)!=nrow(expected) || anyDuplicated(hazard[,id,drop=FALSE]) ||
     nrow(merge(hazard[,id,drop=FALSE],expected,by=id))!=nrow(expected))
    stop("Incomplete or duplicated catastrophe comparison grid. Use the full sensitivity summary and simulated recurrence/severity values.")
  d <- rbind(base,hazard[,names(base),drop=FALSE])
  d <- d[order(d$figure,d$panel,d$severity,d$horizon),,drop=FALSE]
  rownames(d) <- NULL
  if(save) {
    dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
    write.csv(d,file.path(outdir,paste0("management_catastrophe_comparison_R",recurrence,
      "_",environment_mode,".csv")),row.names=FALSE)
  }
  invisible(d)
}

# Matt's requested figure order: 4 management regimes x 3 entanglement betas.
# Default is one 12-page PDF, not 12 separate files; use separate=TRUE to export
# individual numbered figures. Each panel shows one scenario and all horizons.
plot_management_scenarios <- function(result,environment_mode="fixed",
  metric="median_abundance",plotdir="plots/sensitivity",file=NULL,
  figures=1:12,separate=FALSE,show_interval=TRUE,
  recurrence=NULL,severities=c(.10,.20,.30)) {
  catastrophe <- !is.null(recurrence)
  d <- if(catastrophe) summarize_management_catastrophe_scenarios(result,
    environment_mode=environment_mode,recurrence=recurrence,severities=severities) else
    summarize_management_scenarios(result,environment_mode=environment_mode,save=FALSE)
  curves <- sort(unique(d$severity))
  curve_cols <- if(length(curves)==1L) "#345E80" else if(length(curves)==4L) c("#345E80","#927331","#C66B26","#A62F33") else
    c("#345E80",grDevices::colorRampPalette(c("#927331","#A62F33"))(max(0L,length(curves)-1L)))
  curve_lty <- rep(c(1,2,3,4,5,6),length.out=length(curves))
  curve_labels <- c("No catastrophe",paste0(100*curves[curves>0],"% event mortality"))
  allowed <- c("median_abundance","median_relative","mean_annualized_growth_pct",
    "quasi_extinction_risk","extinction_risk","decline50")
  stopifnot(length(metric)==1L,metric %in% allowed,metric %in% names(d),
    all(is.finite(d[[metric]])),length(figures)>0L,all(figures %in% 1:12),!anyDuplicated(figures),
    is.logical(separate),length(separate)==1L,!is.na(separate),
    is.logical(show_interval),length(show_interval)==1L,!is.na(show_interval))
  h <- sort(unique(d$horizon))
  if(length(h)<2L) stop("Plot requires at least two reporting horizons.")
  if(is.null(file)) file <- if(catastrophe)
    paste0("management_catastrophe_R",recurrence,"_",metric,"_",environment_mode,".pdf") else
    paste0("management_regimes_",metric,"_",environment_mode,".pdf")
  if(dirname(file)==".") file <- file.path(plotdir,file)
  if(tolower(tools::file_ext(file))!="pdf") stop("Use a .pdf output filename.")
  dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
  interval <- show_interval && metric=="median_abundance"
  if(interval) stopifnot(all(c("q10","q90") %in% names(d)),all(is.finite(d$q10)),
    all(is.finite(d$q90)),all(d$q10<=d[[metric]] & d[[metric]]<=d$q90))
  risk <- metric %in% c("quasi_extinction_risk","extinction_risk","decline50")
  ylabel <- switch(metric,median_abundance="Median population abundance (whales)",
    median_relative="Median abundance / initial abundance",
    mean_annualized_growth_pct="Mean annualized population growth (%)",
    quasi_extinction_risk="Quasi-extinction probability",
    extinction_risk="Extinction probability",decline50="Probability of terminal decline >= 50%")
  pops <- c("HI","MX-COW","CASM")
  envs <- c("good","typical","bad")
  palette <- c(good="#345E80",typical="#927331",bad="#A62F33")
  # Same y limits for every figure and environment within a given population.
  ylim <- setNames(lapply(pops,function(pop) {
    z <- d[d$stock==pop,,drop=FALSE]
    y <- if(risk) c(0,1) else range(c(0,z[[metric]],if(interval) z$q90 else NULL,
      if(metric=="median_relative") 1 else NULL))
    if(diff(y)==0) y <- y+c(0,1)
    y
  }),pops)
  draw <- function(f) {
    z <- d[d$figure==f,,drop=FALSE]
    stopifnot(nrow(z)==9L*length(h)*length(curves),length(unique(z$panel))==9L)
    if(catastrophe) layout(matrix(c(1:9,10,10,10),4,3,byrow=TRUE),heights=c(1,1,1,.24)) else
      par(mfrow=c(3,3))
    par(oma=c(3.2,5,5.4,1),mar=c(2.5,3.5,2.2,.9),las=1)
    for(i in seq_along(pops)) for(j in seq_along(envs)) {
      a <- z[z$panel==3L*(i-1L)+j,,drop=FALSE]
      a <- a[order(a$horizon),,drop=FALSE]
      col <- unname(palette[envs[j]])
      plot(range(h),ylim[[pops[i]]],type="n",xlab="",ylab="",xaxt="n",yaxt="n",
        main=if(i==1L) .evp_label("environment",envs[j]) else "",bty="l")
      axis(1,at=h,labels=if(i==3L) h else FALSE,tck=-.02,cex.axis=.82)
      yt <- pretty(ylim[[pops[i]]],n=4)
      yt <- yt[yt>=ylim[[pops[i]]][1] & yt<=ylim[[pops[i]]][2]]
      axis(2,at=yt,labels=if(j==1L) format(yt,big.mark=",",trim=TRUE,scientific=FALSE) else FALSE,
        tck=-.02,cex.axis=.82)
      if(j==1L) mtext(.evp_label("stock",pops[i]),side=2,line=2.6,las=0,font=2,cex=.92)
      if(interval) for(k in seq_along(curves)) {
        b <- a[a$severity==curves[k],,drop=FALSE]
        b <- b[order(b$horizon),,drop=FALSE]
        stopifnot(identical(as.numeric(b$horizon),as.numeric(h)))
        polygon(c(h,rev(h)),c(b$q10,rev(b$q90)),
          col=grDevices::adjustcolor(if(catastrophe) curve_cols[k] else col,
            alpha.f=if(catastrophe) .10 else .18),border=NA)
      }
      if(metric %in% c("median_relative","mean_annualized_growth_pct"))
        abline(h=if(metric=="median_relative") 1 else 0,col="grey65",lty=3)
      for(k in seq_along(curves)) {
        b <- a[a$severity==curves[k],,drop=FALSE]
        b <- b[order(b$horizon),,drop=FALSE]
        stopifnot(identical(as.numeric(b$horizon),as.numeric(h)))
        lines(h,b[[metric]],col=if(catastrophe) curve_cols[k] else col,
          lty=if(catastrophe) curve_lty[k] else 1,lwd=2.2,type="b",pch=16,cex=.6)
        if(metric %in% c("median_abundance","median_relative","mean_annualized_growth_pct"))
          .evp_extinction_marks(h,b[[metric]],b$median_abundance)
      }
    }
    if(catastrophe) {
      par(mar=c(0,0,0,0))
      plot.new()
      legend("center",legend=curve_labels,col=curve_cols,lty=curve_lty,lwd=2.2,
        pch=16,horiz=length(curves)<=4L,ncol=if(length(curves)>4L) 4L else 1L,
        bty="n",cex=.9)
    }
    v <- unique(z$vessel_strike_mortality); e <- unique(z$entanglement_mortality)
    beta <- unique(z$beta_entanglement)
    mtext(sprintf("Figure %02d | Vessel-strike mortality: %s | Entanglement mortality: %s",f,v,e),
      side=3,outer=TRUE,line=3.6,font=2,cex=1.12)
    mtext(bquote("Entanglement: "*.(.evp_label("alpha",beta))*" ("*beta*" = "*.(beta)*")  |  Vessel strike: density independent ("*beta*" = 0)"),
      side=3,outer=TRUE,line=2.05,cex=.9)
    mtext(paste("Environmental process:",environment_mode,"|",
      if(catastrophe) paste0(recurrence,"-year mean catastrophe recurrence") else "No catastrophe"),side=3,outer=TRUE,line=.7,cex=.83)
    mtext(ylabel,side=2,outer=TRUE,line=3.1,las=0,cex=.95)
    mtext("Projection horizon (years)",side=1,outer=TRUE,line=1.65,cex=.95)
    mtext(if(interval) "Points: simulated medians; shaded intervals: 10th-90th percentiles at reporting horizons."
      else if(catastrophe) "Event mortality is a fraction of surviving abundance per event; recurrence is stochastic."
      else "Points: simulated reporting horizons; lines connect the points.",
      side=1,outer=TRUE,line=.25,cex=.75)
    if(metric %in% c("median_abundance","median_relative","mean_annualized_growth_pct"))
      mtext("Red X = zero median abundance.",side=1,outer=TRUE,line=2.75,cex=.7)
  }
  render <- function(path,nums) {
    grDevices::pdf(path,width=12,height=9,onefile=TRUE)
    tryCatch(for(f in nums) draw(f),finally=grDevices::dev.off())
  }
  if(separate) {
    paths <- paste0(tools::file_path_sans_ext(file),sprintf("_%02d.pdf",figures))
    for(i in seq_along(figures)) render(paths[i],figures[i])
  } else {
    paths <- file
    render(file,figures)
  }
  message("Saved ",length(figures)," management figures to ",dirname(file))
  invisible(paths)
}

# Explicit catastrophe-only entry point; no figures are produced automatically.
plot_management_catastrophe_scenarios <- function(result,environment_mode="fixed",
  recurrence=25,severities=c(.10,.20,.30),metric="median_abundance",
  plotdir="plots/sensitivity",file=NULL,figures=1:12,separate=FALSE,show_interval=FALSE) {
  plot_management_scenarios(result,environment_mode=environment_mode,metric=metric,
    plotdir=plotdir,file=file,figures=figures,separate=separate,show_interval=show_interval,
    recurrence=recurrence,severities=severities)
}

# ---- Optional manuscript figures (base R; no automatic plotting) ----
# Shared management labels, figure paths and scenario controls.
.evp_pops <- c("HI","MX-COW","CASM")
.evp_envs <- c("good","typical","bad")
.evp_regimes <- c("I/I","I/H","H/I","H/H")
.evp_regime_labels <- c("Both improved","Vessel strike improved","Entanglement improved","Both heightened")
.evp_regime_cols <- c("#345E80","#538B72","#927331","#A62F33")
.evp_beta_values <- c(0,.5,1)
.evp_ent_cols <- c("#ADC8DC","#5B8EB5","#244F73")
.evp_strike_col <- "#B38343"

.evp_paper_data <- function(result,environment_mode="fixed") {
  d <- summarize_management_scenarios(result,environment_mode=environment_mode,save=FALSE)
  d$regime <- 2L*(match(d$strike_state,c("good","bad"))-1L)+match(d$entanglement_state,c("good","bad"))
  stopifnot(all(d$regime %in% 1:4))
  d
}
.evp_stock_parameters <- function(stock_file="metadata/scenarios/stock_parameters.csv") {
  s <- read.csv(stock_file,stringsAsFactors=FALSE)
  s <- s[match(.evp_pops,s$stock),,drop=FALSE]
  stopifnot(identical(as.character(s$stock),.evp_pops),all(is.finite(s$N0)),all(s$N0>0))
  s
}
.evp_pdf <- function(file,plotdir,draw,width=12,height=9) {
  if(dirname(file)==".") file <- file.path(plotdir,file)
  stopifnot(tolower(tools::file_ext(file))=="pdf")
  dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
  grDevices::pdf(file,width=width,height=height,onefile=TRUE)
  tryCatch(draw(),finally=grDevices::dev.off())
  message("Saved ",file)
  invisible(file)
}
.evp_panel_layout <- function(footer=TRUE) {
  if(footer) layout(matrix(c(1:9,10,10,10),4,3,byrow=TRUE),heights=c(1,1,1,.25)) else
    par(mfrow=c(3,3))
  par(oma=c(3.4,5.5,4.6,1),mar=c(2.7,4.2,2.1,.9),las=1)
}
.evp_panel_title <- function(i,j) {
  if(i==1L) title(main=.evp_label("environment",.evp_envs[j]),cex.main=1.05)
  if(j==1L) mtext(.evp_label("stock",.evp_pops[i]),side=2,line=3.3,las=0,font=2,cex=.9)
}
.evp_page_title <- function(title,subtitle,xlabel,ylabel,caption="") {
  mtext(title,side=3,outer=TRUE,line=2.8,font=2,cex=1.25)
  mtext(subtitle,side=3,outer=TRUE,line=1.2,cex=.85)
  if(nzchar(xlabel)) mtext(xlabel,side=1,outer=TRUE,line=1.8,cex=.95)
  if(nzchar(ylabel)) mtext(ylabel,side=2,outer=TRUE,line=3.7,las=0,cex=.95)
  if(nzchar(caption)) mtext(caption,side=1,outer=TRUE,line=.3,cex=.74)
}
.evp_legend_panel <- function(...) {
  par(mar=c(0,0,0,0))
  plot.new()
  legend("center",...,bty="n",cex=.85)
}
.evp_axis_range <- function(x,zero=TRUE) {
  stopifnot(length(x)>0L,all(is.finite(x)))
  r <- range(c(if(zero) 0 else NULL,x))
  if(diff(r)==0) r <- r+c(0,1)
  r
}

# Red crosses mean zero median abundance, not certainty of extinction in every replicate.
.evp_extinction_marks <- function(x,y,median_abundance) {
  q <- is.finite(x) & is.finite(y) & !is.na(median_abundance) & median_abundance==0
  if(any(q)) points(x[q],y[q],pch=4,col="#A62F33",cex=1.15,lwd=1.7,xpd=NA)
}
# Keep the first zero-median observation, but nothing after it.
.evp_until_zero <- function(median_abundance) {
  hit <- which(is.finite(median_abundance) & median_abundance==0)
  seq_len(if(length(hit)) hit[1L] else length(median_abundance))
}
# Figure 1. First-year mean growth and exact no-anthropogenic mortality reference.
# Fixed environmental process only; no hazard. At N=N0 the beta multiplier is 1.
# Use existing horizon=1 output or a quick run_population_sensitivity(horizons=1,save=FALSE).
plot_manuscript_first_year <- function(result,plotdir="plots/sensitivity",
  file="manuscript_01_first_year_growth.pdf",
  stock_file="metadata/scenarios/stock_parameters.csv",
  registry_file="metadata/scenarios/mortality_scenarios.csv") {
  if(!1 %in% result$horizon)
    stop("Year 1 not saved. Run run_population_sensitivity(n=1000,seed=42,horizons=1,save=FALSE).")
  d <- .evp_paper_data(result[result$horizon==1,,drop=FALSE],"fixed")
  d <- d[d$beta_entanglement==0,,drop=FALSE]
  s <- .evp_stock_parameters(stock_file)
  row <- match(d$stock,s$stock)
  r <- vapply(seq_len(nrow(d)),function(i)
    s[[paste0("r_",d$environment[i])]][row[i]],numeric(1))
  K <- s$K[row]; N0 <- s$N0[row]
  stopifnot(all(is.finite(K)),all(K>0),all(is.finite(r)))
  d$no_anthropogenic_growth <- 100*(pmax(0,1+r*(1-N0/K))-1)
  d$growth <- d$mean_annualized_growth_pct
  d$decrease_pp <- d$no_anthropogenic_growth-d$growth
  # Mass balance verifies the exact counterfactual for this no-catastrophe setting.
  stopifnot(all(abs(d$decrease_pp-100*(d$mean_entanglement_deaths+d$mean_strike_deaths)/N0)<1e-6))
  yr <- .evp_axis_range(c(d$growth,d$no_anthropogenic_growth))
  reg <- read.csv(registry_file,stringsAsFactors=FALSE)
  range_text <- function(src,state) {
    z <- reg[reg$source==src & reg$mortality_state==state,,drop=FALSE]
    stopifnot(nrow(z)==1L)
    paste0(z$min,"-",z$max)
  }
  v <- vapply(c("good","bad"),function(k) range_text("vessel_strike",k),character(1))
  e <- vapply(c("good","bad"),function(k) range_text("entanglement",k),character(1))
  labs <- paste0(.evp_regimes,"\nV: ",rep(v,each=2),"\nE: ",rep(e,2))
  typical <- paste0("Typical ranges (not plotted): V ",range_text("vessel_strike","typical"),
    "; E ",range_text("entanglement","typical")," regional deaths/year.")
  
  draw <- function() {
    .evp_panel_layout(); par(mar=c(4.0,4.2,2.1,.9))
    for(i in 1:3) for(j in 1:3) {
      a <- d[d$stock==.evp_pops[i] & d$environment==.evp_envs[j],]
      a <- a[order(a$regime),]; stopifnot(nrow(a)==4L)
      x <- 1:4
      plot(c(.5,4.5),yr,type="n",axes=FALSE,xlab="",ylab="",bty="l")
      axis(1,at=x,labels=FALSE,tick=FALSE)
      if(i==3L) mtext(labs,side=1,at=x,line=.5,cex=.64,las=1)
      axis(2,labels=j==1L,cex.axis=.8)
      abline(h=0,col="grey70",lty=3)
      segments(x,a$growth,x,a$no_anthropogenic_growth,col="grey50",lwd=1.5)
      points(x,a$no_anthropogenic_growth,pch=21,bg="white",col="grey25",cex=1.05,lwd=1.2)
      points(x,a$growth,pch=16,col=.evp_regime_cols[a$regime],cex=1.05)
      .evp_extinction_marks(x,a$growth,a$median_abundance)
      .evp_panel_title(i,j)
    }
    .evp_legend_panel(legend=c("No anthropogenic mortality","With anthropogenic mortality","Zero median abundance"),
      pch=c(21,16,4),pt.bg=c("white","grey30","white"),col=c("grey30","grey30","#A62F33"),horiz=TRUE)
    .evp_page_title("Immediate population growth response",
      paste("Fixed environment | No catastrophe |",typical),
      "Management regime (I = Improved; H = Heightened; V = vessel strike, E = entanglement)",
      "First-year mean population growth (%)",
      "Ranges under each regime are regional annual reference deaths, before allocation to stocks; vertical gaps are percentage points.")
  }
  .evp_pdf(file,plotdir,draw)
  invisible(d)
}

# Figure 2. Mean realized mortality by source, with independent beta shades.
# Divide cumulative mean deaths by horizon; optional normalization by initial
# abundance, not by contemporaneous population abundance.
plot_manuscript_mortality <- function(result,horizon=25,environment_mode="fixed",
  per_initial=FALSE,plotdir="plots/sensitivity",file=NULL,
  beta_strike=c(0,.5),
  stock_file="metadata/scenarios/stock_parameters.csv") {
  stopifnot(length(horizon)==1L,horizon %in% result$horizon,horizon>0,
    is.logical(per_initial),length(per_initial)==1L,!is.na(per_initial))
  stopifnot(is.numeric(beta_strike),length(beta_strike)>0L,all(beta_strike %in% c(0,.5)),
    !anyDuplicated(beta_strike))
  beta_strike <- sort(as.numeric(beta_strike))
  d <- result[which(result$horizon==horizon & result$environment_mode==environment_mode &
    result$severity==0 & is.infinite(result$recurrence_years) &
    result$stock %in% .evp_pops & result$environment %in% .evp_envs &
    result$strike_state %in% c("good","bad") & result$entanglement_state %in% c("good","bad") &
    result$alpha_strike %in% beta_strike & result$alpha_entanglement %in% .evp_beta_values),,drop=FALSE]
  keys <- c("stock","environment","strike_state","entanglement_state","alpha_strike","alpha_entanglement")
  stopifnot(nrow(d)==108L*length(beta_strike),!anyDuplicated(d[,keys,drop=FALSE]))
  d$regime <- 2L*(match(d$strike_state,c("good","bad"))-1L)+match(d$entanglement_state,c("good","bad"))
  d$beta_entanglement <- d$alpha_entanglement
  d$beta_strike <- d$alpha_strike
  strike_cols <- c("#D9B982","#936324")
  den <- rep(1,nrow(d))
  if(per_initial) {
    st <- .evp_stock_parameters(stock_file)
    den <- 1000/st$N0[match(d$stock,st$stock)]
  }
  d$entanglement_annual <- d$mean_entanglement_deaths/horizon*den
  d$strike_annual <- d$mean_strike_deaths/horizon*den
  stopifnot(all(is.finite(d$entanglement_annual)),all(is.finite(d$strike_annual)),
    all(d$entanglement_annual>=0),all(d$strike_annual>=0))
  if(is.null(file)) file <- paste0("manuscript_02_mortality_",horizon,"yr_",environment_mode,
    if(per_initial) "_per1000_initial" else "",".pdf")
  yl <- setNames(lapply(.evp_pops,function(p) .evp_axis_range(
    with(d[d$stock==p,],entanglement_annual+strike_annual))),.evp_pops)
  # For each management regime, arrange adjacent strike-beta bars within
  # each entanglement beta. Each stack is one actual simulated treatment.
  nv <- length(beta_strike)
  within <- rep(0:2,each=nv)*(nv+.24)+rep(seq_len(nv),times=3L)
  step <- max(within)+1.5
  offsets <- (0:3)*step
  x <- unlist(lapply(offsets,function(z) z+within),use.names=FALSE)
  centres <- offsets+mean(range(within))
  legend_labels <- expression(paste("Entanglement: ",beta," = 0"),
      paste("Entanglement: ",beta," = 0.5"),paste("Entanglement: ",beta," = 1"),
      paste("Vessel strike: ",beta," = 0"),paste("Vessel strike: ",beta," = 0.5"))
  sel <- c(1:3,3+match(beta_strike,c(0,.5)))
  draw <- function() {
    .evp_panel_layout()
    for(i in 1:3) for(j in 1:3) {
      a <- d[d$stock==.evp_pops[i] & d$environment==.evp_envs[j],]
      a <- a[order(a$regime,a$beta_entanglement,a$beta_strike),]
      stopifnot(nrow(a)==12L*nv,
        identical(as.numeric(a$beta_entanglement),rep(rep(.evp_beta_values,each=nv),4L)),
        identical(as.numeric(a$beta_strike),rep(beta_strike,12L)))
      plot(c(0,max(x)+1),yl[[.evp_pops[i]]],type="n",axes=FALSE,xlab="",ylab="",bty="l")
      axis(2,labels=j==1L,cex.axis=.8)
      axis(1,at=centres,labels=if(i==3L) .evp_regimes else FALSE,tick=FALSE,cex.axis=.85)
      rect(x-.43,0,x+.43,a$entanglement_annual,
        col=.evp_ent_cols[match(a$beta_entanglement,.evp_beta_values)],border=NA)
      rect(x-.43,a$entanglement_annual,x+.43,a$entanglement_annual+a$strike_annual,
        col=strike_cols[match(a$beta_strike,c(0,.5))],border=NA)
      .evp_panel_title(i,j)
    }
    .evp_legend_panel(legend=legend_labels[sel],
      fill=c(.evp_ent_cols,strike_cols)[sel],border=NA,horiz=TRUE)
    .evp_page_title("Realized anthropogenic mortality by source",
      paste0(horizon,"-year projection | ",environment_mode," environment | No catastrophe"),
      "Management regime (vessel strike / entanglement)",
      if(per_initial) "Annual deaths per 1,000 initial whales" else "Mean annual deaths (whales)",
      paste0("I = Improved; H = Heightened. Left to right: entanglement beta 0, 0.5, 1; ",
        if(nv==2L) "within each pair, vessel-strike beta 0, 0.5." else
          paste0("vessel-strike beta ",beta_strike," throughout.")))
  }
  .evp_pdf(file,plotdir,draw,width=15,height=9)
  invisible(d)
}

# Figure 3. Four management regimes, same entanglement beta in all panels.
plot_manuscript_trajectories <- function(result,beta_entanglement=.5,environment_mode="fixed",
  metric=c("median_relative","median_abundance"),plotdir="plots/sensitivity",file=NULL) {
  metric <- match.arg(metric)
  stopifnot(length(beta_entanglement)==1L,beta_entanglement %in% .evp_beta_values)
  d <- .evp_paper_data(result,environment_mode)
  d <- d[d$beta_entanglement==beta_entanglement,]
  h <- sort(unique(d$horizon)); stopifnot(length(h)>=2L)
  d$response <- d[[metric]]*(if(metric=="median_relative") 100 else 1)
  if(is.null(file)) file <- paste0("manuscript_03_trajectories_beta",beta_entanglement,
    "_",metric,"_",environment_mode,".pdf")
  yl <- setNames(lapply(.evp_pops,function(p) .evp_axis_range(
    if(metric=="median_relative") c(100,d$response) else d$response[d$stock==p])),.evp_pops)
  draw <- function() {
    .evp_panel_layout()
    for(i in 1:3) for(j in 1:3) {
      a <- d[d$stock==.evp_pops[i] & d$environment==.evp_envs[j],]
      plot(range(h),yl[[.evp_pops[i]]],type="n",axes=FALSE,xlab="",ylab="",bty="l")
      axis(1,at=h,labels=if(i==3L) h else FALSE,cex.axis=.8)
      axis(2,labels=j==1L,cex.axis=.8)
      if(metric=="median_relative") abline(h=100,col="grey70",lty=3)
      zero_years <- numeric(0)
      for(k in 1:4) {
        b <- a[a$regime==k,]; b <- b[order(b$horizon),]
        stopifnot(identical(as.numeric(b$horizon),as.numeric(h)))
        keep <- .evp_until_zero(b$median_abundance)
        lines(h[keep],b$response[keep],col=.evp_regime_cols[k],lwd=2,lty=k)
        positive <- keep[b$median_abundance[keep]>0]
        points(h[positive],b$response[positive],col=.evp_regime_cols[k],pch=16,cex=.55)
        hit <- keep[b$median_abundance[keep]==0]
        zero_years <- c(zero_years,h[hit])
      }
      if(length(zero_years)) .evp_extinction_marks(min(zero_years),0,0)
      .evp_panel_title(i,j)
    }
    .evp_legend_panel(legend=.evp_regime_labels,col=.evp_regime_cols,lty=1:4,lwd=2,horiz=TRUE)
    .evp_page_title("Population response to anthropogenic mortality management",
      paste("Entanglement:",.evp_label("alpha",beta_entanglement),"(beta =",beta_entanglement,
        ") | Vessel strike: density independent |",environment_mode,"environment | No catastrophe"),
      "Projection horizon (years)",
      if(metric=="median_relative") "Median abundance (% of initial abundance)" else "Median abundance (whales)",
      "Red X = earliest zero median across scenarios; each curve stops at its own first zero.")
  }
  .evp_pdf(file,plotdir,draw)
  invisible(d)
}

# Figure 4. Nine heatmaps (DPS x entanglement beta); environmental conditions
# on x and four management regimes on y. Actual simulated grid only.
plot_manuscript_density_heatmap <- function(result,horizon=100,environment_mode="fixed",
  metric=c("quasi_extinction_risk","median_relative"),plotdir="plots/sensitivity",file=NULL) {
  metric <- match.arg(metric)
  stopifnot(length(horizon)==1L,horizon %in% result$horizon)
  d <- .evp_paper_data(result[result$horizon==horizon,,drop=FALSE],environment_mode)
  d$response <- 100*d[[metric]]
  stopifnot(all(is.finite(d$response)),all(d$response>=0))
  limit <- if(metric=="quasi_extinction_risk") 100 else max(c(100,d$response))
  if(metric=="quasi_extinction_risk") stopifnot(all(d$response<=100))
  cols <- grDevices::colorRampPalette(c("#F5F7FA","#E4C589","#C96A43","#8E2430"))(101)
  if(metric=="median_relative") cols <- rev(cols)
  if(is.null(file)) file <- paste0("manuscript_04_density_",metric,"_",horizon,"yr_",environment_mode,".pdf")
  draw <- function() {
    .evp_panel_layout()
    for(i in 1:3) for(j in 1:3) {
      a <- d[d$stock==.evp_pops[i] & d$beta_entanglement==.evp_beta_values[j],]
      stopifnot(nrow(a)==12L)
      plot(c(.5,3.5),c(.5,4.5),type="n",axes=FALSE,xlab="",ylab="",xaxs="i",yaxs="i")
      for(k in seq_len(nrow(a))) {
        x <- match(a$environment[k],.evp_envs); y <- 5-a$regime[k]
        v <- a$response[k]; ci <- 1L+round(100*v/limit)
        rect(x-.5,y-.5,x+.5,y+.5,col=cols[ci],border="white",lwd=1)
        text(x,y,paste0(round(v,if(metric=="quasi_extinction_risk") 1 else 0),"%"),
          col=if((metric=="quasi_extinction_risk" && ci>72L) ||
            (metric=="median_relative" && ci<28L)) "white" else "#20252A",cex=.78)
      }
      if(i==3L) axis(1,at=1:3,labels=.evp_label("environment",.evp_envs),tick=FALSE,cex.axis=.72)
      if(j==1L) axis(2,at=4:1,labels=.evp_regimes,tick=FALSE,cex.axis=.82)
      if(i==1L) title(main=bquote(beta==.(.evp_beta_values[j])),cex.main=1.1)
      if(j==1L) mtext(.evp_label("stock",.evp_pops[i]),side=2,line=3.3,las=0,font=2,cex=.9)
    }
    par(mar=c(0,0,0,0)); plot.new()
    plot.window(xlim=c(0,1),ylim=c(0,1))
    p <- seq(.25,.75,length.out=102)
    rect(p[-102],.38,p[-1],.70,col=cols,border=NA)
    text(c(.25,.50,.75),.12,paste0(round(c(0,limit/2,limit)), "%"),cex=.78)
    .evp_page_title(if(metric=="quasi_extinction_risk") "Quasi-extinction risk: sensitivity to entanglement density dependence" else
      "Relative population abundance: sensitivity to entanglement density dependence",
      paste0(horizon,"-year horizon | ",environment_mode," environment | Vessel strike: density independent | No catastrophe"),
      "Environmental conditions","",
      "Cells: simulated values only. I/H = Improved/Heightened (vessel strike / entanglement).")
  }
  .evp_pdf(file,plotdir,draw)
  invisible(d)
}

# Figure 5. Additional catastrophe impact, holding anthropogenic regime and
# environmental process fixed. Relative paired loss uses the mean paired
# abundance loss, not a difference of medians. Risk uses a difference in
# probabilities expressed in percentage points.
plot_manuscript_catastrophe <- function(result,horizon=100,
  strike_state="bad",entanglement_state="bad",beta_entanglement=.5,
  environment_mode="fixed",recurrences=c(10,25,50,100),severities=c(.10,.20,.30),
  metric=c("paired_abundance_loss_pct","quasi_extinction_risk_difference"),
  plotdir="plots/sensitivity",file=NULL,stock_file="metadata/scenarios/stock_parameters.csv") {
  metric <- match.arg(metric)
  stopifnot(length(horizon)==1L,horizon %in% result$horizon,
    length(strike_state)==1L,strike_state %in% c("good","bad"),
    length(entanglement_state)==1L,entanglement_state %in% c("good","bad"),
    length(beta_entanglement)==1L,beta_entanglement %in% .evp_beta_values,
    length(recurrences)>0L,!anyDuplicated(recurrences),all(is.finite(recurrences)),all(recurrences>=1))
  recurrences <- sort(recurrences); severities <- sort(severities)
  d <- do.call(rbind,lapply(recurrences,function(rec) {
    a <- summarize_management_catastrophe_scenarios(result[result$horizon==horizon,,drop=FALSE],
      environment_mode=environment_mode,recurrence=rec,severities=severities)
    a <- a[a$strike_state==strike_state & a$entanglement_state==entanglement_state &
      a$beta_entanglement==beta_entanglement,,drop=FALSE]
    a$comparison_recurrence <- rec
    if(metric=="paired_abundance_loss_pct") {
      st <- .evp_stock_parameters(stock_file)
      a$response <- 100*a$mean_paired_catastrophe_loss/st$N0[match(a$stock,st$stock)]
    } else {
      base <- a[a$severity==0,c("panel","quasi_extinction_risk")]
      stopifnot(nrow(base)==9L,!anyDuplicated(base$panel))
      a$response <- 100*(a$quasi_extinction_risk-base$quasi_extinction_risk[match(a$panel,base$panel)])
    }
    a
  }))
  stopifnot(all(is.finite(d$response)),all(abs(d$response[d$severity==0])<1e-7))
  yl <- .evp_axis_range(d$response)
  xs <- c(0,100*severities)
  pal <- if(length(recurrences)==4L) .evp_regime_cols else
    grDevices::colorRampPalette(c("#345E80","#538B72","#927331","#A62F33"))(length(recurrences))
  if(is.null(file)) file <- paste0("manuscript_05_catastrophe_",metric,"_",horizon,"yr_",
    strike_state,"_",entanglement_state,"_beta",beta_entanglement,"_",environment_mode,".pdf")
  draw <- function() {
    .evp_panel_layout()
    for(i in 1:3) for(j in 1:3) {
      a <- d[d$stock==.evp_pops[i] & d$environment==.evp_envs[j],]
      plot(range(xs),yl,type="n",axes=FALSE,xlab="",ylab="",bty="l")
      axis(1,at=xs,labels=if(i==3L) paste0(xs,"%") else FALSE,cex.axis=.78)
      axis(2,labels=j==1L,cex.axis=.8)
      abline(h=0,col="grey70",lty=3)
      for(k in seq_along(recurrences)) {
        b <- a[a$comparison_recurrence==recurrences[k],]; b <- b[order(b$severity),]
        stopifnot(identical(as.numeric(b$severity),as.numeric(c(0,severities))))
        lines(xs,b$response,col=pal[k],lty=(k-1L)%%6L+1L,lwd=2,type="b",pch=16,cex=.6)
      }
      .evp_panel_title(i,j)
    }
    .evp_legend_panel(legend=paste(recurrences,"-year mean recurrence",sep=""),
      col=pal,lty=(seq_along(pal)-1L)%%6L+1L,lwd=2,horiz=TRUE)
    .evp_page_title("Additional impact of catastrophic events",
      paste(paste0(horizon,"-year horizon | Vessel strike:"),.evp_label("strike_state",strike_state),
        "| Entanglement:",.evp_label("entanglement_state",entanglement_state),
        "(beta =",beta_entanglement,") |",environment_mode,"environment"),
      "Event mortality (% of surviving abundance)",
      if(metric=="paired_abundance_loss_pct") "Mean paired loss (% of initial abundance)" else "Additional quasi-extinction risk (percentage points)",
      "Matched no-catastrophe baseline = 0. Recurrence is stochastic; positive values indicate additional loss or risk.")
  }
  .evp_pdf(file,plotdir,draw)
  invisible(d)
}


# Optional, paired single-event experiment using the SAME population engine.
# One event in a discrete uniform year 1:event_window, independently across
# replicates, shared across severity and management treatments within each stock.
run_manuscript_single_catastrophe <- function(n=1000L,seed=42L,years=100L,
  event_window=50L,severities=c(.10,.20,.30),environment_mode="fixed") {
  stopifnot(length(years)==1L,is.finite(years),years>=1,years==as.integer(years))
  run_population_sensitivity(n=n,seed=seed,horizons=seq_len(years),save=FALSE,
    single_event_window=event_window,single_event_severities=severities,
    single_event_environment_mode=environment_mode)
}

# Figure 5 (preferred). Absolute abundance, actual annual simulation summaries.
plot_manuscript_catastrophe_trajectories <- function(result,
  strike_state="bad",entanglement_state="bad",beta_entanglement=.5,
  show_interval=TRUE,plotdir="plots/sensitivity",file=NULL,
  stock_file="metadata/scenarios/stock_parameters.csv") {
  stopifnot("catastrophe_process" %in% names(result),
    all(result$catastrophe_process=="single_uniform"),
    length(unique(result$event_window))==1L,
    length(unique(result$environment_mode))==1L,
    length(strike_state)==1L,strike_state %in% c("good","bad"),
    length(entanglement_state)==1L,entanglement_state %in% c("good","bad"),
    length(beta_entanglement)==1L,beta_entanglement %in% .evp_beta_values,
    is.logical(show_interval),length(show_interval)==1L,!is.na(show_interval))
  window <- unique(result$event_window)
  mode <- unique(result$environment_mode)
  d <- result[which(result$strike_state==strike_state &
    result$entanglement_state==entanglement_state &
    result$alpha_entanglement==beta_entanglement & result$alpha_strike==0 &
    result$stock %in% .evp_pops & result$environment %in% .evp_envs),,drop=FALSE]
  h <- sort(unique(d$horizon)); sev <- sort(unique(d$severity))
  stopifnot(length(h)>0L,identical(as.integer(h),seq_len(max(h))),
    length(sev)>1L,sev[1]==0,window<=max(h),
    nrow(d)==9L*length(h)*length(sev),
    !anyDuplicated(d[,c("stock","environment","horizon","severity")]),
    all(is.finite(d$median_abundance)),all(is.finite(d$q10)),all(is.finite(d$q90)),
    all(d$q10<=d$median_abundance & d$median_abundance<=d$q90))
  st <- .evp_stock_parameters(stock_file)
  yl <- setNames(lapply(.evp_pops,function(p) .evp_axis_range(c(
    st$N0[st$stock==p],d$median_abundance[d$stock==p],
    if(show_interval) d$q90[d$stock==p] else NULL))),.evp_pops)
  cols <- c("#345E80",grDevices::colorRampPalette(c("#D4A34A","#A62F33"))(length(sev)-1L))
  lty <- (seq_along(sev)-1L)%%6L+1L
  if(is.null(file)) file <- paste0("manuscript_05_single_catastrophe_window",window,
    "_",max(h),"yr_",strike_state,"_",entanglement_state,"_beta",beta_entanglement,"_",mode,".pdf")
  draw <- function() {
    .evp_panel_layout()
    for(i in 1:3) for(j in 1:3) {
      a <- d[d$stock==.evp_pops[i] & d$environment==.evp_envs[j],,drop=FALSE]
      n0 <- st$N0[st$stock==.evp_pops[i]]
      x <- c(0,h)
      plot(range(x),yl[[.evp_pops[i]]],type="n",axes=FALSE,xlab="",ylab="",bty="l")
      axis(1,at=pretty(range(x),n=5),labels=i==3L,cex.axis=.8)
      yt <- pretty(yl[[.evp_pops[i]]],n=4)
      axis(2,at=yt,labels=if(j==1L) format(yt,big.mark=",",scientific=FALSE,trim=TRUE) else FALSE,cex.axis=.8)
      for(k in seq_along(sev)) {
        b <- a[a$severity==sev[k],,drop=FALSE]; b <- b[order(b$horizon),]
        stopifnot(identical(as.numeric(b$horizon),as.numeric(h)))
        keep <- .evp_until_zero(b$median_abundance)
        xx <- c(0,h[keep])
        if(show_interval) polygon(c(xx,rev(xx)),c(n0,b$q10[keep],rev(b$q90[keep]),n0),
          col=grDevices::adjustcolor(cols[k],alpha.f=.12),border=NA)
      }
      abline(v=window,col="grey55",lty=3)
      zero_years <- numeric(0)
      for(k in seq_along(sev)) {
        b <- a[a$severity==sev[k],,drop=FALSE]; b <- b[order(b$horizon),]
        keep <- .evp_until_zero(b$median_abundance)
        lines(c(0,h[keep]),c(n0,b$median_abundance[keep]),col=cols[k],lty=lty[k],lwd=2)
        hit <- keep[b$median_abundance[keep]==0]
        zero_years <- c(zero_years,h[hit])
      }
      if(length(zero_years)) .evp_extinction_marks(min(zero_years),0,0)
      .evp_panel_title(i,j)
    }
    .evp_legend_panel(legend=c("No catastrophe",paste0(100*sev[-1],"% event mortality"),
      "End of event window"),col=c(cols,"grey55"),lty=c(lty,3),lwd=c(rep(2,length(sev)),1),horiz=TRUE)
    .evp_page_title("Population abundance following one randomly timed catastrophe",
      paste0("One event in years 1-",window," | Vessel strike: ",.evp_label("strike_state",strike_state),
        " (beta = 0) | Entanglement: ",.evp_label("entanglement_state",entanglement_state),
        " (beta = ",beta_entanglement,") | ",mode," environment"),
      "Years from initial abundance","Median population abundance (whales)",
      paste0(if(show_interval) "Shading: 10th-90th percentiles. " else "",
        "Red X = earliest zero median across scenarios; each curve stops at its own first zero."))
  }
  .evp_pdf(file,plotdir,draw)
  invisible(d)
}


# Base graphics for portability (no ggplot2/S7 requirement). Savoca palette.
plot_population_sensitivity <- function(result,plotdir="plots/catastrophe") {
  result <- result[!is.na(result$alpha),,drop=FALSE]
  dir.create(plotdir,recursive=TRUE,showWarnings=FALSE)
  palette <- c("#345E80","#927331","#A62F33")
  for(metric in c("median_relative","quasi_extinction_risk")) for(mode in c("fixed","iid","persistent")) {
    q <- subset(result,environment_mode==mode & mortality=="typical" &
      ((recurrence_years==25 & severity==.10) | severity==0))
    ymax <- if(metric=="quasi_extinction_risk") 1 else max(q[[metric]],1)
    draw <- function() {
      par(mfrow=c(3,3),mar=c(3,3,2,1),oma=c(3,3,3,1),las=1)
      for(stock in c("CASM","HI","MX-COW")) for(env in c("good","typical","bad")) {
        d <- q[q$stock==stock & q$environment==env,]
        plot(range(d$horizon),c(0,ymax),type="n",xlab="",ylab="",main=paste(.evp_label("stock",stock),.evp_label("environment",env)))
        abline(h=if(metric=="median_relative") 1 else 0,col="grey70")
        for(j in seq_along(c(0,.5,1))) for(cat in c(FALSE,TRUE)) {
          a <- c(0,.5,1)[j]; s <- d[d$alpha==a & (d$severity>0)==cat,]; s <- s[order(s$horizon),]
          lines(s$horizon,s[[metric]],col=palette[j],lwd=2,lty=if(cat) 1 else 2,type="b",pch=16,cex=.65)
        }
      }
      mtext(paste(metric,mode,"| Typical anthropogenic mortality"),side=3,outer=TRUE,line=1)
      mtext("Years | blue: density independent; ochre: partial density dependence; red: proportional density dependence | solid: catastrophe; dashed: none",side=1,outer=TRUE,line=1,cex=.8)
    }
    name <- paste(metric,mode,sep="_")
    grDevices::pdf(file.path(plotdir,paste0(name,".pdf")),width=11,height=8); draw(); dev.off()
    grDevices::png(file.path(plotdir,paste0(name,".png")),width=1800,height=1300,res=170); draw(); dev.off()
  }
}

# Severity-response comparisons, retaining the no-catastrophe reference.
plot_catastrophe_severity_sensitivity <- function(result,plotdir="plots/catastrophe",
  recurrence=25,horizon=100) {
  result <- result[!is.na(result$alpha),,drop=FALSE]
  dir.create(plotdir,recursive=TRUE,showWarnings=FALSE)
  palette <- c("#345E80","#927331","#A62F33")
  for(metric in c("median_relative","quasi_extinction_risk"))
    for(mode in c("fixed","iid","persistent")) for(mort in c("good","typical","bad")) {
      d <- result[result$environment_mode==mode & result$mortality==mort &
        result$horizon==horizon & (result$recurrence_years==recurrence | result$severity==0),]
      if(!nrow(d)) next
      ymax <- if(metric=="quasi_extinction_risk") 1 else max(d[[metric]],1)
      draw <- function() {
        par(mfrow=c(3,3),mar=c(3,3,2,1),oma=c(4,3,3,1),las=1)
        for(stock in c("CASM","HI","MX-COW")) for(env in c("good","typical","bad")) {
          s <- d[d$stock==stock & d$environment==env,]
          plot(c(0,30),c(0,100*ymax),type="n",xlab="",ylab="",main=paste(.evp_label("stock",stock),.evp_label("environment",env)),xaxt="n")
          axis(1,at=seq(0,30,10))
          abline(h=if(metric=="median_relative") 100 else 0,col="grey70")
          for(j in seq_along(c(0,.5,1))) {
            a <- c(0,.5,1)[j]; z <- s[s$alpha==a,]; z <- z[order(z$severity),]
            lines(100*z$severity,100*z[[metric]],col=palette[j],lwd=2,type="b",pch=16,cex=.65)
          }
        }
        mtext(paste(metric,"(%) |",mode,"environment |",.evp_label("mortality",mort),"anthropogenic mortality"),side=3,outer=TRUE,line=1)
        mtext(paste0("Event loss (%) | ",recurrence,"-year mean recurrence, ",horizon,"-year horizon"),side=1,outer=TRUE,line=2)
        mtext("Blue: density independent | ochre: partial density dependence | red: proportional density dependence",side=1,outer=TRUE,line=.7,cex=.8)
      }
      name <- paste("severity",metric,mode,mort,sep="_")
      grDevices::pdf(file.path(plotdir,paste0(name,".pdf")),width=11,height=8); draw(); dev.off()
      grDevices::png(file.path(plotdir,paste0(name,".png")),width=1800,height=1300,res=170); draw(); dev.off()
    }
}

# Risk surfaces at the simulated grid points; no smoothing or interpolation.
# mode can be fixed, iid, or persistent. Each PDF has one page per environment
# profile x anthropogenic mortality regime, with rows = stocks, columns = scaling.
plot_catastrophe_surfaces <- function(result,plotdir="plots/catastrophe",
  mode="persistent",horizon=100,recurrence=25) {
  result <- result[!is.na(result$alpha),,drop=FALSE]
  stopifnot(mode %in% c("fixed","iid","persistent"))
  dir.create(plotdir,recursive=TRUE,showWarnings=FALSE)
  palette <- grDevices::colorRampPalette(c("#FFFFCC","#FED976","#FD8D3C","#F03B20","#800026"))(101)
  states <- c("good","typical","bad")
  alpha <- c(0,.5,1)
  alpha_names <- .evp_beta_legend
  stocks <- c("CASM","HI","MX-COW")
  for(kind in c("recurrence","horizon")) {
    xcol <- if(kind=="recurrence") "recurrence_years" else "horizon"
    d <- result[result$environment_mode==mode & result$severity>0 &
      (if(kind=="recurrence") result$horizon==horizon else result$recurrence_years==recurrence),]
    if(!nrow(d)) { warning("No data for requested ",kind," surface"); next }
    xs <- sort(unique(d[[xcol]])); ys <- sort(unique(d$severity))
    draw_page <- function(env,mort) {
      layout(matrix(c(1,2,3,10,4,5,6,10,7,8,9,10),3,4,byrow=TRUE),
             widths=c(1,1,1,.28))
      par(oma=c(4,4,4,1),mar=c(2.4,2.4,2.2,1.4),las=1)
      for(i in seq_along(stocks)) for(j in seq_along(alpha)) {
        z <- d[d$stock==stocks[i] & d$environment==env & d$mortality==mort & d$alpha==alpha[j],]
        stopifnot(!anyDuplicated(z[,c(xcol,"severity")]))
        mat <- matrix(NA_real_,length(xs),length(ys))
        mat[cbind(match(z[[xcol]],xs),match(z$severity,ys))] <- z$quasi_extinction_risk
        stopifnot(all(is.na(mat) | (is.finite(mat) & mat>=0 & mat<=1)))
        plot(c(.5,length(xs)+.5),c(.5,length(ys)+.5),type="n",axes=FALSE,
             xlab="",ylab="",xaxs="i",yaxs="i")
        for(ix in seq_along(xs)) for(iy in seq_along(ys))
          rect(ix-.5,iy-.5,ix+.5,iy+.5,col=if(is.na(mat[ix,iy])) "grey85" else palette[1+round(100*mat[ix,iy])],border="white",lwd=.6)
        if(i==3) axis(1,at=seq_along(xs),labels=xs,tick=FALSE,cex.axis=.75)
        if(j==1) axis(2,at=seq_along(ys),labels=paste0(100*ys,"%"),tick=FALSE,cex.axis=.72)
        if(i==1) title(main=alpha_names[j],cex.main=.92)
        if(j==3) mtext(.evp_label("stock",stocks[i]),side=4,line=.2,las=0,cex=.85,font=2)
      }
      par(mar=c(3,0,3,2.5))
      plot(c(0,1),c(0,100),type="n",axes=FALSE,xlab="",ylab="",xaxs="i")
      for(k in seq_len(100)) rect(0,k-1,1,k,col=palette[k],border=NA)
      axis(4,at=seq(0,100,25),labels=paste0(seq(0,100,25),"%"),las=1,cex.axis=.75)
      mtext(paste(.evp_label("environment",env),"environment |",.evp_label("mortality",mort),"anthropogenic mortality"),side=3,outer=TRUE,line=2,font=2,cex=1.2)
      mtext(paste(mode,"environmental states |",
        if(kind=="recurrence") paste0(horizon,"-year horizon") else paste0(recurrence,"-year mean recurrence"),
        "| fill: quasi-extinction probability"),side=3,outer=TRUE,line=.7,cex=.85)
      mtext("Catastrophe intensity (% of surviving abundance)",side=2,outer=TRUE,line=2)
      mtext(if(kind=="recurrence") "Mean recurrence interval (years)" else "Projection horizon (years)",
            side=1,outer=TRUE,line=2)
      mtext("Each tile is a simulated treatment; no interpolation.",side=1,outer=TRUE,line=.5,cex=.75)
    }
    name <- paste0("catastrophe_",kind,"_intensity_risk_",mode)
    grDevices::pdf(file.path(plotdir,paste0(name,".pdf")),width=11.6,height=8.5)
    tryCatch(for(env in states) for(mort in states) draw_page(env,mort),
             finally=grDevices::dev.off())
    grDevices::png(file.path(plotdir,paste0(name,".png")),width=2088,height=1530,res=180)
    tryCatch(draw_page("bad","bad"),finally=grDevices::dev.off())
  }
  invisible(NULL)
}

# General two-parameter surface using exact scenario cells. Every other
# treatment factor must be fixed; duplicate cells are an error, never pooled.
plot_sensitivity_surface <- function(result,x,y,filters=list(),
  metric="quasi_extinction_risk",plotdir="plots/catastrophe",
  name=paste("surface",x,y,sep="_")) {
  stopifnot(is.character(x),is.character(y),length(x)==1,length(y)==1,x!=y,
    all(c("stock",x,y,metric,names(filters)) %in% names(result)),
    !any(c(x,y,"stock") %in% names(filters)))
  d <- result
  for(k in names(filters)) {
    stopifnot(length(filters[[k]])==1)
    d <- d[!is.na(d[[k]]) & d[[k]]==filters[[k]],,drop=FALSE]
  }
  if(!nrow(d)) stop("No matching scenarios; check filters.")
  if("alpha" %in% c(x,y)) d <- d[!is.na(d$alpha),,drop=FALSE]
  if(!nrow(d)) stop("No matching scenarios with defined axes.")
  if(anyDuplicated(d[,c("stock",x,y)]))
    stop("Multiple treatments per tile. Fix remaining parameters in filters; no pooling is performed.")
  factors <- function(k) {
    v <- unique(d[[k]])
    if(is.numeric(v)) return(sort(v))
    orderby <- switch(k,environment="p_bad",entanglement_state="entanglement_reference",
                      strike_state="strike_reference",NULL)
    if(!is.null(orderby) && orderby %in% names(d)) {
      values <- vapply(v,function(a) min(d[[orderby]][d[[k]]==a]),numeric(1))
      return(v[order(values,v)])
    }
    sort(v)
  }
  xx <- factors(x); yy <- factors(y); stocks <- intersect(c("CASM","HI","MX-COW"),unique(d$stock))
  stocks <- c(stocks,setdiff(unique(d$stock),stocks))
  risk <- metric %in% c("quasi_extinction_risk","extinction_risk","decline50")
  ispercent <- risk || metric=="median_relative"
  vals <- d[[metric]]; finite <- vals[is.finite(vals)]
  if(!length(finite)) stop("Response contains no finite values.")
  lim <- if(risk) c(0,1) else if(metric=="median_relative") c(0,max(1,finite)) else range(finite)
  if(diff(lim)==0) lim <- lim+c(-.5,.5)
  palette <- grDevices::colorRampPalette(c("#FFFFCC","#FED976","#FD8D3C","#F03B20","#800026"))(101)
  if(metric=="median_relative") palette <- rev(palette)
  label <- function(k) switch(k,environment="Environmental profile",
    entanglement_state="Entanglement mortality",strike_state="Vessel-strike mortality",
    entanglement_reference="Entanglement distribution location (regional deaths/year)",
    strike_reference="Vessel strike distribution location (regional deaths/year)",
    p_bad="Probability of an unfavorable environmental year",severity="Catastrophe intensity",
    recurrence_years="Mean catastrophe recurrence (years)",alpha="Shared density dependence (beta)",
    alpha_entanglement="Entanglement density dependence (beta)",alpha_strike="Vessel-strike density dependence (beta)",
    horizon="Projection horizon (years)",k)
  tick_label <- function(k,v) if(k %in% c("p_good","p_typical","p_bad","severity"))
    paste0(round(100*as.numeric(v),2),"%") else .evp_label(k,v)
  fmt <- function(v) if(ispercent) paste0(round(100*v,1),"%") else format(round(v,2),trim=TRUE)
  dir.create(plotdir,recursive=TRUE,showWarnings=FALSE)
  subtitle <- paste(vapply(names(filters),function(k) .evp_filter_label(k,filters[[k]]),character(1)),collapse=" | ")
  draw <- function() {
    layout(matrix(seq_len(length(stocks)+1),nrow=1),widths=c(rep(1,length(stocks)),.23))
    par(oma=c(5,4,4,1),mar=c(4.2,3.8,2.4,.8),las=1)
    for(stock in stocks) {
      z <- d[d$stock==stock,]
      mat <- matrix(NA_real_,length(xx),length(yy))
      mat[cbind(match(z[[x]],xx),match(z[[y]],yy))] <- z[[metric]]
      plot(c(.5,length(xx)+.5),c(.5,length(yy)+.5),type="n",axes=FALSE,
           xlab="",ylab="",xaxs="i",yaxs="i",main=.evp_label("stock",stock))
      for(i in seq_along(xx)) for(j in seq_along(yy)) {
        v <- mat[i,j]; ind <- if(is.finite(v)) 1+round(100*pmin(1,pmax(0,(v-lim[1])/diff(lim)))) else NA_integer_
        rect(i-.5,j-.5,i+.5,j+.5,col=if(is.na(ind)) "grey85" else palette[ind],border="white",lwd=.8)
        if(length(xx)*length(yy)<=36 && is.finite(v))
          text(i,j,fmt(v),cex=.8,col=if(ind>75 && metric!="median_relative" || ind<26 && metric=="median_relative") "white" else "black")
      }
      axis(1,at=seq_along(xx),labels=tick_label(x,xx),tick=FALSE,cex.axis=.75,las=2)
      axis(2,at=seq_along(yy),labels=tick_label(y,yy),tick=FALSE,cex.axis=.75,las=1)
    }
    par(mar=c(3,0,3,2.7))
    plot(c(0,1),lim,type="n",axes=FALSE,xlab="",ylab="",xaxs="i",yaxs="i")
    breaks <- seq(lim[1],lim[2],length.out=102)
    for(j in seq_len(101)) rect(0,breaks[j],1,breaks[j+1],col=palette[j],border=NA)
    at <- seq(lim[1],lim[2],length.out=5); axis(4,at=at,labels=fmt(at),las=1,cex.axis=.72)
    mtext(gsub("_"," ",metric),side=3,outer=TRUE,line=2,font=2,cex=1.2)
    mtext(subtitle,side=3,outer=TRUE,line=.7,cex=.7)
    mtext(label(x),side=1,outer=TRUE,line=2,cex=.95)
    mtext(label(y),side=2,outer=TRUE,line=2,cex=.95)
    mtext("Gray = not simulated; scenario grid, no interpolation.",side=1,outer=TRUE,line=.5,cex=.7)
  }
  grDevices::pdf(file.path(plotdir,paste0(name,".pdf")),width=12,height=6)
  tryCatch(draw(),finally=grDevices::dev.off())
  grDevices::png(file.path(plotdir,paste0(name,".png")),width=2160,height=1080,res=180)
  tryCatch(draw(),finally=grDevices::dev.off())
  invisible(d)
}

# Optional 3D dependency setup: install missing CRAN packages only.
# No installation occurs on source() or when using the 2D functions.
install_sensitivity_plot_packages <- function(export_html=TRUE,install_missing=TRUE,
  repos="https://cloud.r-project.org") {
  packages <- c("plotly",if(export_html) "htmlwidgets")
  missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing) && install_missing)
    utils::install.packages(missing,repos=repos,dependencies=NA)
  missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop("Missing plotting dependencies: ",paste(missing,collapse=", "),
    ". Run install_sensitivity_plot_packages() with an internet connection and writable R library.")
  invisible(setNames(vapply(packages,function(p) as.character(utils::packageVersion(p)),
    character(1)),packages))
}

# Interactive 3D response surface with two conditional sections and wall
# projections. Uses actual numeric treatment coordinates; Plotly joins adjacent
# simulated vertices visually, but no KDE, model fit or imputation is performed.
# Optional dependencies are installed on first use by default.
plot_sensitivity_surface_3d <- function(result,x,y,filters=list(),
  stock="CASM",metric="quasi_extinction_risk",
  x_slice=NULL,y_slice=NULL,wall=c("min","max"),show_points=TRUE,
  colorscale="Viridis",zlim=NULL,file=NULL,selfcontained=TRUE,
  install_missing=TRUE,plotdir="plots/sensitivity") {
  install_sensitivity_plot_packages(export_html=!is.null(file),install_missing=install_missing)
  wall <- match.arg(wall)
  stopifnot(is.character(x),is.character(y),length(x)==1L,length(y)==1L,x!=y,
    is.character(stock),length(stock)==1L,!is.na(stock),
    all(c("stock",x,y,metric,names(filters)) %in% names(result)),
    !any(c(x,y,"stock") %in% names(filters)),
    is.numeric(result[[x]]),is.numeric(result[[y]]),is.numeric(result[[metric]]))
  if(anyDuplicated(names(filters))) stop("A filter name was supplied more than once.")
  d <- result[!is.na(result$stock) & result$stock==stock,,drop=FALSE]
  for(k in names(filters)) {
    stopifnot(length(filters[[k]])==1L,!is.na(filters[[k]]))
    d <- d[!is.na(d[[k]]) & d[[k]]==filters[[k]],,drop=FALSE]
  }
  if(!nrow(d)) stop("No matching scenarios; check stock and filters.")
  if("alpha" %in% c(x,y)) d <- d[!is.na(d$alpha),,drop=FALSE]
  if(!nrow(d)) stop("No matching scenarios with defined axes.")
  if(anyDuplicated(d[,c(x,y)]))
    stop("Multiple treatments at an x/y coordinate. Fix remaining parameters in filters; no pooling is performed.")
  if(any(!is.finite(d[[x]]) | !is.finite(d[[y]])))
    stop("Both surface axes must be finite numeric values. Exclude no-event (Inf recurrence) rows when recurrence is an axis.")
  xx <- sort(unique(d[[x]])); yy <- sort(unique(d[[y]]))
  if(length(xx)<2L || length(yy)<2L)
    stop("A surface requires at least two distinct simulated levels on each axis.")
  # Plotly surface convention: rows are y levels and columns are x levels.
  z <- matrix(NA_real_,nrow=length(yy),ncol=length(xx))
  z[cbind(match(d[[y]],yy),match(d[[x]],xx))] <- d[[metric]]
  z[!is.finite(z)] <- NA_real_
  finite <- z[is.finite(z)]
  if(!length(finite)) stop("Response contains no finite values.")
  # A surface requires at least one complete quadrilateral of simulated values.
  nr <- nrow(z); nc <- ncol(z)
  complete <- is.finite(z[-nr,-nc,drop=FALSE]) & is.finite(z[-1,-nc,drop=FALSE]) &
    is.finite(z[-nr,-1,drop=FALSE]) & is.finite(z[-1,-1,drop=FALSE])
  if(!any(complete)) stop("No complete four-vertex cells; select a complete numeric scenario grid.")
  slice_index <- function(value,levels,axis_name) {
    if(is.null(value)) return(ceiling(length(levels)/2))
    stopifnot(is.numeric(value),length(value)==1L,is.finite(value))
    i <- which.min(abs(levels-value))
    if(abs(levels[i]-value)>sqrt(.Machine$double.eps)*max(1,abs(value),abs(levels[i])))
      stop(axis_name,"_slice must be a simulated level: ",paste(levels,collapse=", "))
    i
  }
  ix <- slice_index(x_slice,xx,"x"); iy <- slice_index(y_slice,yy,"y")
  risk <- metric %in% c("quasi_extinction_risk","extinction_risk","decline50")
  percent_z <- risk || metric=="median_relative"
  if(is.null(zlim)) zlim <- if(risk) c(0,1) else if(metric=="median_relative") c(0,max(1,finite)) else range(finite)
  stopifnot(is.numeric(zlim),length(zlim)==2L,all(is.finite(zlim)),zlim[1]<=zlim[2],
    min(finite)>=zlim[1],max(finite)<=zlim[2])
  if(diff(zlim)==0) zlim <- zlim+c(-.5,.5)
  label <- function(k) switch(k,
    entanglement_reference="Entanglement reference (regional deaths/year)",
    strike_reference="Vessel strike reference (regional deaths/year)",
    p_bad="Probability of an unfavorable environmental year",
    p_good="Probability of a favorable environmental year",
    p_typical="Probability of a typical environmental year",
    severity="Catastrophe intensity",
    recurrence_years="Mean catastrophe recurrence (years)",
    alpha="Shared density dependence (β)",
    alpha_entanglement="Entanglement density dependence (β)",alpha_strike="Vessel-strike density dependence (β)",
    horizon="Projection horizon (years)",
    quasi_extinction_risk="Quasi-extinction probability",
    extinction_risk="Extinction probability",
    decline50="Probability of terminal decline ≥50%",
    median_relative="Median abundance / initial abundance",
    mean_annualized_growth_pct="Mean annualized population growth (%)",gsub("_"," ",k))
  is_pct_axis <- function(k) k %in% c("p_good","p_typical","p_bad","severity")
  fmt_value <- function(k,v) if(is_pct_axis(k)) paste0(format(100*v,trim=TRUE),"%") else format(v,trim=TRUE)
  axis_options <- function(k) {
    a <- list(title=list(text=label(k)))
    if(is_pct_axis(k)) a$tickformat <- ".0%"
    a
  }
  za <- list(title=list(text=label(metric)),range=zlim)
  if(percent_z) za$tickformat <- ".0%"
  cb <- list(title=list(text=label(metric)))
  if(percent_z) cb$tickformat <- ".0%"
  # Escape literal labels in hover where required; label values are fixed
  # column labels, not arbitrary HTML input.
  xfmt <- if(is_pct_axis(x)) ":.1%" else ":.4g"
  yfmt <- if(is_pct_axis(y)) ":.1%" else ":.4g"
  zfmt <- if(percent_z) ":.1%" else ":.4g"
  hover <- paste0(label(x),": %{x",xfmt,"}<br>",label(y),": %{y",yfmt,
                  "}<br>",label(metric),": %{z",zfmt,"}<extra></extra>")
  p <- plotly::plot_ly(x=xx,y=yy,z=z,type="surface",
    colorscale=colorscale,cmin=zlim[1],cmax=zlim[2],connectgaps=FALSE,
    colorbar=cb,hovertemplate=hover,name="Simulated response",showscale=TRUE)
  if(show_points) {
    valid <- is.finite(d[[metric]])
    p <- plotly::add_trace(p,type="scatter3d",mode="markers",inherit=FALSE,
      x=d[[x]][valid],y=d[[y]][valid],z=d[[metric]][valid],
      marker=list(size=3,color="#FAFAFA",line=list(color="#333333",width=1)),
      hovertemplate=hover,name="Simulated grid points",showlegend=TRUE)
  }
  # The red lines are conditional sections ON the surface. The black
  # lines have identical response values, translated to the side walls.
  xwall <- if(wall=="min") min(xx) else max(xx)
  ywall <- if(wall=="min") min(yy) else max(yy)
  add_section <- function(p,xv,yv,zv,nm,col,dash,show=TRUE) {
    plotly::add_trace(p,type="scatter3d",mode="lines",inherit=FALSE,
      x=xv,y=yv,z=zv,connectgaps=FALSE,
      line=list(color=col,width=5,dash=dash),name=nm,showlegend=show,
      hoverinfo="skip")
  }
  p <- add_section(p,rep(xx[ix],length(yy)),yy,z[,ix],
    paste0("Section: ",label(x)," = ",fmt_value(x,xx[ix])),"#C92C36","dash")
  p <- add_section(p,rep(xwall,length(yy)),yy,z[,ix],
    "Projected section","#181818","solid")
  p <- add_section(p,xx,rep(yy[iy],length(xx)),z[iy,],
    paste0("Section: ",label(y)," = ",fmt_value(y,yy[iy])),"#C92C36","dash")
  p <- add_section(p,xx,rep(ywall,length(xx)),z[iy,],
    "Projected section","#181818","solid",show=FALSE)
  subtitle <- if(length(filters)) paste(vapply(names(filters),function(k) .evp_filter_label(k,filters[[k]]),character(1)),collapse=" | ") else ""
  p <- plotly::layout(p,title=list(text=paste0(.evp_label("stock",stock)," — ",label(metric),
      if(nzchar(subtitle)) paste0("<br><sup>",subtitle,"</sup>") else "")),
    scene=list(xaxis=axis_options(x),yaxis=axis_options(y),zaxis=za,
      aspectmode="cube",camera=list(eye=list(x=1.5,y=1.5,z=.9))),
    legend=list(orientation="h",x=0,y=-.05),margin=list(l=0,r=0,b=80,t=85))
  if(!is.null(file)) {
    if(!requireNamespace("htmlwidgets",quietly=TRUE))
      stop("Install htmlwidgets for HTML export.")
    stopifnot(is.character(file),length(file)==1L,!is.na(file),nzchar(file))
    # A bare filename uses the existing sensitivity plot directory.
    # Explicit paths are honored; no file is written when file=NULL.
    if(dirname(file)==".") file <- file.path(plotdir,basename(file))
    dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
    htmlwidgets::saveWidget(p,file=file,selfcontained=selfcontained)
    message("Saved 3D sensitivity surface: ",normalizePath(file,mustWork=TRUE))
  }
  p
}
