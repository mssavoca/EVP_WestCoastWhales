# Revision 1.4: original catastrophe analysis plus optional full sensitivity workflow.
run_catastrophe_scenarios <- function(n=1000L, seed=42L, horizons=c(10,25,50,75,100), outdir='outputs/catastrophe', plots=TRUE, plotdir=if(outdir=='outputs/catastrophe') 'plots/catastrophe' else file.path(outdir,'plots'),
  sensitivity=FALSE, baseline=TRUE,
  sensitivity_outdir=if(outdir=='outputs/catastrophe') 'outputs/sensitivity_R_registry' else file.path(outdir,'sensitivity_R_registry'),
  sensitivity_plotdir=plotdir) {
  stopifnot(n>=1,n==as.integer(n),all(horizons>=1),all(horizons==as.integer(horizons)))
  stopifnot(is.logical(sensitivity),length(sensitivity)==1L,!is.na(sensitivity),
    is.logical(baseline),length(baseline)==1L,!is.na(baseline),baseline || sensitivity)
  if(sensitivity && !file.exists("run_population_sensitivity.R"))
    stop("Place run_population_sensitivity.R beside the catastrophe runner in EVP_stock_extension.")
  run_sensitivity <- function() {
    source("run_population_sensitivity.R",local=TRUE)
    run_population_sensitivity(n=n,seed=seed,horizons=horizons,
      outdir=sensitivity_outdir,plots=plots,plotdir=sensitivity_plotdir)
  }
  if(!baseline) {
    return(invisible(list(sensitivity=run_sensitivity())))
  }
  years <- max(horizons)
  read <- function(f) read.csv(file.path('metadata/scenarios',paste0(f,'.csv')),stringsAsFactors=FALSE)
  d <- read('stock_parameters'); m <- read('mortality_scenarios'); s <- read('sustained_scenarios'); cfg <- subset(read('experiment_settings'),experiment=='sustained')
  d <- d[tolower(as.character(d$project_population))=='true',]
  stocks <- c('CASM','HI','MX-COW','MX-NP'); a <- read('stock_apportionment'); ep <- setNames(a$probability,a$stock)[stocks]
  cache <- readRDS('metadata/derived/entanglement_apportionment.rds')
  stopifnot(requireNamespace('ApportionMnStocks',quietly=TRUE),identical(utils::packageDescription('ApportionMnStocks')$RemoteSha,cache$sha),all(a$commit_sha==cache$sha),max(abs(ep-cache$prob[stocks]))<1e-7,abs(sum(ep)-1)<1e-7,all(d$N0>0),all(d$K>0),all(d$stock %in% stocks),nrow(cfg)==1)
  warning('Vessel strike allocation uses provisional entanglement geography.')
  draw <- function(state,source) {
    z <- m[m$mortality_state==state & m$source==source,]; stopifnot(nrow(z)==1,z$normal_sd>0,z$min<=z$max,z$min>=0)
    round(qnorm(runif(n*years,pnorm(z$min,z$normal_location,z$normal_sd),pnorm(z$max,z$normal_location,z$normal_sd)),z$normal_location,z$normal_sd))
  }
  alloc <- function(x) vapply(x,function(k) as.numeric(rmultinom(1,k,ep)),numeric(4))
  grid <- rbind(data.frame(interval=Inf,severity=0),expand.grid(interval=c(10,25,50,100),severity=c(.01,.05,.10,.20)))
  set.seed(seed); summaries <- trajectories <- scenarios <- recovery <- list(); k <- h <- 0L
  for(j in seq_len(nrow(s))) {
    env <- s$environment_state[j]; mort <- s$mortality_state[j]
    E <- alloc(draw(mort,'entanglement')); V <- alloc(draw(mort,'vessel_strike'))
    for(i in seq_len(nrow(d))) {
      z <- d[i,]; ix <- match(z$stock,stocks); r <- z[[paste0('r_',env)]]
      e <- matrix(E[ix,],n,years); v <- matrix(V[ix,],n,years); u <- matrix(runif(n*years),n,years)
      for(g in seq_len(nrow(grid))) {
        k <- k+1L; interval <- grid$interval[g]; severity <- grid$severity[g]; event <- u < 1/interval
        x <- y <- w <- matrix(z$N0,n,years+1); cd <- ed <- vd <- matrix(0,n,years)
        first <- rep(NA_integer_,n); target <- rep(NA_real_,n); recovered <- rep(NA_integer_,n)
        for(t in seq_len(years)) {
          available <- pmax(0,x[,t]+r*x[,t]*(1-x[,t]/z$K))
          total <- e[,t]+v[,t]; scale <- pmin(1,available/pmax(total,1))
          ed[,t] <- e[,t]*scale; vd[,t] <- v[,t]*scale
          remaining <- pmax(0,available-ed[,t]-vd[,t]); cd[,t] <- remaining*severity*event[,t]
          x[,t+1] <- remaining-cd[,t]
          y[,t+1] <- pmax(0,y[,t]+r*y[,t]*(1-y[,t]/z$K)-total)
          w[,t+1] <- pmax(0,w[,t]+r*w[,t]*(1-w[,t]/z$K))
          new <- is.na(first)&cd[,t]>0; first[new] <- t; target[new] <- remaining[new]
          hit <- !is.na(first)&is.na(recovered)&t>first&x[,t+1]>=target; recovered[hit] <- t-first[hit]
        }
        if(severity==0) stopifnot(max(abs(x-y))<1e-7)
        key <- data.frame(scenario_id=k,stock=z$stock,environment=env,mortality=mort,recurrence_years=interval,severity=severity)
        scenarios[[k]] <- key
        trajectories[[k]] <- cbind(key,year=0:years,median=apply(x,2,median),q10=apply(x,2,quantile,.1),q90=apply(x,2,quantile,.9),median_no_catastrophe=apply(y,2,median),median_no_mortality=apply(w,2,median))
        for(t in horizons) {
          h <- h+1L; f <- x[,t+1]; b <- y[,t+1]; nm <- w[,t+1]; minimum <- apply(x[,seq_len(t+1),drop=FALSE],1,min)
          summaries[[h]] <- cbind(key,horizon=t,replicates=n,median_abundance=median(f),q10=unname(quantile(f,.1)),q90=unname(quantile(f,.9)),mean_annualized_growth_pct=mean((f/z$N0)^(1/t)-1)*100,decline10=mean(f<=.9*z$N0),decline25=mean(f<=.75*z$N0),decline50=mean(f<=.5*z$N0),extinction_risk=mean(minimum<=0),quasi_extinction_risk=mean(minimum<=cfg$quasi_extinction_fraction_N0*z$N0),event_probability=mean(rowSums(event[,seq_len(t),drop=FALSE])>0),median_no_catastrophe=median(b),median_no_mortality=median(nm),mean_paired_catastrophe_loss=mean(b-f),mean_paired_total_loss=mean(nm-f),mean_entanglement_deaths=mean(rowSums(ed[,seq_len(t),drop=FALSE])),mean_strike_deaths=mean(rowSums(vd[,seq_len(t),drop=FALSE])),mean_catastrophe_deaths=mean(rowSums(cd[,seq_len(t),drop=FALSE])))
          exposed <- !is.na(first)&first<=t; success <- exposed&!is.na(recovered)&first+recovered<=t
          recovery[[h]] <- cbind(key,horizon=t,n_exposed=sum(exposed),n_recovered=sum(success),recovery_fraction=if(any(exposed))sum(success)/sum(exposed) else NA_real_,median_years_recovered=if(any(success))median(recovered[success]) else NA_real_)
        }
      }
    }
  }
  out <- list(scenarios=do.call(rbind,scenarios),summary=do.call(rbind,summaries),trajectories=do.call(rbind,trajectories),recovery=do.call(rbind,recovery))
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  for(nm in names(out)) write.csv(out[[nm]],file.path(outdir,paste0('catastrophe_',nm,'.csv')),row.names=FALSE)
  write.csv(data.frame(seed=seed,replicates=n,horizons=paste(horizons,collapse=';'),quasi_extinction_fraction=cfg$quasi_extinction_fraction_N0),file.path(outdir,'catastrophe_settings.csv'),row.names=FALSE)
  if(plots) {
    source("plot_population_scenarios.R", local=TRUE)
    plot_catastrophe_scenarios(outdir,plotdir)
  }
  if(sensitivity) out$sensitivity <- run_sensitivity()
  invisible(out)
}
