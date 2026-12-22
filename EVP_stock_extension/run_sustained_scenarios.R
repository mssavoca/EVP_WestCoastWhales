# EVP sustained experiment, revision 1.0. CSV-driven preliminary model.
run_sustained_scenarios <- function(n = NULL, seed = 42L, include_strikes = TRUE) {
  read <- function(f) read.csv(file.path('metadata/scenarios', paste0(f,'.csv')), stringsAsFactors=FALSE)
  d <- read('stock_parameters'); m <- read('mortality_scenarios'); s <- read('sustained_scenarios'); cfg <- subset(read('experiment_settings'), experiment=='sustained')
  if(is.null(n)) n <- cfg$replicates
  years <- cfg$years; stopifnot(n>=1, years>=1, n==as.integer(n))
  stocks <- c('CASM','HI','MX-COW','MX-NP')
  a <- read('stock_apportionment'); ep <- setNames(a$probability,a$stock)[stocks]
  if(!requireNamespace('ApportionMnStocks',quietly=TRUE)) stop('Install pinned ApportionMnStocks first')
  pkg <- utils::packageDescription('ApportionMnStocks'); cache <- readRDS('metadata/derived/entanglement_apportionment.rds')
  stopifnot(identical(pkg$RemoteSha,cache$sha), all(a$commit_sha==cache$sha), max(abs(ep-cache$prob[stocks]))<1e-7, abs(sum(ep)-1)<1e-7)
  # Vessel strike geography is provisional, not empirical strike locations.
  sp <- ep
  if(include_strikes) {
    warning('Using entanglement geography as provisional vessel-strike proxy')
  }
  d <- d[tolower(as.character(d$project_population))=='true',]; stopifnot(all(d$N0>0),all(d$K>0),all(d$stock %in% stocks))
  draw <- function(state,source) {
    z <- m[m$mortality_state==state & m$source==source,]; stopifnot(nrow(z)==1,z$normal_sd>0,z$min<=z$max)
    lo <- pnorm(z$min,z$normal_location,z$normal_sd); hi <- pnorm(z$max,z$normal_location,z$normal_sd)
    round(qnorm(runif(n*years,lo,hi),z$normal_location,z$normal_sd))
  }
  alloc <- function(x,p) { a <- vapply(x,function(k) as.numeric(rmultinom(1,k,p)),numeric(4)); stopifnot(all(colSums(a)==x)); a }
  set.seed(seed); results <- list(); trajectories <- list(); k <- 0L
  for(j in seq_len(nrow(s))) {
    env <- s$environment_state[j]; mort <- s$mortality_state[j]
    E <- alloc(draw(mort,'entanglement'),ep)
    S <- if(include_strikes) alloc(draw(mort,'vessel_strike'),sp) else matrix(0,4,n*years)
    for(i in seq_len(nrow(d))) {
      z <- d[i,]; ix <- match(z$stock,stocks); r <- z[[paste0('r_',env)]]
      e <- matrix(E[ix,],n,years); v <- matrix(S[ix,],n,years)
      x <- y <- matrix(z$N0,n,years+1)
      for(t in seq_len(years)) {
        x[,t+1] <- pmax(0,x[,t]+r*x[,t]*(1-x[,t]/z$K)-e[,t]-v[,t])
        y[,t+1] <- pmax(0,y[,t]+r*y[,t]*(1-y[,t]/z$K))
      }
      g <- (x[,2]/z$N0-1)*100; final <- x[,years+1]; k <- k+1L
      results[[k]] <- data.frame(stock=z$stock,environment=env,mortality=mort,replicates=n,years=years,mean_entanglement_deaths=mean(e),mean_strike_deaths=mean(v),first_year_growth_pct=mean(g),no_human_mortality_growth_pct=mean(y[,2]/z$N0-1)*100,first_year_decline_probability=mean(g<0),median_final_abundance=median(final),final_q10=unname(quantile(final,.1)),final_q90=unname(quantile(final,.9)),median_final_no_mortality=median(y[,years+1]),quasi_extinction_risk=mean(apply(x,1,min)<=cfg$quasi_extinction_fraction_N0*z$N0))
      trajectories[[k]] <- data.frame(stock=z$stock,environment=env,mortality=mort,year=0:years,median=apply(x,2,median),q10=apply(x,2,quantile,.1),q90=apply(x,2,quantile,.9),no_mortality=apply(y,2,median))
    }
  }
  out <- list(summary=do.call(rbind,results),trajectories=do.call(rbind,trajectories))
  dir.create('outputs',showWarnings=FALSE); suffix <- if(include_strikes) 'all_mortality' else 'entanglement_only'
  write.csv(out$summary,file.path('outputs',paste0('sustained_summary_',suffix,'.csv')),row.names=FALSE)
  write.csv(out$trajectories,file.path('outputs',paste0('sustained_trajectories_',suffix,'.csv')),row.names=FALSE)
  invisible(out)
}
