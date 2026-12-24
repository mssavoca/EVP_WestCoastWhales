# Revision 1.8: registry-driven factorial sensitivity experiment, no existing files overwritten.
run_population_sensitivity <- function(n=1000L,seed=42L,
  horizons=c(10L,25L,50L,75L,100L),outdir="outputs/sensitivity_R_registry",
  plots=FALSE,plotdir="plots/catastrophe") {
  stopifnot(n>=1,n==as.integer(n),all(horizons>=1),all(horizons==as.integer(horizons)))
  years <- max(horizons); n <- as.integer(n)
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
  # One registry row per treatment; preserve legacy chronic mortality rows.
  rows <- function(src) m[m$source==src, , drop=FALSE]
  ee_tab <- rows("entanglement"); vv_tab <- rows("vessel_strike")
  cl <- rows("climate"); sc <- rows("scaling"); ca <- rows("catastrophe")
  for(tab in list(ee_tab,vv_tab,sc,ca))
    stopifnot(nrow(tab)>0,!anyNA(tab$mortality_state),!anyDuplicated(tab$mortality_state))
  stopifnot(nrow(cl)>0,!anyDuplicated(cl[,c("mortality_state","environment_mode")]),
    all(cl$environment_mode %in% c("fixed","iid","persistent")),
    all(is.finite(sc$alpha)),all(sc$alpha>=0),!anyDuplicated(sc$alpha),sum(sc$alpha==0)==1,
    !anyDuplicated(ca[,c("recurrence_years","severity")]),
    all(is.finite(ca$severity)),all(ca$severity>=0 & ca$severity<=1),
    all(ca$recurrence_years>=1),
    all((ca$severity>0)==is.finite(ca$recurrence_years)),
    sum(ca$severity==0 & is.infinite(ca$recurrence_years))==1)
  hz <- data.frame(recurrence_years=ca$recurrence_years,severity=ca$severity,
                   catastrophe_state=ca$mortality_state)
  grid <- do.call(rbind,lapply(seq_len(nrow(sc)),function(j)
    transform(hz,alpha=sc$alpha[j],scaling_state=sc$mortality_state[j])))
  J <- nrow(grid); H <- nrow(hz)
  zero_h <- which(hz$severity==0); zero_a <- which(sc$alpha==0)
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
          factor <- sweep(N/N0,2,grid$alpha,"^")
          E <- e[,t]*factor; V <- v[,t]*factor; total <- E+V
          cap <- pmin(available/ifelse(total>0,total,1),1)
          E <- E*cap; V <- V*cap
          remaining <- pmax(available-E-V,0)
          event <- outer(hu[,t],1/grid$recurrence_years,"<")
          C <- sweep(remaining*event,2,grid$severity,"*")
          N <- remaining-C
          ed <- ed+E; vd <- vd+V; cd <- cd+C
          minimum <- pmin(minimum,N)
          stopifnot(all(N>=0),all(is.finite(N)))
          if(!t %in% horizons) next
          nocat <- N[,rep(seq(zero_h,J,by=H),each=H),drop=FALSE]
          constant <- N[,rep(seq_len(H)+(zero_a-1L)*H,nrow(sc)),drop=FALSE]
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
    all(abs(result$mean_paired_scaling_difference[result$alpha==0])<1e-7))
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  write.csv(result,file.path(outdir,"sensitivity_summary.csv"),row.names=FALSE)
  write.csv(cl,file.path(outdir,"environment_profiles.csv"),row.names=FALSE)
  write.csv(m,file.path(outdir,"scenario_registry.csv"),row.names=FALSE)
  write.csv(data.frame(seed=seed,replicates=n,quasi_extinction_fraction=q,
    engine="R"),file.path(outdir,"sensitivity_settings.csv"),row.names=FALSE)
  # No automatic sensitivity figures. Retain the old arguments for
  # backward compatibility; they do not enable bulk plot generation.
  if(isTRUE(plots)) message("Sensitivity results saved. Call plot_sensitivity_surface_3d() explicitly for a requested figure.")
  invisible(result)
}

# Base graphics for portability (no ggplot2/S7 requirement). Savoca palette.
plot_population_sensitivity <- function(result,plotdir="plots/catastrophe") {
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
        plot(range(d$horizon),c(0,ymax),type="n",xlab="",ylab="",main=paste(stock,env))
        abline(h=if(metric=="median_relative") 1 else 0,col="grey70")
        for(j in seq_along(c(0,.5,1))) for(cat in c(FALSE,TRUE)) {
          a <- c(0,.5,1)[j]; s <- d[d$alpha==a & (d$severity>0)==cat,]; s <- s[order(s$horizon),]
          lines(s$horizon,s[[metric]],col=palette[j],lwd=2,lty=if(cat) 1 else 2,type="b",pch=16,cex=.65)
        }
      }
      mtext(paste(metric,mode,"| typical chronic mortality"),side=3,outer=TRUE,line=1)
      mtext("Years | blue: absolute; ochre: partial; red: proportional | solid: catastrophe; dashed: none",side=1,outer=TRUE,line=1,cex=.8)
    }
    name <- paste(metric,mode,sep="_")
    grDevices::pdf(file.path(plotdir,paste0(name,".pdf")),width=11,height=8); draw(); dev.off()
    grDevices::png(file.path(plotdir,paste0(name,".png")),width=1800,height=1300,res=170); draw(); dev.off()
  }
}

# Severity-response comparisons, retaining the no-catastrophe reference.
plot_catastrophe_severity_sensitivity <- function(result,plotdir="plots/catastrophe",
  recurrence=25,horizon=100) {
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
          plot(c(0,30),c(0,100*ymax),type="n",xlab="",ylab="",main=paste(stock,env),xaxt="n")
          axis(1,at=seq(0,30,10))
          abline(h=if(metric=="median_relative") 100 else 0,col="grey70")
          for(j in seq_along(c(0,.5,1))) {
            a <- c(0,.5,1)[j]; z <- s[s$alpha==a,]; z <- z[order(z$severity),]
            lines(100*z$severity,100*z[[metric]],col=palette[j],lwd=2,type="b",pch=16,cex=.65)
          }
        }
        mtext(paste(metric,"(%) |",mode,"environment |",mort,"chronic mortality"),side=3,outer=TRUE,line=1)
        mtext(paste0("Event loss (%) | ",recurrence,"-year mean recurrence, ",horizon,"-year horizon"),side=1,outer=TRUE,line=2)
        mtext("Blue: absolute | ochre: partial | red: proportional",side=1,outer=TRUE,line=.7,cex=.8)
      }
      name <- paste("severity",metric,mode,mort,sep="_")
      grDevices::pdf(file.path(plotdir,paste0(name,".pdf")),width=11,height=8); draw(); dev.off()
      grDevices::png(file.path(plotdir,paste0(name,".png")),width=1800,height=1300,res=170); draw(); dev.off()
    }
}

# Risk surfaces at the simulated grid points; no smoothing or interpolation.
# mode can be fixed, iid, or persistent. Each PDF has one page per environment
# profile x chronic mortality regime, with rows = stocks, columns = scaling.
plot_catastrophe_surfaces <- function(result,plotdir="plots/catastrophe",
  mode="persistent",horizon=100,recurrence=25) {
  stopifnot(mode %in% c("fixed","iid","persistent"))
  dir.create(plotdir,recursive=TRUE,showWarnings=FALSE)
  palette <- grDevices::colorRampPalette(c("#FFFFCC","#FED976","#FD8D3C","#F03B20","#800026"))(101)
  states <- c("good","typical","bad")
  alpha <- c(0,.5,1)
  alpha_names <- c("Absolute deaths","Partial scaling","Proportional deaths")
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
        if(j==3) mtext(stocks[i],side=4,line=.2,las=0,cex=.85,font=2)
      }
      par(mar=c(3,0,3,2.5))
      plot(c(0,1),c(0,100),type="n",axes=FALSE,xlab="",ylab="",xaxs="i")
      for(k in seq_len(100)) rect(0,k-1,1,k,col=palette[k],border=NA)
      axis(4,at=seq(0,100,25),labels=paste0(seq(0,100,25),"%"),las=1,cex.axis=.75)
      mtext(paste(env,"environment |",mort,"chronic mortality"),side=3,outer=TRUE,line=2,font=2,cex=1.2)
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
    entanglement_state="Entanglement scenario",strike_state="Vessel strike scenario",
    entanglement_reference="Entanglement distribution location (regional deaths/year)",
    strike_reference="Vessel strike distribution location (regional deaths/year)",
    p_bad="Probability of a bad environmental year",severity="Catastrophe intensity",
    recurrence_years="Mean catastrophe recurrence (years)",alpha="Mortality scaling exponent",
    horizon="Projection horizon (years)",k)
  tick_label <- function(k,v) if(k %in% c("p_good","p_typical","p_bad","severity"))
    paste0(round(100*as.numeric(v),2),"%") else as.character(v)
  fmt <- function(v) if(ispercent) paste0(round(100*v,1),"%") else format(round(v,2),trim=TRUE)
  dir.create(plotdir,recursive=TRUE,showWarnings=FALSE)
  subtitle <- paste(paste(names(filters),unlist(filters),sep=" = "),collapse=" | ")
  draw <- function() {
    layout(matrix(seq_len(length(stocks)+1),nrow=1),widths=c(rep(1,length(stocks)),.23))
    par(oma=c(5,4,4,1),mar=c(4.2,3.8,2.4,.8),las=1)
    for(stock in stocks) {
      z <- d[d$stock==stock,]
      mat <- matrix(NA_real_,length(xx),length(yy))
      mat[cbind(match(z[[x]],xx),match(z[[y]],yy))] <- z[[metric]]
      plot(c(.5,length(xx)+.5),c(.5,length(yy)+.5),type="n",axes=FALSE,
           xlab="",ylab="",xaxs="i",yaxs="i",main=stock)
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
    p_bad="Probability of a bad environmental year",
    p_good="Probability of a good environmental year",
    p_typical="Probability of a typical environmental year",
    severity="Catastrophe intensity",
    recurrence_years="Mean catastrophe recurrence (years)",
    alpha="Mortality scaling exponent",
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
  subtitle <- if(length(filters)) paste(paste(names(filters),unlist(filters),sep=" = "),collapse=" | ") else ""
  p <- plotly::layout(p,title=list(text=paste0(stock," — ",label(metric),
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
