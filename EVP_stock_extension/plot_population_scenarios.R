# Revision 1.3: Savoca Figure 4/5 palette, line weights and typography.
# Plotting only; simulation outputs are unchanged.
.population_plots <- function(s, tr, experiment, outdir, recovery=NULL) {
  if (!requireNamespace('ggplot2', quietly=TRUE)) stop('Install ggplot2 first')
  library(ggplot2)
  d <- read.csv('metadata/scenarios/stock_parameters.csv')
  stopifnot(!anyDuplicated(d$stock), all(tr$stock %in% d$stock))
  tr$N0 <- d$N0[match(tr$stock,d$stock)]; tr$K <- d$K[match(tr$stock,d$stock)]
  s$N0 <- d$N0[match(s$stock,d$stock)]
  states <- c('good','typical','bad'); cols <- c(good='#2F5D8A',typical='#8C6D31',bad='#A52A2A')
  for (v in c('environment','mortality')) { tr[[v]] <- factor(tr[[v]],states); s[[v]] <- factor(s[[v]],states) }
  dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  theme_set_old <- theme_get(); on.exit(theme_set(theme_set_old),add=TRUE)
  theme_set(theme_classic(base_size=13)+theme(legend.position='right',plot.title=element_text(face='bold',size=16),plot.subtitle=element_text(size=10.5),strip.text=element_text(face='bold',size=12),strip.background=element_blank(),legend.title=element_text(face='bold'),panel.spacing=grid::unit(1,'lines'),plot.caption=element_text(hjust=0),legend.key.width=grid::unit(1.2,'cm')))
  env_labels <- c(good='Good environment',typical='Typical environment',bad='Bad environment')
  facets <- function(free='fixed') facet_grid(stock~environment,scales=free,labeller=labeller(environment=env_labels))
  risk_scale <- function() scale_fill_gradient(low='#F1F4F7',high='#A52A2A',limits=c(0,1),labels=scales::percent,na.value='grey65',guide=guide_colourbar(barheight=grid::unit(45,'mm')))
  save <- function(p,name,w=12,h=8) {
    for(ext in c('png','pdf')) ggsave(file.path(outdir,paste0(name,'.',ext)),p,width=w,height=h,dpi=300)
  }
  if(experiment=='catastrophe') {
    # Selected illustrative treatment; full frequency/severity grid in risk plots.
    a <- subset(tr, severity==0 | (recurrence_years==25 & severity==.10))
    a$treatment <- ifelse(a$severity==0,'No catastrophe','25-year recurrence; 10% loss')
    a <- subset(a,mortality=='typical')
    p <- ggplot(a,aes(year,median,colour=treatment,fill=treatment))+geom_ribbon(aes(ymin=q10,ymax=q90),alpha=.15,colour=NA)+geom_line(linewidth=1.3)+facets('free_y')+scale_colour_manual(values=c('No catastrophe'='#2F5D8A','25-year recurrence; 10% loss'='#A52A2A'))+scale_fill_manual(values=c('No catastrophe'='#2F5D8A','25-year recurrence; 10% loss'='#A52A2A'))+scale_y_continuous(labels=scales::comma)
    save(p+geom_hline(aes(yintercept=N0),linetype='dashed',colour='grey35')+geom_hline(aes(yintercept=K),linetype='dotted',colour='grey35')+labs(x='Years',y='Abundance',title='Catastrophic mortality: typical chronic mortality',colour=NULL,fill=NULL),'trajectories')
    b <- subset(s,severity>0)
    for(metric in c('quasi_extinction_risk','decline10','decline25','decline50','mean_annualized_growth_pct','mean_paired_catastrophe_loss')) {
      for(st in unique(b$stock)) {
        q <- subset(b,stock==st & mortality=='typical')
        p <- ggplot(q,aes(factor(recurrence_years),factor(100*severity),fill=.data[[metric]]))+geom_tile(colour='white',linewidth=.6)+facet_grid(environment~horizon,labeller=labeller(environment=env_labels,horizon=function(x) paste(x,'yr')))+labs(x='Mean recurrence (years)',y='Event loss (%)',title=paste(st,metric,'(typical chronic mortality)'),fill=metric)
        if(metric %in% c('quasi_extinction_risk','decline10','decline25','decline50')) p <- p+risk_scale()+geom_text(aes(label=scales::percent(.data[[metric]],accuracy=1),colour=.data[[metric]]>.55),size=2.7)+scale_colour_manual(values=c('TRUE'='white','FALSE'='grey15'),guide='none')
        save(p,paste(metric,st,sep='_'),14,7)
      }
    }
    if(!is.null(recovery)) {
      q <- subset(recovery,severity>0 & recurrence_years==25 & severity==.10 & mortality=='typical')
      save(ggplot(q,aes(horizon,recovery_fraction,colour=environment))+geom_line(linewidth=1.1)+geom_point(size=2.5)+facet_wrap(~stock)+scale_colour_manual(values=cols)+scale_y_continuous(limits=c(0,1),labels=scales::percent)+labs(x='Years',y='Fraction recovered among exposed',title='Observed recovery after first damaging event'),'recovery')
    }
    s <- subset(s,severity==0 | (recurrence_years==25 & severity==.10)); s$treatment <- ifelse(s$severity==0,'No catastrophe','25-year recurrence; 10% loss')
    save(ggplot(s,aes(horizon,mean_annualized_growth_pct,colour=mortality,linetype=treatment))+geom_hline(yintercept=0,colour='grey50')+geom_line(linewidth=1.1)+facets()+scale_colour_manual(values=cols)+labs(x='Years',y='Mean annualized growth (%)',title='Population growth with and without catastrophes'),'growth')
  } else {
    tr <- subset(tr,year<=100)
    base <- unique(tr[c('stock','environment','year','no_mortality','N0','K')])
    refs <- unique(tr[c('stock','environment','N0','K')])
    for(relative in c(FALSE,TRUE)) {
      z <- tr; bb <- base
      z$den <- if(relative) z$N0 else 1
      bb$den <- if(relative) bb$N0 else 1
      p <- ggplot(z,aes(year,median/den,colour=mortality,fill=mortality))+
        geom_hline(data=refs,aes(yintercept=if(relative) 1 else N0),inherit.aes=FALSE,linetype='dashed',colour='grey35',linewidth=.5)+
        geom_hline(data=refs,aes(yintercept=if(relative) K/N0 else K),inherit.aes=FALSE,linetype='dotted',colour='grey45',linewidth=.5)+
        geom_ribbon(aes(ymin=q10/den,ymax=q90/den),alpha=.18,colour=NA)+
        geom_line(linewidth=1.3)+
        geom_line(data=bb,aes(year,no_mortality/den),inherit.aes=FALSE,colour='grey15',linetype='longdash',linewidth=.65)+
        facets('free_y')+scale_colour_manual(values=cols,name='Chronic mortality')+scale_fill_manual(values=cols,name='Chronic mortality')+
        scale_x_continuous(breaks=seq(0,100,25))+
        scale_y_continuous(labels=if(relative) scales::percent else scales::comma)+
        labs(x='Years',y=if(relative) 'Percent of initial abundance' else 'Humpback whale abundance',title=if(relative) 'Relative population abundance' else 'Population response to sustained mortality',subtitle='Median and 10th-90th percentiles',caption='Long dash: no human mortality; short dash: initial abundance; dotted: carrying capacity. Y scales vary by stock.')
      save(p,if(relative) 'relative_abundance' else 'trajectories')
    }
    save(ggplot(s,aes(mortality,first_year_growth_pct,colour=mortality))+
      geom_hline(yintercept=0,colour='grey55',linewidth=.5)+
      geom_segment(aes(xend=mortality,yend=no_human_mortality_growth_pct),linewidth=1.1)+
      geom_point(size=3)+geom_point(aes(y=no_human_mortality_growth_pct),shape=21,fill='white',colour='grey15',size=3)+
      facets()+scale_colour_manual(values=cols,guide='none')+labs(x='Chronic mortality',y='First-year growth (%)',title='Initial population growth',subtitle='Open circles: no human mortality; filled points: modeled chronic mortality'),'first_year_growth')
    q <- subset(tr,year %in% c(10,25,50,75,100)); q$growth <- ifelse(q$median>0,100*((q$median/q$N0)^(1/q$year)-1),NA_real_)
    q$collapsed <- q$median==0
    floor_y <- min(c(0,q$growth),na.rm=TRUE)-1
    save(ggplot(q,aes(year,growth,colour=mortality))+geom_hline(yintercept=0,colour='grey55')+
      geom_line(linewidth=1.1,na.rm=TRUE)+geom_point(size=2.5,na.rm=TRUE)+
      geom_point(data=subset(q,collapsed),aes(y=floor_y),shape=4,size=3,stroke=1.2)+
      facets()+scale_colour_manual(values=cols,name='Chronic mortality')+scale_x_continuous(breaks=c(10,25,50,75,100))+
      labs(x='Years',y='Annualized growth of median abundance (%)',title='Population growth over management horizons',caption='Crosses at the bottom indicate zero median abundance, not a growth-rate value.'),'growth')
    save(ggplot(s,aes(mortality,environment,fill=quasi_extinction_risk))+geom_tile(colour='white',linewidth=1.2)+
      geom_text(aes(label=scales::percent(quasi_extinction_risk,accuracy=1),colour=quasi_extinction_risk>.55),size=4)+
      scale_colour_manual(values=c('TRUE'='white','FALSE'='grey15'),guide='none')+facet_wrap(~stock)+risk_scale()+
      labs(title=paste('Quasi-extinction risk through year',unique(s$years)),x='Chronic mortality',y='Environmental conditions',fill='Risk',caption='Original sustained simulation horizon; shorter-horizon risks require replicate-level outputs.'),'quasi_extinction_risk',10,4.8)

  }
  deaths <- c('mean_entanglement_deaths','mean_strike_deaths'); if(experiment=='catastrophe') deaths <- c(deaths,'mean_catastrophe_deaths')
  q <- do.call(rbind,lapply(deaths,function(v) transform(s,source=v,deaths=s[[v]])))
  if(experiment=='catastrophe') q <- subset(q,horizon==max(horizon) & severity==.10 & recurrence_years==25)
  if(experiment=='sustained') q <- aggregate(deaths~stock+mortality+source,q,mean)
  source_cols <- c(mean_entanglement_deaths='#8C6D31',mean_strike_deaths='#2F5D8A',mean_catastrophe_deaths='#A52A2A')
  source_labels <- c(mean_entanglement_deaths='Entanglement',mean_strike_deaths='Vessel strike',mean_catastrophe_deaths='Catastrophe')
  save(ggplot(q,aes(mortality,deaths,fill=source))+geom_col(width=.65)+(if(experiment=='sustained') facet_wrap(~stock,scales='free_y') else facets('free_y'))+scale_fill_manual(values=source_cols,labels=source_labels,name='Mortality source')+labs(x='Chronic mortality',y=if(experiment=='catastrophe') 'Mean cumulative realized deaths' else 'Mean annual mortality draws',title=if(experiment=='catastrophe') 'Mortality by source: 25-year recurrence, 10% loss' else 'Prescribed chronic mortality by source',caption=if(experiment=='sustained') 'Mean annual draws averaged across environmental scenarios; not realized deaths.' else NULL),'mortality',12,if(experiment=='sustained') 4.8 else 8)
  invisible(outdir)
}
plot_sustained_scenarios <- function(indir='outputs',outdir='plots/sustained',include_strikes=TRUE) {
  suffix <- if(include_strikes) 'all_mortality' else 'entanglement_only'
  if(!include_strikes && missing(outdir)) outdir <- 'plots/sustained_entanglement_only'
  .population_plots(read.csv(file.path(indir,paste0('sustained_summary_',suffix,'.csv'))),read.csv(file.path(indir,paste0('sustained_trajectories_',suffix,'.csv'))),'sustained',outdir)
}
plot_catastrophe_scenarios <- function(indir='outputs/catastrophe',outdir='plots/catastrophe') {
  .population_plots(read.csv(file.path(indir,'catastrophe_summary.csv')),read.csv(file.path(indir,'catastrophe_trajectories.csv')),'catastrophe',outdir,read.csv(file.path(indir,'catastrophe_recovery.csv')))
}
plot_all_population_scenarios <- function() {
  if(file.exists('outputs/sustained_summary_all_mortality.csv')) plot_sustained_scenarios()
  if(file.exists('outputs/sustained_summary_entanglement_only.csv')) plot_sustained_scenarios(include_strikes=FALSE)
  if(file.exists('outputs/catastrophe/catastrophe_summary.csv')) plot_catastrophe_scenarios()
}
