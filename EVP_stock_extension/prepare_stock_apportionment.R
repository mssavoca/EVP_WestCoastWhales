# EVP: empirical report-location apportionment, revision 2026-12-17: enforce Curtis latitude domain and audit exclusions.
prepare_stock_apportionment <- function(path='metadata/references/entanglements.csv', halfwidth=0.25, first_year=2014L, last_year=NULL) {
  stopifnot(is.numeric(halfwidth), length(halfwidth)==1, halfwidth>0)
  if (!requireNamespace('ApportionMnStocks', quietly=TRUE)) stop('Install pinned ApportionMnStocks first')
  pkg <- utils::packageDescription('ApportionMnStocks')
  sha <- '780a6b9292f24b9b3f042f457d919a266dcada78'
  if (!identical(pkg$RemoteSha,sha)) stop('Package commit differs from pinned version')
  x <- read.csv(path, stringsAsFactors=FALSE)
  x <- x[!is.na(x$Year) & grepl('humpback',x$Common_Name,ignore.case=TRUE),]
  x$latitude <- suppressWarnings(as.numeric(x$latitude)); x$longitude <- suppressWarnings(as.numeric(x$longitude))
  stopifnot(nrow(x)>0, !anyDuplicated(x$CaseID), all(nzchar(x$CaseID)))
  # Exclude incomplete boundary years by default; inspect annual output before choosing era.
  if(is.null(last_year)) last_year <- max(x$Year)-1L
  years <- seq.int(first_year,last_year); stopifnot(last_year>=first_year)
  annual <- data.frame(year=years, reports=as.integer(table(factor(x$Year,levels=years))))
  x <- x[x$Year %in% years,]; stopifnot(nrow(x)>0)
  # Conservative continuous domain; 49 N requires separate verification.
  x$spatial_status <- ifelse(!is.finite(x$latitude), 'missing_latitude',
    ifelse(x$latitude < 30.5 | x$latitude > 48.5, 'outside_continuous_domain', 'eligible'))
  x$usable <- x$spatial_status == 'eligible'
  print(table(x$spatial_status))
  dir.create('metadata/derived',recursive=TRUE,showWarnings=FALSE)
  write.csv(annual,'metadata/derived/entanglement_annual_reports.csv',row.names=FALSE)
  write.csv(x,'metadata/derived/entanglement_reports.csv',row.names=FALSE)
  write.csv(x[!x$usable,],'metadata/derived/entanglement_excluded_locations.csv',row.names=FALSE)
  z <- x[x$usable,]; stopifnot(nrow(z)>0)
  # Provisional report-location window, NOT a verified gear-encounter range.
  loc <- data.frame(minlat=pmax(30.5,z$latitude-halfwidth),maxlat=pmin(48.5,z$latitude+halfwidth),ssn='all',w=1)
  stopifnot(all(loc$minlat>=30.5),all(loc$maxlat<=48.5),all(loc$minlat<loc$maxlat))
  p <- ApportionMnStocks::get_mnstockprops(loc,props.ind=TRUE)
  stocks <- c('CASM','HI','MX-COW','MX-NP')
  stopifnot(all(p$id %in% seq_len(nrow(z))), !anyDuplicated(p[c('id','stock')]), all(is.finite(p$prop)),all(p$prop>=0))
  m <- matrix(NA_real_,nrow(z),4,dimnames=list(NULL,stocks)); m[cbind(p$id,match(p$stock,stocks))] <- p$prop
  stopifnot(all(is.finite(m)),all(abs(rowSums(m)-1)<.002)); m <- m/rowSums(m)
  p$CaseID <- z$CaseID[p$id]; p$Year <- z$Year[p$id]
  # Pool reports by default: annual regimes not inferred from mortality ranges.
  dir.create('metadata/derived',recursive=TRUE,showWarnings=FALSE)
  write.csv(annual,'metadata/derived/entanglement_annual_reports.csv',row.names=FALSE)
  write.csv(x,'metadata/derived/entanglement_reports.csv',row.names=FALSE)
  write.csv(p,'metadata/derived/entanglement_stock_probabilities.csv',row.names=FALSE)
  cache <- list(prob=colMeans(m), individual=m, reports=z, uncertainty=p, package_version=pkg$Version, sha=sha, halfwidth=halfwidth, latitude_domain=c(30.5,48.5), years=years, source_md5=unname(tools::md5sum(path)))
  saveRDS(cache,'metadata/derived/entanglement_apportionment.rds')
  print(annual); print(cache$prob); message('Usable locations: ',nrow(z),' / ',nrow(x)); invisible(cache)
}
