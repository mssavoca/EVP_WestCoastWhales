# Development engine; Curtis empirical entanglement allocation; provisional ship/spill allocation.
run_stock <- function(n=500L, years=200L, p_env=.4,p_ent=.4,p_ship=.4,region='USWC',seed=1L,spill=FALSE, fixed=NULL,legacy=FALSE) {
 stopifnot(n>=1,years>=150,all(c(p_env,p_ent,p_ship)>=0),all(c(p_env,p_ent,p_ship)<=1))
 d <- read.csv('metadata/demography.csv'); a <- read.csv('metadata/apportionment.csv',check.names=FALSE); p <- as.numeric(a[a$region==region,c('CASM','HI','MX-COW','MX-NP')]); stopifnot(length(p)==4,abs(sum(p)-1)<.001); p <- p/sum(p)
 if (!requireNamespace("ApportionMnStocks", quietly=TRUE)) stop("ApportionMnStocks required")
 cache <- readRDS("metadata/derived/entanglement_apportionment.rds"); stopifnot(identical(cache$sha, utils::packageDescription("ApportionMnStocks")$RemoteSha)); ep <- cache$prob[c("CASM","HI","MX-COW","MX-NP")]; stopifnot(all(is.finite(ep)),abs(sum(ep)-1)<1e-8)
 set.seed(seed); states <- function(q) matrix(sample(1:3,n*years,TRUE,c((1-q)/2,(1-q)/2,q)),n)
 env <- states(p_env); ent <- states(p_ent); ship <- states(p_ship)
 if(!is.null(fixed)) {stopifnot(fixed %in% 1:3); env[] <- ent[] <- ship[] <- fixed}
 if(legacy) ent <- ship <- env
 draw <- function(s,lo,hi) matrix(floor(runif(length(s),lo[s],hi[s]+1)),n)
 E <- draw(ent,c(3,20,70),c(10,45,100)); S <- draw(ship,c(5,15,30),c(20,30,60))
 alloc <- function(x,prob) t(vapply(as.vector(x),function(k) as.vector(rmultinom(1,k,prob)),numeric(4)))
 ea <- alloc(E,ep); sa <- alloc(S,p); stopifnot(all(rowSums(ea)==as.vector(E)),all(rowSums(sa)==as.vector(S)))
 event <- sample(31:50,n,TRUE); oa <- t(rmultinom(n,500,p)); out <- list()
 for(i in seq_len(nrow(d))) {
 j <- match(d$stock[i],c('CASM','HI','MX-COW','MX-NP')); h <- matrix(ea[,j]+sa[,j],n); r <- c(d$good[i],d$typical[i],d$bad[i]); x <- y <- matrix(d$N0[i],n,years+1)
 for(t in seq_len(years)) { update <- function(z) pmax(0,z+r[env[,t]]*z*(1-z/d$K[i])-h[,t]); y[,t+1] <- update(y[,t]); x[,t+1] <- pmax(0,update(x[,t])-if(spill) oa[,j]*(event==t) else 0) }
 risk <- mean(apply(x,1,min)<=.1*d$N0[i]); out[[d$stock[i]]] <- list(trajectory=x,counterfactual=y,risk=risk,event=event)
 }; out
}
