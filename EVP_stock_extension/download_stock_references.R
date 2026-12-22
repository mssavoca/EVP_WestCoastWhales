dir.create('metadata/references', recursive=TRUE, showWarnings=FALSE)
urls <- c(Curtis_2025='https://storage.googleapis.com/nmfs_odp_swfsc/Publications/Files/CR/2025/2025Curtis.pdf', Curtis_package='https://github.com/kacurtis/ApportionMnStocks/archive/refs/heads/main.zip', Saez_2021='https://repository.library.noaa.gov/view/noaa/29002/noaa_29002_DS1.pdf', Curtis_2026='https://repository.library.noaa.gov/view/noaa/77464/noaa_77464_DS1.pdf', entanglements='https://upwell.pfeg.noaa.gov/erddap/tabledap/WCRWhaleEntanglements.csv')
ext <- c('pdf','zip','pdf','pdf','csv')
manifest <- data.frame(id=names(urls),url=unname(urls),status='pending',md5=NA_character_)
for(i in seq_along(urls)) {
 f <- file.path('metadata/references',paste0(names(urls)[i],'.',ext[i])); tmp <- tempfile()
 ok <- tryCatch({download.file(urls[i],tmp,mode='wb',quiet=TRUE); con <- file(tmp,'rb'); sig <- readBin(con,'raw',n=5); close(con); if(ext[i]=='pdf') stopifnot(identical(sig,charToRaw('%PDF-'))); if(ext[i]=='zip') stopifnot(identical(sig[1:2],charToRaw('PK'))); if(ext[i]=='csv') stopifnot(ncol(read.csv(tmp,nrows=2))>1); file.copy(tmp,f,overwrite=TRUE)},error=function(e) FALSE)
 unlink(tmp); manifest$status[i] <- if(isTRUE(ok)) 'downloaded' else 'failed'; if(isTRUE(ok)) manifest$md5[i] <- unname(tools::md5sum(f))
}
write.csv(manifest,'metadata/reference_manifest.csv',row.names=FALSE)
print(manifest)
