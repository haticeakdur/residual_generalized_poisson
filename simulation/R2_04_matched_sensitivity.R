# ASMBI R2: matched-sample sensitivity analysis, no model refits.
# Run from the directory containing R2_simulation_outputs_v2,
# or set INPUT to its absolute path. Does not change original results.
INPUT <- 'R2_simulation_outputs_v2'
OUTPUT <- 'R2_matched_sensitivity_outputs'
EXPECTED_B <- 5000L
METHODS <- c('Pearson','RQR','DPIT','AQR','LAP','Anscombe')
METRICS <- c('mean','sd','skew','kurt','prop_abs_gt2','prop_abs_gt3')
SUMS <- c('N_total','N','sum1','sum2','sum3','sum4','count2','count3')
if (!dir.exists(INPUT)) stop('Set INPUT to the directory containing rep_stats_*.rds')
files <- list.files(INPUT,pattern='^rep_stats_.*[.]rds$',full.names=TRUE)
stopifnot(length(files)==84L)
audit <- read.csv(file.path(INPUT,'DPIT_audit_by_rep.csv'))
stopifnot(nrow(audit)==84L*EXPECTED_B,!anyDuplicated(audit$original_index),all(audit$dpit_ok %in% c(0,1)))
fm <- function(x) if(any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
se <- function(x) {x<-x[is.finite(x)]; if(length(x)>1) sd(x)/sqrt(length(x)) else NA_real_}
pooled <- function(t) {
 s <- colSums(t[SUMS]); N <- s[['N']]; m <- if(N>0) s[['sum1']]/N else NA_real_
 sd <- if(N>1) sqrt(max(0,(s[['sum2']]-N*m*m)/(N-1))) else NA_real_
 sk <- ku <- NA_real_
 if(is.finite(sd)&&sd>0) {
 sk <- (s[['sum3']]/N-3*m*s[['sum2']]/N+2*m^3)/sd^3
 ku <- (s[['sum4']]/N-4*m*s[['sum3']]/N+6*m^2*s[['sum2']]/N-3*m^4)/sd^4
 }
 c(N_total=s[['N_total']],N=N,mean=m,sd=sd,skew=sk,kurt=ku,prop_abs_gt2=if(N>0)s[['count2']]/N else NA_real_,prop_abs_gt3=if(N>0)s[['count3']]/N else NA_real_)
}
summarize <- function(t, sample, cell, key) {
 if(!nrow(t)) return(NULL)
 rows <- lapply(split(t,interaction(t$group,t$Residual,drop=TRUE)),function(z) {
  v <- list(group=z$group[1],Residual=z$Residual[1],sample=sample,B_group=nrow(z),B_complete=sum(z$N==z$N_total))
  for(m in METRICS) {v[[paste0('avg_',m)]]<-fm(z[[m]]);v[[paste0('mcse_',m)]]<-se(z[[m]]);v[[paste0('B_valid_',m)]]<-sum(is.finite(z[[m]]))}
  as.data.frame(c(as.list(key),v,as.list(setNames(pooled(z),paste0('pooled_',names(pooled(z)))))))
 })
 do.call(rbind,rows)
}
res <- checks <- vector('list',length(files)); ids_all <- vector('list',length(files))
for(i in seq_along(files)) {
 t <- readRDS(files[i]); stopifnot(is.data.frame(t),all(c('group','Residual','original_index','rep','n','phi_sq','scenario',METRICS,SUMS)%in%names(t)))
 key <- unique(t[c('scenario','n','phi_sq')]);stopifnot(nrow(key)==1L)
 g <- t[t$group=='global',]; stopifnot(nrow(g)==EXPECTED_B*6L,!anyDuplicated(g[c('original_index','Residual')]),setequal(g$Residual,METHODS))
 stopifnot(all(table(g$original_index)==6L),all(g$N_total==key$n),all(g$N>=0 & g$N<=g$N_total))
 d <- g[g$Residual=='DPIT',]; stopifnot(nrow(d)==EXPECTED_B)
 a <- audit[match(d$original_index,audit$original_index),];stopifnot(!anyNA(a$original_index),all(a$scenario==key$scenario),all(a$n==key$n),all(a$phi_sq==key$phi_sq))
 valid <- d$N==d$N_total & Reduce(`&`,lapply(d[METRICS],is.finite));stopifnot(all(valid==(a$dpit_ok==1)))
 ids <- d$original_index[valid]; ids_all[[i]] <- d$original_index
 # Match all six methods on the same successful replication IDs.
 other <- g[g$Residual!='DPIT',]; stopifnot(all(other$N==other$N_total),all(vapply(other[METRICS],function(z)all(is.finite(z)),logical(1))))
 checks[[i]] <- cbind(key,B_total=nrow(d),B_matched=length(ids),B_excluded=sum(!valid),exclusion_rate=mean(!valid))
 res[[i]] <- rbind(summarize(t,'all_available',i,key),summarize(t[t$original_index %in% ids,],'DPIT_matched',i,key),summarize(t[!t$original_index %in% ids & t$Residual!='DPIT',],'DPIT_excluded',i,key))
 cat(i,'/',length(files),basename(files[i]),'matched',length(ids),'\n')
}
stopifnot(length(unique(unlist(ids_all)))==84L*EXPECTED_B)
checks <- do.call(rbind,checks);stopifnot(!anyDuplicated(checks[c('scenario','n','phi_sq')]))
results <- do.call(rbind,res)
keys <- c('scenario','n','phi_sq','group','Residual')
all <- results[results$sample=='all_available',]; matched <- results[results$sample=='DPIT_matched',]
compare <- merge(all,matched,by=keys,suffixes=c('_all','_matched'))
for(m in c(paste0('avg_',METRICS),paste0('pooled_',METRICS))) compare[[paste0('delta_',m)]] <- compare[[paste0(m,'_matched')]]-compare[[paste0(m,'_all')]]
dir.create(OUTPUT,showWarnings=FALSE,recursive=TRUE)
write.csv(checks,file.path(OUTPUT,'matched_counts.csv'),row.names=FALSE)
write.csv(results,file.path(OUTPUT,'matched_all_groups.csv'),row.names=FALSE)
write.csv(compare,file.path(OUTPUT,'matched_comparison_all_groups.csv'),row.names=FALSE)
write.csv(compare[compare$group=='global',],file.path(OUTPUT,'matched_comparison_global.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(OUTPUT,'sessionInfo.txt'))
cat('DONE:',OUTPUT,'\n')
