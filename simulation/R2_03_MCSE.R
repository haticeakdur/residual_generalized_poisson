# Uses original R1 CSVs; no model fitting.
TEST_FILE <- 'test_summary.csv'
FIT_FILE <- 'fit_summary.csv'
OUT <- 'R2_MCSE_outputs';dir.create(OUT,showWarnings=FALSE)
t <- read.csv(TEST_FILE);f <- read.csv(FIT_FILE)
key <- c('n','phi_sq','scenario');stopifnot(nrow(t)==84L,nrow(f)==84L,!anyDuplicated(t[key]),!anyDuplicated(f[key]))
stopifnot(all(f$B_total==5000),all(f$n_success+f$n_fail==f$B_total))
t <- merge(t,f[c(key,'B_total','n_fail','n_success')],by=key,suffixes=c('','_fit'))
stopifnot(nrow(t)==84L,all(t$n_success==t$n_success_fit))
rows <- list();k<-0L
for(test in c('score','LR','gradient'))for(alt in c('under','over','two')) {
  nm<-paste(test,alt,sep='_');p<-t[[nm]];N<-t$n_success
  stopifnot(all(is.finite(p)&p>=0&p<=1),all(N>0),max(abs(p*N-round(p*N)))<1e-5)
  se<-sqrt(p*(1-p)/N);stopifnot(max(abs(se-t[[paste0(nm,'_mcse')]]))<1e-10)
  k<-k+1L;rows[[k]]<-data.frame(t[key],test=test,alternative=alt,B_attempted=t$B_total,B_valid=N,n_reject=round(p*N),rejection_rate=p,MCSE=se)
}
out<-do.call(rbind,rows);write.csv(out,file.path(OUT,'MCSE_all_settings.csv'),row.names=FALSE)
null<-subset(out,phi_sq==1);null$nominal_type_I <- null$scenario!='outlier'
# Contamination at phi^2=1 is NOT a correctly specified Poisson null.
write.csv(null,file.path(OUT,'MCSE_phi_sq_1.csv'),row.names=FALSE)
write.csv(f,file.path(OUT,'R1_fit_status.csv'),row.names=FALSE)
cat('R1 attempted=',sum(f$B_total),' recorded failures=',sum(f$n_fail),'\n')
