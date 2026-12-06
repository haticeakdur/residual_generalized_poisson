# ASMBI R2 | AUVA application | 2024 original snapshot
# Open in RStudio, set working directory to this app folder, source this file.
# MAIN is the planned analysis. PILOT runs 30 repetitions in separate output.
MODE <- 'MAIN'
B <- if (MODE == 'PILOT') 30L else 2000L
BOOTSTRAP <- TRUE
CHUNK <- 50L
SEED <- 2026L
stopifnot(MODE %in% c('PILOT','MAIN'))
# Also support Rscript /path/to/app/run_app.R from another directory.
if (!file.exists('R2_common.R')) {
  arg <- grep('^--file=', commandArgs(FALSE), value=TRUE)
  if(length(arg)) setwd(dirname(normalizePath(sub('^--file=','',arg[1]))))
}
if (!file.exists('R2_common.R')) stop('Set working directory to the app folder first.')
pkgs <- c('glmmTMB','TMB','Matrix','dplyr','tidyr','ggplot2')
missing <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Install missing packages: ',paste(missing,collapse=', '))
suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})
source('R2_common.R')
source('app_helpers.R')
RNGkind('Mersenne-Twister','Inversion','Rejection')
options(contrasts=c('contr.treatment','contr.poly'))
if(as.character(packageVersion('glmmTMB'))!='1.1.15.2')
  warning('FULL simulation used glmmTMB 1.1.15.2; actual version will be recorded. Do not automatically update packages.')
OUT <- if(MODE=='PILOT') 'outputs_pilot' else 'outputs'
for(p in c(OUT,file.path(OUT,c('data','tables','figures','latex','checkpoints','objects'))))
  dir.create(p,recursive=TRUE,showWarnings=FALSE)
if(file.exists(file.path(OUT,'RUN_COMPLETE.txt'))) unlink(file.path(OUT,'RUN_COMPLETE.txt'))
writeLines(capture.output(sessionInfo()),file.path(OUT,'sessionInfo.txt'))
writeLines(c(paste('Mode:',MODE),paste('Bootstrap attempted per design:',B),paste('Bootstrap enabled:',BOOTSTRAP),
             paste('R version:',R.version.string),paste(pkgs,vapply(pkgs,function(p)as.character(packageVersion(p)),character(1))),
             paste('Source snapshot MD5:',tools::md5sum('data/AUVA_original_data_2024.csv'))),file.path(OUT,'run_settings.txt'))
# 1. Recover the exact original snapshot; no external download and no row aggregation.
raw <- read.csv2('data/AUVA_original_data_2024.csv',check.names=FALSE,stringsAsFactors=FALSE,
                 colClasses=c('integer','character','numeric','numeric'),fileEncoding='UTF-8')
req <- c('Jahr','OENACE','AnzahlArbeitsunfaelle','AnzahlBeschaeftigte')
stopifnot(identical(names(raw),req),nrow(raw)==89L,all(raw$Jahr==2024),!anyDuplicated(raw$OENACE),
          all(complete.cases(raw)),all(raw$AnzahlArbeitsunfaelle>=0),
          all(raw$AnzahlArbeitsunfaelle==floor(raw$AnzahlArbeitsunfaelle)),
          all(raw$AnzahlBeschaeftigte>=0),sum(raw$AnzahlArbeitsunfaelle)==79633,
          sum(raw$AnzahlBeschaeftigte)==3272801)
zero <- raw[raw$AnzahlBeschaeftigte==0,]; stopifnot(nrow(zero)==1L,zero$OENACE=='B05',zero$AnzahlArbeitsunfaelle==0)
d <- raw[raw$AnzahlBeschaeftigte>0,]; rownames(d)<-NULL
stopifnot(nrow(d)==88L)
d$obs_id <- seq_len(nrow(d)); d$OENACE_section <- substr(d$OENACE,1,1)
d$log_emp <- log(d$AnzahlBeschaeftigte)
d$accident_rate_1000 <- 1000*d$AnzahlArbeitsunfaelle/d$AnzahlBeschaeftigte
z <- d[d$OENACE=='Z00',];stopifnot(nrow(z)==1L,z$AnzahlArbeitsunfaelle==3589,z$AnzahlBeschaeftigte==1289)
rare <- names(which(table(d$OENACE_section)<3L))
d$OENACE_group <- factor(ifelse(d$OENACE_section %in% rare,'Other',d$OENACE_section))
# ESA 2010 A*6: permitted aggregations of NACE Rev.2 A*10 (Annex, ch.26).
# Z00 is not a known economic activity; do not assign it a sector.
map <- setNames(rep(c('Agriculture','Industry','Construction','Trade_transport_information',
                    'Financial_business_services','Public_social_other_services'),c(1,4,1,4,4,7)),LETTERS[1:21])
short_group <- setNames(c('A','B-E','F','G-J','K-N','O-U'),unique(unname(map)))
noZ <- droplevels(d[d$OENACE!='Z00',]); reduced <- noZ
reduced$OENACE_group <- factor(unname(map[reduced$OENACE_section]),levels=unique(unname(map)))
stopifnot(nrow(noZ)==87L,nlevels(d$OENACE_group)==15L,nlevels(noZ$OENACE_group)==15L,
          !anyNA(reduced$OENACE_group),identical(as.integer(table(reduced$OENACE_group)),c(3L,33L,3L,16L,17L,15L)),
          sum(reduced$AnzahlArbeitsunfaelle)==76044,sum(reduced$AnzahlBeschaeftigte)==3271512)
models_data <- list(original=d,original_noZ=noZ,reduced_noZ=reduced)
for(nm in names(models_data)) {
  dd <- models_data[[nm]];dd$h_exact <- dd$AnzahlBeschaeftigte/ave(dd$AnzahlBeschaeftigte,dd$OENACE_group,FUN=sum)
  dd$AQR_multiplier <- 1/sqrt(1-dd$h_exact);models_data[[nm]]<-dd
  stopifnot(abs(sum(dd$h_exact)-nlevels(dd$OENACE_group))<1e-10)
  write_csv(dd,file.path(OUT,'data',paste0('analysis_data_',nm,'.csv')))
}
write_csv(raw,file.path(OUT,'data','AUVA_2024_snapshot.csv'))
write_csv(rbind(transform(zero,reason='Zero exposure and zero accidents'),transform(raw[raw$OENACE=='Z00',],reason='Unknown economic activity; excluded only from noZ designs')),file.path(OUT,'data','exclusions.csv'))
write_csv(data.frame(section=names(map),group=unname(map),aggregate=unname(short_group[map])),file.path(OUT,'data','OENACE_A6_mapping.csv'))
write_csv(data.frame(OENACE=d$OENACE,section=d$OENACE_section,original_group=as.character(d$OENACE_group),new_group=unname(map[d$OENACE_section]),
                     h_original=models_data$original$h_exact,h_noZ=models_data$original_noZ$h_exact[match(d$OENACE,noZ$OENACE)],
                     h_A6=models_data$reduced_noZ$h_exact[match(d$OENACE,reduced$OENACE)]),file.path(OUT,'data','OENACE_observation_mapping.csv'))
form <- AnzahlArbeitsunfaelle ~ OENACE_group + offset(log_emp)
xf <- ~ OENACE_group
res_names <- c('Pearson','RQR','DPIT','AQR','LAP','Anscombe')
families <- list(Poisson=poisson(),NB1=glmmTMB::nbinom1(),NB2=glmmTMB::nbinom2(),GP=glmmTMB::genpois())
fits <- comparisons <- residual_data <- audits <- lrt <- group_stats <- summaries <- coefficients <- status <- lev_summary <- list()
# 2. Fit all four families to each of the three designs. Same default optimizer as R1.
for(nm in names(models_data)) {
  cat('\nFitting ',nm,'\n',sep='');flush.console()
  dd <- models_data[[nm]]
  gs <- dd %>% group_by(OENACE_group) %>% summarise(n=n(),accidents=sum(AnzahlArbeitsunfaelle),employees=sum(AnzahlBeschaeftigte),
         rate_per_1000=1000*accidents/employees,max_leverage=max(h_exact),.groups='drop')
  group_stats[[nm]] <- mutate(gs,design=nm,.before=1)
  lev_summary[[nm]] <- data.frame(design=nm,n=nrow(dd),p=nlevels(dd$OENACE_group),max_h=max(dd$h_exact),mean_h=mean(dd$h_exact),
    n_h_gt_2p_n=sum(dd$h_exact>2*nlevels(dd$OENACE_group)/nrow(dd)),n_h_gt_3p_n=sum(dd$h_exact>3*nlevels(dd$OENACE_group)/nrow(dd)),
    n_h_gt_05=sum(dd$h_exact>.5),n_h_near_1=sum(dd$h_exact>=1-1e-12))
  ff <- lapply(names(families),function(k) checked_fit(dd,families[[k]],form,k));names(ff)<-names(families)
  f <- lapply(ff,`[[`,'fit'); fits[[nm]] <- f
  st <- bind_rows(lapply(names(ff),function(k) mutate(ff[[k]]$status,design=nm,Model=k,.before=1)))
  status[[nm]] <- st
  cmp <- bind_rows(lapply(names(f),function(k) model_row(f[[k]],st$ok[st$Model==k],nm,k,nrow(dd))))
  cmp$Delta_AIC <- if(any(is.finite(cmp$AIC)))cmp$AIC-min(cmp$AIC,na.rm=TRUE) else NA_real_
  comparisons[[nm]]<-cmp
  lrt[[nm]]<-bind_rows(lapply(c('NB1','NB2','GP'),function(k) lrt_row(cmp,k)))
  coefficients[[nm]] <- bind_rows(lapply(names(f),function(k) if(st$ok[st$Model==k]) coef_table(f[[k]],nm,k) else NULL))
  write_csv(cmp,file.path(OUT,'tables',paste0('model_comparison_',nm,'.csv')))
  write_csv(st,file.path(OUT,'tables',paste0('fit_status_',nm,'.csv')))
  write_csv(gs,file.path(OUT,'tables',paste0('group_summary_',nm,'.csv')))
  if(!st$ok[st$Model=='GP']) {warning('GP fit failed for ',nm,'; see status.');next}
  set.seed(SEED)
  r <- residuals_gp(f$GP,dd,'AnzahlArbeitsunfaelle',xf,TRUE,TRUE)
  stopifnot(max(abs(r$data$leverage-dd$h_exact))<1e-8)
  # The closed-form leverage is algebraically identical to the shared QR result.
  # Use the exact fixed-design multiplier in both observed and bootstrap draws.
  r$data <- fixed_leverage_residuals(r$data,dd$h_exact)
  rr <- cbind(dd,r$data[setdiff(names(r$data),'obs_id')]);residual_data[[nm]]<-rr
  audits[[nm]]<-data.frame(design=nm,as.list(r$dpit_audit),check.names=FALSE)
  summaries[[nm]]<-bind_rows(lapply(res_names,function(k) summary_row(rr[[k]],nm,k)))
  write_csv(rr,file.path(OUT,'tables',paste0('residuals_',nm,'.csv')))
  write_csv(summaries[[nm]],file.path(OUT,'tables',paste0('residual_summary_',nm,'.csv')))
  write_csv(summary_row(rr$Anscombe_GP,nm,'Anscombe_GP'),file.path(OUT,'tables',paste0('Anscombe_GP_exploratory_',nm,'.csv')))
  for(k in res_names) {
    ix <- which(is.finite(rr[[k]]));ix<-head(ix[order(abs(rr[[k]][ix]),decreasing=TRUE)],15)
    write_csv(rr[ix,],file.path(OUT,'tables',paste0('top_by_',k,'_',nm,'.csv')))
  }
  make_figures(rr,nm,OUT,res_names)
}
for(k in c('comparisons','lrt','group_stats','summaries','coefficients','status','audits','lev_summary'))
  write_csv(bind_rows(get(k)),file.path(OUT,'tables',paste0('all_',k,'.csv')))
# Only compare information criteria on identical observations.
cm <- bind_rows(comparisons)
write_csv(cm[cm$design!='original',],file.path(OUT,'tables','same_sample_model_comparison.csv'))
# Same observations, but the old Other category is split across new groups:
# the two designs are not nested. Compare ICs; the log-likelihood difference is descriptive only.
write_csv(bind_rows(lapply(names(families),function(k){
  a<-cm[cm$design=='original_noZ'&cm$Model==k,];b<-cm[cm$design=='reduced_noZ'&cm$Model==k,]
  data.frame(Model=k,n=a$n,delta_df=a$df-b$df,AIC_reduced_minus_original=b$AIC-a$AIC,
             BIC_reduced_minus_original=b$BIC-a$BIC,twice_logLik_difference_descriptive=2*(a$LogLik-b$LogLik),nested=FALSE)
})),file.path(OUT,'tables','grouping_same_sample_comparison.csv'))
write_csv(bind_rows(lapply(names(residual_data),function(nm){
  a<-residual_data[[nm]];mutate(a[a$OENACE %in% c('B08','Z00','A01','F43'),],design=nm,.before=1)
})),file.path(OUT,'tables','key_observations.csv'))
write_csv(bind_rows(lapply(names(residual_data),function(nm){
  a<-residual_data[[nm]];bind_rows(lapply(split(a,a$OENACE_group),function(g){
    bind_rows(lapply(res_names,function(k) mutate(summary_row(g[[k]],nm,k),OENACE_group=as.character(g$OENACE_group[1]),.after=1)))
  }))
})),file.path(OUT,'tables','residual_summary_by_group.csv'))
saveRDS(list(data=list(raw=raw,designs=models_data),fits=fits,residuals=residual_data,comparison=comparisons,fit_status=status,
             DPIT_audit=audits,lrt=lrt,group_stats=group_stats),file.path(OUT,'objects','application_R2.rds'))
# R1 numerical benchmarks are checks, not forced equality across package versions.
oldcmp<-cm[cm$design=='original',]; ref<-c(Poisson=36045.12,NB1=1187.87,NB2=1222.40,GP=1150.84)
oldcmp$R1_AIC_rounded<-unname(ref[oldcmp$Model]);oldcmp$AIC_difference<-oldcmp$AIC-oldcmp$R1_AIC_rounded
write_csv(oldcmp,file.path(OUT,'tables','R1_reproduction_check.csv'))
if(!all(c('original','reduced_noZ') %in% names(residual_data)))stop('A required GP fit failed. Model results are saved; inspect fit status before bootstrap.')
make_application_tex(OUT,models_data,comparisons,lrt,group_stats,summaries,residual_data)
# 3. Bootstrap: 2000 attempted draws for original and A*6 main model, separate seeds.
# Fixed offset/covariate design, simulation from fitted GP, refit all GP parameters.
# DPIT omitted in bootstrap (question is RQR/AQR leverage adjustment); all six in observed fits.
if(BOOTSTRAP) {
  for(nm in c('original','reduced_noZ')) {
    run_bootstrap(nm,models_data[[nm]],fits[[nm]]$GP,residual_data[[nm]],form,xf,B,CHUNK,OUT)
  }
  make_bootstrap_tex(OUT)
}
writeLines(capture.output(sessionInfo()),file.path(OUT,'sessionInfo.txt'))
writeLines(c('COMPLETED',paste('Mode:',MODE),paste('Bootstrap enabled:',BOOTSTRAP),
             paste('Attempted per bootstrap design:',if(BOOTSTRAP)B else 0),
             'Inspect all_status.csv and bootstrap status/validity before manuscript interpretation.'),file.path(OUT,'RUN_COMPLETE.txt'))
cat('\nDone. Outputs: ',normalizePath(OUT),'\n',sep='')
