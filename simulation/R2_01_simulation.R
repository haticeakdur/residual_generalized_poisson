# Run from this folder in a clean R session. See README. No Poisson refits.
# PILOT first; TARGETED = correct n=200 + both leverage designs (all original settings).
# FULL = all 84 cells, needed to refresh all DPIT summaries consistently.
MODE <- 'FULL' # Run R2_00_verify_patch.R before starting; PILOT also available
B_PILOT <- 20L
CHUNK <- 100L
source('R2_common.R')
stopifnot(requireNamespace('dplyr',quietly=TRUE))
if(!MODE %in% c('PILOT','TARGETED','FULL')) stop('Invalid MODE')
# The ordering and seeds reproduce the original R1 grid, even after filtering.
full_grid <- expand.grid(n=c(50,100,200),phi_sq=c(.70,.85,1,1.25,1.5,2,3),
  scenario=c('correct','high_leverage_extrapolation','outlier','leverage_comparable_mean'),
  rep=seq_len(5000L),KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
full_grid$original_index <- seq_len(nrow(full_grid))
full_grid$seed <- 100000L+full_grid$original_index
high_designs <- c('high_leverage_extrapolation','leverage_comparable_mean')
grid <- if(MODE=='PILOT') subset(full_grid,rep<=B_PILOT & phi_sq %in% c(.7,1,3)) else
  if(MODE=='TARGETED') subset(full_grid,(scenario=='correct' & n==200)|scenario %in% high_designs) else full_grid
OUT <- if(MODE=='PILOT') 'R2_pilot_outputs_v2' else 'R2_simulation_outputs_v2'
dir.create(OUT,showWarnings=FALSE); cp <- file.path(OUT,'checkpoints'); dir.create(cp,showWarnings=FALSE)
# PILOT contains optional alternative Anscombe. Main runs keep existing definition.
ALT <- MODE=='PILOT'
config <- list(version='R2_20261129_v2',R=R.version.string,packages=sapply(c('glmmTMB','TMB','dplyr'),function(z) as.character(packageVersion(z))),
               RNG=RNGkind(),alt=ALT,chunk=CHUNK,common=unname(tools::md5sum('R2_common.R')),pilot_B=if(ALT)B_PILOT else NULL)
config_file <- file.path(OUT,'config.rds')
if(file.exists(config_file)) stopifnot(identical(readRDS(config_file),config)) else atomic_save(config,config_file)
writeLines(capture.output(sessionInfo()),file.path(OUT,'sessionInfo.txt'))
res_names <- c('Pearson','RQR','DPIT','AQR','LAP','Anscombe',if(ALT)'Anscombe_GP')
# Validation on true design parameters against glmmTMB CDF (no competing DPIT version).
# Check observed-range probabilities as well as finite-support mass.
check_grid <- expand.grid(mu=exp(c(1,1.5,2.5,3.5)),phi_sq=c(.7,.85,1,1.25,1.5,2,3))
check_grid$mass_error <- check_grid$cdf_diff <- NA_real_
for(i in seq_len(nrow(check_grid))) {
  a <- check_grid[i,]; g <- build_genpois_cdf_grid(a$mu,a$phi_sq,0)
  pp <- convert_genpois_parameters(a$mu,a$phi_sq)
  k <- unique(pmin(c(0,1,2,5,10,20,round(a$mu),g$upper),g$upper))
  pk <- tryCatch(vapply(k,function(z) glmmTMB::pgenpois(z,pp$lambda1,pp$lambda2),numeric(1)),error=function(e) {message(conditionMessage(e));rep(NA_real_,length(k))})
  check_grid$mass_error[i] <- abs(g$mass-1)
  check_grid$cdf_diff[i] <- max(abs(g$cdf[k+1]-pk))
}
write_csv(check_grid,file.path(OUT,'GP_CDF_validation.csv'))
# Do not proceed silently if model probabilities disagree materially on the true grid.
if(any(!is.finite(check_grid$cdf_diff))||max(check_grid$cdf_diff)>1e-6||max(check_grid$mass_error)>1e-6)
  stop('CDF validation failed; inspect GP_CDF_validation.csv before proceeding.')

one_rep <- function(a) {
  n <- a$n; scenario <- a$scenario; ds <- a$phi_sq; set.seed(a$seed)
  status <- data.frame(original_index=a$original_index,rep=a$rep,fit_ok=FALSE,residual_ok=FALSE,
                      reason='not_started',warnings='',stringsAsFactors=FALSE)
  warn <- character(); result <- tryCatch(withCallingHandlers({
    x <- runif(n,0,1); high <- outlier <- rep(FALSE,n)
    if(scenario %in% high_designs) {
      nh <- max(1,round(.05*n)); idx <- sample(seq_len(n),nh); x[idx] <- runif(nh,3,5); high[idx] <- TRUE
    }
    b1 <- if(scenario=='leverage_comparable_mean') 0 else .5
    mu <- exp(1+b1*x)
    y <- as.integer(glmmTMB::simulate_new(~x,newdata=data.frame(x=x),family=glmmTMB::genpois(),
      newparams=list(beta=c(1,b1),betadisp=log(ds)),nsim=1)[[1]])
    if(length(y)!=n||anyNA(y)||any(y<0)) stop('Invalid simulation')
    if(scenario=='outlier') { idx <- sample(seq_len(n),max(1,round(.05*n))); y[idx] <- y[idx]+ceiling(4*sqrt(mu[idx]*ds)); outlier[idx] <- TRUE }
    dat <- data.frame(y=y,x=x)
    fit <- glmmTMB::glmmTMB(y~x,family=glmmTMB::genpois(),data=dat)
    if(!fit_ok(fit)) stop('GP fit failed convergence/Hessian/finite checks')
    status$fit_ok <- TRUE
    zz <- residuals_gp(fit,dat,compute_dpit=TRUE,anscombe_alternative=ALT)
    r <- zz$data; h <- r$leverage
    status$residual_ok <- all(vapply(r[res_names],function(z) all(is.finite(z)),logical(1)))
    status$reason <- if(status$residual_ok)'ok' else 'nonfinite_residuals'
    # Labels are assigned ONCE, before any long-format conversion.
    xg <- dplyr::ntile(x,3); hg <- dplyr::ntile(h,3)
    stopifnot(length(xg)==n,length(hg)==n,all(tabulate(xg,3)==tabulate(hg,3)))
    groups <- list(global=rep(TRUE,n))
    if(scenario=='correct' && n==200) {
      for(k in 1:3) {groups[[paste0('x_',k)]] <- xg==k; groups[[paste0('h_tertile_',k)]] <- hg==k}
    }
    if(scenario %in% high_designs) {
      groups$design_regular <- !high; groups$design_high <- high
      groups$h_le_2p_n <- h<=4/n; groups$h_gt_2p_n <- h>4/n
      groups$h_le_3p_n <- h<=6/n; groups$h_gt_3p_n <- h>6/n
    }
    if(scenario=='outlier') {groups$contaminated <- outlier; groups$uncontaminated <- !outlier}
    rows <- lapply(names(groups),function(g) {
      ix <- groups[[g]]
      if(!any(ix)) return(NULL)
      dplyr::bind_rows(lapply(res_names,function(nm) {
        s <- raw_summary(r[[nm]][ix]); m <- finalize_moments(s)
        # Save all sufficient statistics plus per-rep summaries for MCSE.
        data.frame(group=g,Residual=nm,as.list(s),as.list(m),
          h_mean=mean(h[ix]),h_max=max(h[ix]),h_min=min(h[ix]),check.names=FALSE)
      }))
    })
    st <- dplyr::bind_rows(rows)
    stopifnot(all(vapply(split(st$N_total,st$group),function(z) length(unique(z))==1L,logical(1))))
    st$rep <- a$rep; st$original_index <- a$original_index
    st$dpit_strict_ok <- isTRUE(zz$dpit_audit[['strict_mass_ok']]==1) && isTRUE(zz$dpit_audit[['dpit_ok']]==1)
    au <- data.frame(rep=a$rep,original_index=a$original_index,as.list(zz$dpit_audit),check.names=FALSE)
    list(stats=st,audit=au)
  },warning=function(w) {warn <<- c(warn,conditionMessage(w)); invokeRestart('muffleWarning')}),
  error=function(e) {status$reason <<- conditionMessage(e); status$residual_ok <<- FALSE; NULL})
  status$warnings <- paste(unique(warn),collapse=' | ')
  list(status=status,stats=if(is.null(result))NULL else result$stats,audit=if(is.null(result))NULL else result$audit)
}

# Cell checkpoints are independent of MODE, so FULL reuses completed TARGETED cells.
cellkey <- function(n,ds,s) paste(s,n,sprintf('%03d',round(ds*100)),sep='_')
grid$cell <- cellkey(grid$n,grid$phi_sq,grid$scenario)
cell_names <- unique(grid$cell)
for(cell in cell_names) {
  g <- grid[grid$cell==cell,]; g <- g[order(g$rep),]
  chunks <- split(seq_len(nrow(g)),ceiling(seq_len(nrow(g))/CHUNK))
  for(ix in chunks) {
    f <- file.path(cp,paste0(cell,'_',min(g$rep[ix]),'_',max(g$rep[ix]),'.rds'))
    if(file.exists(f)) next
    z <- lapply(ix,function(i) one_rep(g[i,]))
    obj <- list(status=dplyr::bind_rows(lapply(z,`[[`,'status')),
      stats=dplyr::bind_rows(lapply(z,`[[`,'stats')),audit=dplyr::bind_rows(lapply(z,`[[`,'audit')))
    atomic_save(obj,f)
    cat(cell,' reps ',min(g$rep[ix]),'-',max(g$rep[ix]),' fit ok ',sum(obj$status$fit_ok),
        ' all residuals finite ',sum(obj$status$residual_ok),'\n',sep=''); flush.console()
  }
}
# Aggregate one cell at a time to keep RAM bounded. Save replication summaries for audit.
all_status <- all_audit <- all_pooled <- all_global <- all_det <- all_dpit_strict <- all_dpit_strict_global <- list()
add_cell <- function(x,g) {if(nrow(x)==0)return(x); x$n <- g$n[1]; x$phi_sq <- g$phi_sq[1]; x$scenario <- g$scenario[1]; x}
finite_mean <- function(x) if(any(is.finite(x)))mean(x[is.finite(x)]) else NA_real_
finite_se <- function(x) {x<-x[is.finite(x)];if(length(x)>1)sd(x)/sqrt(length(x)) else NA_real_}
for(cell in cell_names) {
  g <- grid[grid$cell==cell,]; fs <- list.files(cp,pattern=paste0('^',cell,'_[0-9]+_[0-9]+[.]rds$'),full.names=TRUE)
  z <- lapply(fs,readRDS)
  status <- add_cell(dplyr::bind_rows(lapply(z,`[[`,'status')),g)
  st <- add_cell(dplyr::bind_rows(lapply(z,`[[`,'stats')),g)
  au <- add_cell(dplyr::bind_rows(lapply(z,`[[`,'audit')),g)
  stopifnot(nrow(status)==nrow(g),!anyDuplicated(status$original_index),setequal(status$original_index,g$original_index))
  all_status[[cell]] <- status; all_audit[[cell]] <- au
  if(nrow(st)==0)next
  pooled_fun <- function(st) dplyr::bind_rows(lapply(split(st,interaction(st$group,st$Residual,drop=TRUE)),function(t) {
    s <- colSums(t[c('N_total','N','sum1','sum2','sum3','sum4','count2','count3')]); m<-finalize_moments(s)
    data.frame(group=t$group[1],Residual=t$Residual[1],B_attempted=nrow(g),B_group=nrow(t),B_valid=sum(t$N>0),
      N_total=s[['N_total']],N=s[['N']],N_missing=s[['N_total']]-s[['N']],as.list(m),
      mean_h=weighted.mean(t$h_mean,t$N_total),max_h=max(t$h_max),min_h=min(t$h_min),
      # Replication-based SE for mean of per-rep tail proportions (not iid observations).
      mean_rep_tail2=finite_mean(t$prop_abs_gt2),mcse_mean_rep_tail2=finite_se(t$prop_abs_gt2),
      mean_rep_tail3=finite_mean(t$prop_abs_gt3),mcse_mean_rep_tail3=finite_se(t$prop_abs_gt3))
  }))
  pooled <- pooled_fun(st)
  all_pooled[[cell]] <- add_cell(pooled,g)
  global_fun <- function(glob) dplyr::bind_rows(lapply(split(glob,glob$Residual),function(t){
    metrics <- c('mean','sd','skew','kurt','prop_abs_gt2','prop_abs_gt3')
    v <- list(Residual=t$Residual[1],B_attempted=nrow(g),n_success=sum(t$N==t$N_total),N_missing=sum(t$N_total-t$N))
    for(m in metrics) {v[[paste0('mean_',m)]]<-finite_mean(t[[m]]);v[[paste0('se_',m)]]<-finite_se(t[[m]]);v[[paste0('B_valid_',m)]]<-sum(is.finite(t[[m]]))}
    as.data.frame(v)
  }))
  global <- global_fun(st[st$group=='global',])
  all_global[[cell]] <- add_cell(global,g)
  strict <- st[st$Residual=='DPIT' & st$dpit_strict_ok,]
  if(nrow(strict)>0) {
    all_dpit_strict[[cell]] <- add_cell(pooled_fun(strict),g)
    all_dpit_strict_global[[cell]] <- add_cell(global_fun(strict[strict$group=='global',]),g)
  }
  # Outlier rates on the finite observations, plus replicate-based Monte Carlo SE.
  if(g$scenario[1]=='outlier') all_det[[cell]] <- add_cell(pooled[pooled$group %in% c('contaminated','uncontaminated'),],g)
  saveRDS(st,file.path(OUT,paste0('rep_stats_',cell,'.rds')))
}
status <- dplyr::bind_rows(all_status); audit <- dplyr::bind_rows(all_audit)
pooled <- dplyr::bind_rows(all_pooled); global <- dplyr::bind_rows(all_global)
if(nrow(pooled)==0)stop('No valid residual results')
write_csv(status,file.path(OUT,'replication_status.csv')); write_csv(audit,file.path(OUT,'DPIT_audit_by_rep.csv'))
write_csv(global,file.path(OUT,'resid_summary_R2.csv')); write_csv(pooled,file.path(OUT,'all_pooled_R2.csv'))
write_csv(dplyr::bind_rows(all_dpit_strict),file.path(OUT,'DPIT_strict_mass_sensitivity_pooled.csv'))
write_csv(dplyr::bind_rows(all_dpit_strict_global),file.path(OUT,'DPIT_strict_mass_sensitivity_global.csv'))
if(nrow(audit)>0) {
  mass_summary <- dplyr::summarise(dplyr::group_by(audit,n,phi_sq,scenario),
    B_audited=dplyr::n(),B_dpit_ok=sum(dpit_ok==1,na.rm=TRUE),
    B_strict_ok=sum(strict_mass_ok==1 & dpit_ok==1,na.rm=TRUE),
    B_accepted=sum(n_mass_accepted>0,na.rm=TRUE),B_rejected=sum(n_mass_rejected>0,na.rm=TRUE),
    B_audit_error=sum(is.na(strict_mass_ok)),N_mass_accepted=sum(n_mass_accepted,na.rm=TRUE),
    N_mass_rejected=sum(n_mass_rejected,na.rm=TRUE),N_endpoint_clipped=sum(n_clipped,na.rm=TRUE),
    max_mass_error=if(any(is.finite(mass_error_max)))max(mass_error_max,na.rm=TRUE) else NA_real_,.groups='drop')
  write_csv(mass_summary,file.path(OUT,'DPIT_mass_summary.csv'))
}
fit_summary <- dplyr::summarise(dplyr::group_by(status,n,phi_sq,scenario),B_total=dplyr::n(),
  n_fit_ok=sum(fit_ok),n_all_residuals_ok=sum(residual_ok),n_fit_fail=sum(!fit_ok),n_residual_fail=sum(fit_ok & !residual_ok),.groups='drop')
write_csv(fit_summary,file.path(OUT,'fit_summary_R2.csv'))
S3 <- subset(pooled,scenario=='correct' & n==200 & grepl('^x_',group)); S3$x_group <- c('low x','middle x','high x')[match(S3$group,paste0('x_',1:3))]
S4 <- subset(pooled,scenario=='correct' & n==200 & grepl('^h_tertile_',group) & Residual %in% c('RQR','AQR'))
lev <- subset(pooled,scenario %in% high_designs & group!='global' & Residual %in% c('RQR','AQR'))
# With all 5000 fits/diagnostics valid the expected n=200 tertile sizes are 335000, 335000, 330000.
# Equal N_total is required across methods; N may differ ONLY due to recorded invalid residuals.
stopifnot(all(vapply(split(S3$N_total,interaction(S3$phi_sq,S3$group,drop=TRUE)),function(z)length(unique(z))==1L,logical(1))))
write_csv(S3,file.path(OUT,'Table_S3_corrected.csv'));write_csv(S4,file.path(OUT,'Table_S4_corrected.csv'))
write_csv(lev,file.path(OUT,'high_leverage_RQR_AQR.csv'))
if(length(all_det))write_csv(dplyr::bind_rows(all_det),file.path(OUT,'outlier_detection_R2.csv'))
cat('DONE: ',OUT,'; inspect fit summary, DPIT audits, and missing counts before publication.\n',sep='')
