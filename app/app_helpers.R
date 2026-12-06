# Application-only helpers. The shared residual definitions remain in R2_common.R.
checked_fit <- function(d,fam,form,k) {
  w<-character(); err<-''
  m<-tryCatch(withCallingHandlers(glmmTMB::glmmTMB(form,data=d,family=fam),
    warning=function(e){w<<-c(w,conditionMessage(e));invokeRestart('muffleWarning')}),
    error=function(e){err<<-conditionMessage(e);NULL})
  cv<-if(is.null(m))NA_integer_ else m$fit$convergence
  pd<-if(is.null(m))FALSE else isTRUE(m$sdr$pdHess)
  ll<-if(is.null(m))NA_real_ else tryCatch(as.numeric(logLik(m)),error=function(e)NA_real_)
  ok<-!is.null(m)&&isTRUE(cv==0)&&pd&&is.finite(ll)&&all(is.finite(fitted(m))&fitted(m)>0)
  if(ok && k!='Poisson') ok<-isTRUE(is.finite(sigma(m))&&sigma(m)>0)
  list(fit=m,status=data.frame(ok=ok,convergence=cv,pdHess=pd,logLik_raw=ll,
    optimizer='default nlminb',error=err,warnings=paste(unique(w),collapse=' | ')))
}
model_row<-function(m,ok,nm,k,n) {
  ds<-if(ok&&k!='Poisson')as.numeric(sigma(m)) else NA_real_
  data.frame(design=nm,Model=k,n=n,ok=ok,df=if(ok)attr(logLik(m),'df') else NA_real_,
    AIC=if(ok)AIC(m) else NA_real_,BIC=if(ok)BIC(m) else NA_real_,LogLik=if(ok)as.numeric(logLik(m)) else NA_real_,
    sigma=ds,phi_sq=if(k=='GP')ds else NA_real_,phi=if(k=='GP')sqrt(ds) else NA_real_,
    alpha=if(k=='GP')1-1/sqrt(ds) else NA_real_,
    poisson_Pearson_dispersion=if(ok&&k=='Poisson')sum(residuals(m,type='pearson')^2)/df.residual(m) else NA_real_)
}
lrt_row<-function(cmp,k) {
  a<-cmp[cmp$Model==k,];p<-cmp[cmp$Model=='Poisson',]
  lr<-2*(a$LogLik-p$LogLik); df<-a$df-p$df
  lp<-if(!is.finite(lr)||!isTRUE(df==1)||lr< -1e-6)NA_real_ else if(lr<=0)0 else
    pchisq(lr,df=1,lower.tail=FALSE,log.p=TRUE)+(if(k=='GP')0 else log(.5))
  data.frame(design=a$design,Alternative=k,LR=lr,df=df,Reference=if(k=='GP')'chi-square(1)' else '0.5 chi0^2 + 0.5 chi1^2',
    log_p=lp,log10_p=lp/log(10),p_value=exp(lp),p_value_display=if(is.na(lp))'NA' else if(lp<log(.001))'<0.001' else sprintf('%.3f',exp(lp)))
}
coef_table<-function(m,nm,k) {
  a<-summary(m)$coefficients$cond
  data.frame(design=nm,Model=k,term=rownames(a),estimate=a[,1],SE=a[,2],z=a[,3],p_value=a[,4],
    exp_estimate=exp(a[,1]),exp_CI_low=exp(a[,1]-qnorm(.975)*a[,2]),exp_CI_high=exp(a[,1]+qnorm(.975)*a[,2]),row.names=NULL)
}
summary_row<-function(v,nm,k) {
  s<-raw_summary(v); z<-v[is.finite(v)]; q<-if(length(z))as.numeric(quantile(z,c(0,.25,.5,.75,1))) else rep(NA_real_,5)
  data.frame(design=nm,Residual=k,N_total=length(v),N_valid=length(z),N_missing=length(v)-length(z),
    as.list(finalize_moments(s)),Min=q[1],Q1=q[2],Median=q[3],Q3=q[4],Max=q[5])
}
make_figures<-function(rr,nm,OUT,res_names) {
  folder<-file.path(OUT,'figures',nm);dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  z<-rr %>% select(obs_id,OENACE,mu_hat,leverage,all_of(res_names)) %>%
    pivot_longer(all_of(res_names),names_to='Residual',values_to='Value') %>%
    mutate(Residual=factor(Residual,levels=res_names)) %>% filter(is.finite(Value))
  if(!nrow(z))return(invisible(NULL))
  th<-theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),strip.text=element_text(face='bold'))
  ff<-facet_wrap(~Residual,ncol=3,scales='free_y',drop=FALSE)
  pts<-geom_point(size=1.3,alpha=.75)
  ref<-list(geom_hline(yintercept=0,colour='grey60'),geom_hline(yintercept=c(-2,2),linetype='dashed',colour='grey40'),geom_hline(yintercept=c(-3,3),linetype='dotted',colour='grey50'))
  labels<-z %>% group_by(Residual) %>% slice_max(abs(Value),n=3,with_ties=FALSE) %>% ungroup()
  qq<-ggplot(z,aes(sample=Value))+stat_qq(size=1.25)+geom_abline(intercept=0,slope=1,linetype='dashed',colour='grey45')+ff+th+labs(x='Theoretical standard normal quantiles',y='Sample quantiles')
  ix<-ggplot(z,aes(obs_id,Value))+ref+pts+geom_text(data=labels,aes(label=OENACE),vjust=-.6,size=2.7,check_overlap=TRUE)+ff+th+labs(x='Original observation index',y='Residual')
  fv<-ggplot(z,aes(mu_hat,Value))+ref+pts+ff+th+labs(x='Fitted mean',y='Residual')
  lv<-ggplot(z,aes(leverage,Value))+ref+pts+geom_text(data=z[z$OENACE %in% c('B08','A01','F43','Z00'),],aes(label=OENACE),size=2.6,vjust=-.6,check_overlap=TRUE)+ff+th+labs(x='Working leverage',y='Residual')
  hist<-ggplot(z,aes(Value))+geom_histogram(aes(y=after_stat(density)),bins=25,fill='grey75',colour='white')+
    stat_function(fun=dnorm,linetype='dashed',colour='grey35')+facet_wrap(~Residual,ncol=3,scales='free',drop=FALSE)+th+labs(x='Residual',y='Density')
  plots<-list(qq=qq,index=ix,fitted=fv,leverage=lv,hist=hist)
  for(k in names(plots))ggsave(file.path(folder,paste0('auva_residual_',k,'.pdf')),plots[[k]],width=9,height=6,device='pdf')
}
fixed_leverage_residuals <- function(r,h) {
  stopifnot(max(abs(r$leverage-h))<1e-8)
  den<-sqrt(pmax(1-h,0)); ok<-den>1e-8
  r$leverage<-h;r$AQR<-r$LAP<-rep(NA_real_,length(h))
  r$AQR[ok]<-r$RQR[ok]/den[ok];r$LAP[ok]<-r$Pearson[ok]/den[ok]
  r
}
# All bootstrap draws are attempted once, with independent fixed seeds per design.
# No replacement of failures and no optimizer switching: consistent with FULL fits.
run_bootstrap<-function(nm,d,fit,obs,form,xf,B,CHUNK,OUT) {
  br<-c('RQR','AQR','Pearson','LAP','Anscombe')
  folder<-file.path(OUT,'checkpoints',nm);dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  offset_seed<-if(nm=='original')0L else 100000L
  config<-list(version='AUVA_R2_A6_20261206',data=d,coeff=glmmTMB::fixef(fit),B=B,chunk=CHUNK,R=R.version.string,
    pkg=vapply(c('glmmTMB','TMB','Matrix','dplyr'),function(k)as.character(packageVersion(k)),character(1)),
    rng=RNGkind(),hash=tools::md5sum(c('R2_common.R','app_helpers.R','run_app.R','data/AUVA_original_data_2024.csv')))
  cf<-file.path(folder,'config.rds')
  if(file.exists(cf)) {
    if(!identical(readRDS(cf),config))stop('Checkpoint config differs: ',nm,'. Rename output folder before changing code/settings.')
  } else atomic_save(config,cf)
  one<-function(b) {
    st<-data.frame(rep=b,simulation_ok=FALSE,fit_ok=FALSE,diagnostic_ok=FALSE,reason='not_started',warnings='',phi_sq=NA_real_,
      convergence=NA_integer_,pdHess=NA,logLik=NA_real_,n_RQR=0L,n_AQR=0L)
    w<-character()
    v<-tryCatch(withCallingHandlers({
      set.seed(900000L+offset_seed+b)
      dd<-d; y<-as.numeric(simulate(fit,nsim=1)[[1]])
      stopifnot(length(y)==nrow(d),all(is.finite(y)&y>=0&y==floor(y)))
      dd$AnzahlArbeitsunfaelle<-y;st$simulation_ok<-TRUE
      m<-glmmTMB::glmmTMB(form,data=dd,family=glmmTMB::genpois())
      st$convergence<-m$fit$convergence;st$pdHess<-isTRUE(m$sdr$pdHess);st$logLik<-as.numeric(logLik(m))
      if(!fit_ok(m))stop('GP refit failed convergence/Hessian/finite checks')
      st$fit_ok<-TRUE;st$phi_sq<-as.numeric(sigma(m))
      set.seed(1900000L+offset_seed+b)
      r<-residuals_gp(m,dd,'AnzahlArbeitsunfaelle',xf,FALSE,FALSE)$data
      stopifnot(max(abs(r$leverage-obs$leverage))<1e-8)
      r<-fixed_leverage_residuals(r,d$h_exact)
      st$n_RQR<-sum(is.finite(r$RQR));st$n_AQR<-sum(is.finite(r$AQR))
      st$diagnostic_ok<-all(vapply(r[br],function(x)all(is.finite(x)),logical(1)))
      st$reason<-if(st$diagnostic_ok)'ok' else 'nonfinite residual(s); finite paired draws retained'
      data.frame(rep=b,obs_id=d$obs_id,OENACE=d$OENACE,simulated_count=y,r[c('mu_hat','leverage',br)])
    },warning=function(e){w<<-c(w,conditionMessage(e));invokeRestart('muffleWarning')}),
      error=function(e){st$reason<<-conditionMessage(e);NULL})
    st$warnings<-paste(unique(w),collapse=' | ');list(status=st,residuals=v)
  }
  chunks<-split(seq_len(B),ceiling(seq_len(B)/CHUNK))
  paths<-vapply(chunks,function(ix)file.path(folder,paste0(min(ix),'_',max(ix),'.rds')),character(1))
  for(j in seq_along(chunks)) {
    ix<-chunks[[j]];path<-paths[j]
    if(!file.exists(path)) {
      zz<-lapply(ix,one);atomic_save(list(status=bind_rows(lapply(zz,`[[`,'status')),residuals=bind_rows(lapply(zz,`[[`,'residuals'))),path)
    }
    cat(nm,' bootstrap ',max(ix),'/',B,'\n',sep='');flush.console()
  }
  zz<-lapply(paths,readRDS);st<-bind_rows(lapply(zz,`[[`,'status'));rr<-bind_rows(lapply(zz,`[[`,'residuals'))
  stopifnot(nrow(st)==B,!anyDuplicated(st$rep),setequal(st$rep,seq_len(B)))
  write_csv(st,file.path(OUT,'tables',paste0('bootstrap_status_',nm,'.csv')))
  write_csv(data.frame(design=nm,B_attempted=B,B_simulated=sum(st$simulation_ok),B_fit_ok=sum(st$fit_ok),B_all_diagnostics_ok=sum(st$diagnostic_ok),
     B_any_warning=sum(nzchar(st$warnings)),B_fit_failed=B-sum(st$fit_ok)),file.path(OUT,'tables',paste0('bootstrap_fit_summary_',nm,'.csv')))
  if(!nrow(rr))stop('No usable bootstrap draws for ',nm)
  stopifnot(!anyDuplicated(rr[c('rep','obs_id')]),all(rr$rep %in% st$rep[st$fit_ok]))
  # Force paired RQR/AQR validity so the fixed-multiplier identity can be verified.
  paired<-is.finite(rr$RQR)&is.finite(rr$AQR)
  rr$RQR[!paired]<-NA_real_;rr$AQR[!paired]<-NA_real_
  stopifnot(all(abs(rr$AQR[paired]*sqrt(1-rr$leverage[paired])-rr$RQR[paired])<1e-8))
  ans<-bind_rows(lapply(seq_len(nrow(d)),function(i){
    t<-rr[rr$obs_id==d$obs_id[i],];bind_rows(lapply(br,function(k){
      v<-t[[k]];v<-v[is.finite(v)];N<-length(v);o<-obs[[k]][i];s<-raw_summary(v);m<-finalize_moments(s)
      q<-if(N)as.numeric(quantile(v,c(.025,.5,.975))) else rep(NA_real_,3)
      hits<-if(N&&is.finite(o))sum(abs(v)>=abs(o)) else NA_real_
      tail<-if(is.finite(hits))(1+hits)/(N+1) else NA_real_
      mc<-function(p)if(N&&is.finite(p))sqrt(p*(1-p)/N) else NA_real_
      data.frame(design=nm,OENACE=d$OENACE[i],obs_id=d$obs_id[i],leverage=obs$leverage[i],AQR_multiplier=1/sqrt(1-obs$leverage[i]),
        Residual=k,observed=o,B_attempted=B,B_valid=N,as.list(m),MCSE_tail2=mc(m[['prop_abs_gt2']]),MCSE_tail3=mc(m[['prop_abs_gt3']]),
        q025=q[1],q50=q[2],q975=q[3],abs_tail_count=hits,bootstrap_abs_tail=tail,MCSE_abs_tail=mc(if(N)hits/N else NA_real_))
    }))
  }))
  # At each fixed observation the RQR/AQR absolute-rank tail fractions must agree.
  a<-ans[ans$Residual=='RQR',];b<-ans[ans$Residual=='AQR',];stopifnot(identical(a$B_valid,b$B_valid),isTRUE(all.equal(a$bootstrap_abs_tail,b$bootstrap_abs_tail,tolerance=1e-12)))
  write_csv(ans,file.path(OUT,'tables',paste0('bootstrap_observation_calibration_',nm,'.csv')))
  write_csv(ans[ans$OENACE=='B08',],file.path(OUT,'tables',paste0('bootstrap_B08_',nm,'.csv')))
  write_csv(ans[ans$OENACE %in% c('B08','A01','F43','Z00'),],file.path(OUT,'tables',paste0('bootstrap_key_observations_',nm,'.csv')))
  saveRDS(rr,file.path(OUT,'objects',paste0('bootstrap_draws_',nm,'.rds')))
  # Bootstrap distributions of B08 RQR/AQR and observed residual markers.
  t<-rr[rr$OENACE=='B08',] %>% select(RQR,AQR) %>% pivot_longer(everything(),names_to='Residual',values_to='Value') %>% filter(is.finite(Value))
  marks<-ans[ans$OENACE=='B08'&ans$Residual %in% c('RQR','AQR'),]
  if(nrow(t)) {
    p<-ggplot(t,aes(Value))+geom_histogram(aes(y=after_stat(density)),bins=40,fill='grey75',colour='white')+
      geom_vline(data=marks,aes(xintercept=observed),colour='black',linewidth=.65)+geom_vline(xintercept=c(-2,2),linetype='dashed')+
      facet_wrap(~Residual,scales='free',ncol=2)+theme_minimal(base_size=11)+labs(x='Bootstrap residual',y='Density')
    ggsave(file.path(OUT,'figures',paste0('bootstrap_B08_',nm,'.pdf')),p,width=8,height=3.7,device='pdf')
  }
  invisible(ans)
}
# Publication table drafts, separate from the existing manuscript folder.
fmt<-function(x,d=3)ifelse(is.finite(x),formatC(x,format='f',digits=d),'--')
tex_table<-function(df,path,caption,label,align=NULL) {
  # All table fields here are curated ASCII or intentional LaTeX math expressions.
  if(is.null(align))align<-paste0('l',paste(rep('r',ncol(df)-1),collapse=''))
  rows<-apply(df,1,function(z)paste(z,collapse=' & '))
  writeLines(c('\\begin{table}[ht]','\\centering','\\small',paste0('\\caption{',caption,'}'),paste0('\\label{',label,'}'),
    paste0('\\begin{tabular}{',align,'}'),'\\toprule',paste0(paste(names(df),collapse=' & '),' \\\\'),'\\midrule',paste0(rows,' \\\\'),'\\bottomrule','\\end{tabular}','\\end{table}'),path)
}
make_application_tex<-function(OUT,ds,cmp,lrt,gs,summ,rd) {
  path<-function(n)file.path(OUT,'latex',paste0(n,'.tex'))
  nm<-'reduced_noZ';g<-gs[[nm]]; group_codes<-c('Agriculture'='A','Industry'='B--E','Construction'='F','Trade_transport_information'='G--J','Financial_business_services'='K--N','Public_social_other_services'='O--U')
  tex_table(data.frame(Quantity=c('Original rows','Positive exposure rows','Rows in main model','OENACE groups','Group dummy variables'),Value=c(89,88,87,6,5)),path('application_data_summary'),'Descriptive information for the Austrian occupational accident data.','tab:application_data_summary')
  tex_table(data.frame(Group=unname(group_codes[as.character(g$OENACE_group)]),n=g$n,Accidents=g$accidents,Employees=g$employees,Rate=fmt(g$rate_per_1000,2)),path('application_oenace_group_counts'),'NACE A*6 groups in the main application. Rates are accidents per 1,000 employees.','tab:application_oenace_groups')
  for(k in names(cmp)) {
    suf<-switch(k,reduced_noZ='',original='_original',original_noZ='_noZ');a<-cmp[[k]];a<-a[order(a$AIC,na.last=TRUE),]
    lab<-switch(k,reduced_noZ='tab:application_model_comparison',original='tab:application_original',original_noZ='tab:application_noZ')
    tex_table(data.frame(Model=a$Model,df=fmt(a$df,0),AIC=fmt(a$AIC,2),BIC=fmt(a$BIC,2),LogLik=fmt(a$LogLik,2),`Delta AIC`=fmt(a$Delta_AIC,2),check.names=FALSE),path(paste0('application_model_comparison',suf)),paste('Model comparison:',switch(k,reduced_noZ='A*6 main model.',original='original 15-group design.',original_noZ='15-group design excluding Z00.')),lab)
    a<-lrt[[k]];pr<-ifelse(is.na(a$log_p),'--',ifelse(a$log_p<log(.001),'$<0.001$',fmt(a$p_value,3)))
    tex_table(data.frame(Alternative=a$Alternative,LR=fmt(a$LR,2),df=fmt(a$df,0),Reference=ifelse(a$Alternative=='GP','$\\chi_1^2$','$0.5\\chi_0^2+0.5\\chi_1^2$'),`$p$-value`=pr,check.names=FALSE),path(paste0('application_lrt_against_poisson',suf)),'Likelihood-ratio comparisons with the Poisson model within the same design.',paste0('tab:application_lrt_poisson',suf),'lrrlr')
  }
  a<-summ[[nm]]
  tex_table(data.frame(Residual=a$Residual,N=a$N_valid,Mean=fmt(a$mean),SD=fmt(a$sd),Min=fmt(a$Min),Max=fmt(a$Max),`$\\widehat P(|r|>2)$`=fmt(a$prop_abs_gt2),`$\\widehat P(|r|>3)$`=fmt(a$prop_abs_gt3),check.names=FALSE),path('application_residual_summary'),'Residual summary for the A*6 generalized Poisson model.','tab:application_residual_summary')
  a<-rd[[nm]];a<-head(a[is.finite(a$AQR),][order(abs(a$AQR[is.finite(a$AQR)]),decreasing=TRUE),],8)
  tex_table(data.frame(OENACE=a$OENACE,Group=unname(group_codes[as.character(a$OENACE_group)]),Accidents=a$AnzahlArbeitsunfaelle,Employees=a$AnzahlBeschaeftigte,`Fitted mean`=fmt(a$mu_hat,2),Leverage=fmt(a$leverage,4),AQR=fmt(a$AQR),RQR=fmt(a$RQR),DPIT=fmt(a$DPIT),check.names=FALSE),path('application_top_by_AQR'),'Largest absolute adjusted quantile residuals in the A*6 generalized Poisson model.','tab:application_top_AQR','llrrrrrrr')
}
make_bootstrap_tex<-function(OUT) {
  a<-bind_rows(lapply(c('original','reduced_noZ'),function(k)read.csv(file.path(OUT,'tables',paste0('bootstrap_B08_',k,'.csv')))))
  a<-a[a$Residual %in% c('RQR','AQR'),]
  tex_table(data.frame(Design=ifelse(a$design=='original','Original','A*6'),Residual=a$Residual,B=a$B_valid,Observed=fmt(a$observed),SD=fmt(a$sd),`$\\widehat P(|r|>2)$`=fmt(a$prop_abs_gt2),`$\\widehat P(|r|>3)$`=fmt(a$prop_abs_gt3),`Abs. tail`=fmt(a$bootstrap_abs_tail),check.names=FALSE),file.path(OUT,'latex','application_bootstrap_B08.tex'),'Fixed-design parametric bootstrap calibration for B08. Absolute-tail fractions are descriptive, not formal outlier-test p-values.','tab:application_bootstrap_B08','llrrrrrr')
}
