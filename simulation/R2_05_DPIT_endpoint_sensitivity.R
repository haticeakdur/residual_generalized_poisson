# ASMBI R2: targeted endpoint sensitivity; do NOT replace the main FULL results.
# Run in the same FULL v2 folder and software environment.
# A finite-support CDF completion is ONLY a sensitivity convention, not a
# correction of the fitted GP likelihood or a claim of exact package agreement.
INPUT <- "R2_simulation_outputs_v2"
OUT <- "R2_endpoint_sensitivity_outputs"
MAX_MASS <- 1e-6
TAIL_TOL <- 1e-10
source("R2_common.R")
stopifnot(requireNamespace("dplyr",quietly=TRUE),dir.exists(INPUT))
cfg <- readRDS(file.path(INPUT,"config.rds"))
stopifnot(identical(cfg$R,R.version.string),identical(cfg$alt,FALSE),
          identical(cfg$common,unname(tools::md5sum("R2_common.R"))))
pv <- sapply(names(cfg$packages),function(z)as.character(packageVersion(z)))
if(!identical(pv,cfg$packages)) stop("Use the exact FULL-run package versions.")
do.call(RNGkind,as.list(cfg$RNG))
audit <- read.csv(file.path(INPUT,"DPIT_audit_by_rep.csv"))
stopifnot(nrow(audit)==420000L,!anyDuplicated(audit$original_index),
          all(audit$dpit_ok %in% c(0,1)),sum(audit$dpit_ok==0)==2911L)
files <- list.files(INPUT,pattern="^rep_stats_.*[.]rds$",full.names=TRUE)
stopifnot(length(files)==84L)
full <- expand.grid(n=c(50,100,200),phi_sq=c(.70,.85,1,1.25,1.5,2,3),
 scenario=c("correct","high_leverage_extrapolation","outlier","leverage_comparable_mean"),
 rep=seq_len(5000L),KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
full$original_index <- seq_len(nrow(full))
full$seed <- 100000L+full$original_index
stopifnot(all(audit$n==full$n[audit$original_index]),
          all(audit$rep==full$rep[audit$original_index]),
          all(audit$phi_sq==full$phi_sq[audit$original_index]),
          all(audit$scenario==full$scenario[audit$original_index]))
high_designs <- c("high_leverage_extrapolation","leverage_comparable_mean")
SUMS <- c("N_total","N","sum1","sum2","sum3","sum4","count2","count3")
METRICS <- c("mean","sd","skew","kurt","prop_abs_gt2","prop_abs_gt3")
METHODS <- c("Pearson","RQR","AQR","LAP","Anscombe")
dir.create(OUT,showWarnings=FALSE)
cp <- file.path(OUT,"checkpoints");dir.create(cp,showWarnings=FALSE)
local_cfg <- list(original=cfg,max_mass=MAX_MASS,tail_tol=TAIL_TOL,
  script=unname(tools::md5sum("R2_05_DPIT_endpoint_sensitivity.R")))
# No change to original files. A different script or original audit needs a fresh OUT.
local_cfg$audit <- unname(tools::md5sum(file.path(INPUT,"DPIT_audit_by_rep.csv")))
cf <- file.path(OUT,"config.rds")
if(file.exists(cf)) stopifnot(identical(readRDS(cf),local_cfg)) else atomic_save(local_cfg,cf)
writeLines(capture.output(sessionInfo()),file.path(OUT,"sessionInfo.txt"))

one <- function(a,old,old_audit) {
  n <- a$n; ds <- a$phi_sq; scenario <- a$scenario
  info <- data.frame(original_index=a$original_index,rep=a$rep,seed=a$seed,n=n,
     phi_sq=ds,scenario=scenario,reproduced=FALSE,eligible=FALSE,recovered=FALSE,
     reason="not_started",mass_error_original=old_audit$mass_error_max,
     mass_error_refit=NA_real_,n_endpoint_deficit=NA_integer_,max_endpoint_deficit=NA_real_,
     n_completed=0L,n_first_at_one=NA_integer_,n_second_at_one=NA_integer_,
     n_second_at_zero=NA_integer_,n_clipped=NA_integer_,warnings="",stringsAsFactors=FALSE)
  warnings <- character()
  ans <- tryCatch(withCallingHandlers({
    set.seed(a$seed)
    x <- runif(n,0,1); high <- outlier <- rep(FALSE,n)
    if(scenario %in% high_designs) {
      nh <- max(1,round(.05*n)); idx <- sample(seq_len(n),nh)
      x[idx] <- runif(nh,3,5);high[idx] <- TRUE
    }
    b1 <- if(scenario=="leverage_comparable_mean") 0 else .5
    mu <- exp(1+b1*x)
    y <- as.integer(glmmTMB::simulate_new(~x,newdata=data.frame(x=x),
      family=glmmTMB::genpois(),newparams=list(beta=c(1,b1),betadisp=log(ds)),nsim=1)[[1]])
    if(length(y)!=n||anyNA(y)||any(y<0)) stop("Invalid simulated response")
    if(scenario=="outlier") {
      idx <- sample(seq_len(n),max(1,round(.05*n)))
      y[idx] <- y[idx]+ceiling(4*sqrt(mu[idx]*ds));outlier[idx] <- TRUE
    }
    dat <- data.frame(y=y,x=x)
    fit <- glmmTMB::glmmTMB(y~x,family=glmmTMB::genpois(),data=dat)
    if(!fit_ok(fit)) stop("Refit failed")
    zz <- residuals_gp(fit,dat,compute_dpit=TRUE,anscombe_alternative=FALSE)
    r <- zz$data; h <- r$leverage; au <- zz$dpit_audit
    if(!isTRUE(au[["dpit_ok"]]==0)) stop("Original DPIT failure not reproduced")
    info$mass_error_refit <- au[["mass_error_max"]]
    if(!isTRUE(abs(info$mass_error_refit-info$mass_error_original)<=5e-12))
      stop("Original mass error not reproduced")
    for(k in c("n_mass_bad","n_outside","n_tail_incomplete","n_mass_rejected",
               "n_mass_accepted","n_package_cdf_mismatch","strict_mass_ok"))
      if(!isTRUE(as.numeric(au[[k]])==as.numeric(old_audit[[k]]))) stop("Audit mismatch: ",k)
    # Exactly the original grouping and RNG order. Verify every available non-DPIT
    # sufficient statistic in this replication before considering a new DPIT result.
    xg <- dplyr::ntile(x,3); hg <- dplyr::ntile(h,3)
    groups <- list(global=rep(TRUE,n))
    if(scenario=="correct" && n==200) {
      for(k in 1:3) {groups[[paste0("x_",k)]] <- xg==k; groups[[paste0("h_tertile_",k)]] <- hg==k}
    }
    if(scenario %in% high_designs) {
      groups$design_regular <- !high; groups$design_high <- high
      groups$h_le_2p_n <- h<=4/n;groups$h_gt_2p_n <- h>4/n
      groups$h_le_3p_n <- h<=6/n;groups$h_gt_3p_n <- h>6/n
    }
    if(scenario=="outlier") {groups$contaminated <- outlier;groups$uncontaminated <- !outlier}
    groups <- groups[vapply(groups,any,logical(1))]
    for(g in names(groups)) for(nm in METHODS) {
      t <- old[old$group==g & old$Residual==nm,]
      s <- raw_summary(r[[nm]][groups[[g]]])
      if(nrow(t)!=1L) stop("Missing original group or residual")
      v <- as.numeric(unlist(t[SUMS],use.names=FALSE))
      if(any(!is.finite(v))||any(abs(v-as.numeric(s))>1e-8*(1+abs(v))))
        stop("Original residual statistics not reproduced: ",g," ",nm)
      if(!all(v[c(1,2,7,8)]==as.numeric(s)[c(1,2,7,8)]))
        stop("Original counts not reproduced")
    }
    info$reproduced <- TRUE
    # Inspect every failed fit, but only consider <= 1e-6 for completion.
    muhat <- as.numeric(fitted(fit)); dhat <- as.numeric(sigma(fit))
    grids <- lapply(seq_len(n),function(j)build_genpois_cdf_grid(muhat[j],dhat,y[j],TAIL_TOL))
    mass <- vapply(grids,`[[`,numeric(1),"mass")
    end <- vapply(grids,`[[`,logical(1),"reached_endpoint")
    last <- vapply(grids,function(g)tail(g$cdf,1),numeric(1))
    ix <- which(end & last<1-TAIL_TOL)
    info$n_endpoint_deficit <- length(ix)
    info$max_endpoint_deficit <- if(length(ix)) max(1-last[ix]) else 0
    if(max(abs(mass-1))>MAX_MASS) {
      info$reason <- if(max(abs(mass-1))>1e-4)"mass_above_1e-4" else "mass_above_1e-6"
      {info$warnings <- paste(unique(warnings),collapse=" | ");return(list(info=info,stats=NULL))}
    }
    if(any(vapply(grids,`[[`,logical(1),"outside")) ||
       any(vapply(grids,`[[`,logical(1),"tail_incomplete")) || !length(ix)) {
      info$reason <- "not_endpoint_only";{info$warnings <- paste(unique(warnings),collapse=" | ");return(list(info=info,stats=NULL))}
    }
    info$eligible <- TRUE
    pars <- convert_genpois_parameters(muhat,dhat)
    for(j in ix) {
      g <- grids[[j]]
      k <- seq.int(0,g$upper)
      Fpkg <- vapply(k,function(v)glmmTMB::pgenpois(v,pars$lambda1[j],pars$lambda2),numeric(1))
      if(any(!is.finite(Fpkg)) || any(Fpkg<0|Fpkg>1) || any(diff(Fpkg)<0) ||
         max(abs(Fpkg-g$cdf))>TAIL_TOL || 1-tail(Fpkg,1)>MAX_MASS) {
        info$reason <- "package_check_failed";{info$warnings <- paste(unique(warnings),collapse=" | ");return(list(info=info,stats=NULL))}
      }
      # Complete the CDF only at the last finite support point:
      # adds at most MAX_MASS to the final atom. Earlier CDF values unchanged.
      grids[[j]]$cdf[length(g$cdf)] <- 1
    }
    fs <- lapply(grids,`[[`,"cdf")
    if(any(!vapply(fs,function(f)all(is.finite(f))&&all(f>=0&f<=1)&&all(diff(f)>=0),logical(1))))
      stop("Invalid completed CDF")
    first <- vapply(seq_len(n),function(j)fs[[j]][y[j]+1L],numeric(1))
    u <- yang_second_pit(fs,first);u[first>=1] <- 1
    v <- qnorm(clip_probability(u))
    if(any(!is.finite(v))) stop("Nonfinite sensitivity DPIT")
    info$n_completed <- length(ix)
    info$n_first_at_one <- sum(first>=1)
    info$n_second_at_one <- sum(u>=1)
    info$n_second_at_zero <- sum(u<=0)
    info$n_clipped <- sum(u<1e-10|u>1-1e-10)
    st <- do.call(rbind,lapply(names(groups),function(g) {
      s <- raw_summary(v[groups[[g]]]);m <- finalize_moments(s)
      data.frame(original_index=a$original_index,group=g,Residual="DPIT",
        as.list(s),as.list(m),check.names=FALSE)
    }))
    od <- old[old$Residual=="DPIT",]
    stopifnot(setequal(st$group,od$group),all(od$N==0),
       all(st$N_total==od$N_total[match(st$group,od$group)]))
    info$recovered <- TRUE;info$reason <- "endpoint_completed_sensitivity"
    list(info=info,stats=st)
  },warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),
  error=function(e){info$reason <- paste0("ERROR: ",conditionMessage(e));list(info=info,stats=NULL)})
  ans$info$warnings <- paste(unique(warnings),collapse=" | ")
  ans
}

# Summary by original definition: average per-rep moments plus pooled moments.
fm <- function(x)if(any(is.finite(x)))mean(x[is.finite(x)])else NA_real_
se <- function(x){x<-x[is.finite(x)];if(length(x)>1)sd(x)/sqrt(length(x))else NA_real_}
summarize <- function(t,label,key) {
  if(!nrow(t))return(NULL)
  dplyr::bind_rows(lapply(split(t,interaction(t$group,t$Residual,drop=TRUE)),function(z){
    s <- colSums(z[SUMS]);m <- finalize_moments(s)
    out <- list(group=z$group[1],Residual=z$Residual[1],sample=label,
       B_group=nrow(z),B_complete=sum(z$N==z$N_total),pooled_N_total=s[["N_total"]],pooled_N=s[["N"]])
    for(k in METRICS) {
      out[[paste0("avg_",k)]] <- fm(z[[k]])
      out[[paste0("mcse_",k)]] <- se(z[[k]])
      out[[paste0("B_valid_",k)]] <- sum(is.finite(z[[k]]))
      out[[paste0("pooled_",k)]] <- m[[k]]
    }
    as.data.frame(c(as.list(key),out))
  }))
}

results <- counts <- logs <- recovered <- list()
for(i in seq_along(files)) {
  t <- readRDS(files[i]);key <- unique(t[c("scenario","n","phi_sq")])
  stopifnot(nrow(key)==1L,!anyDuplicated(t[c("original_index","group","Residual")]))
  d <- t[t$group=="global" & t$Residual=="DPIT",]
  stopifnot(nrow(d)==5000L,all(d$N==0|d$N==d$N_total))
  ids <- d$original_index[d$N==d$N_total]
  bad <- d$original_index[d$N==0]
  aa <- audit[match(bad,audit$original_index),]
  stopifnot(all(aa$dpit_ok==0))
  new <- NULL
  if(length(bad)) {
    f <- file.path(cp,basename(files[i]))
    if(file.exists(f)) obj <- readRDS(f) else {
      # split only the affected rows so refits do not scan the whole cell repeatedly.
      old <- split(t[t$original_index %in% bad,],t$original_index[t$original_index %in% bad])
      rr <- lapply(seq_along(bad),function(j) {
        id <- bad[j];one(full[id,],old[[as.character(id)]],aa[j,])
      })
      obj <- list(log=dplyr::bind_rows(lapply(rr,`[[`,"info")),
                  stats=dplyr::bind_rows(lapply(rr,`[[`,"stats")))
      atomic_save(obj,f)
    }
    stopifnot(setequal(obj$log$original_index,bad),!anyDuplicated(obj$log$original_index))
    logs[[i]] <- obj$log;new <- obj$stats
  }
  t2 <- t
  if(!is.null(new)&&nrow(new)>0) {
    stopifnot(!anyDuplicated(new[c("original_index","group","Residual")]))
    idkey <- function(z)paste(z$original_index,z$group,z$Residual,sep="|")
    idx <- match(idkey(new),idkey(t))
    stopifnot(!anyNA(idx),all(t$N[idx]==0),all(t$N_total[idx]==new$N_total))
    t2[idx,c(SUMS,METRICS)] <- new[c(SUMS,METRICS)]
    recovered[[i]] <- cbind(key[rep(1,nrow(new)),,drop=FALSE],new)
  }
  ids2 <- t2$original_index[t2$group=="global"&t2$Residual=="DPIT"&t2$N==t2$N_total]
  stopifnot(all(ids %in% ids2))
  counts[[i]] <- cbind(key,B_total=5000L,B_baseline=length(ids),
    B_excluded_baseline=length(bad),B_recovered=length(ids2)-length(ids),
    B_endpoint=length(ids2),B_excluded_endpoint=5000L-length(ids2))
  results[[i]] <- dplyr::bind_rows(summarize(t,"baseline_available",key),
    summarize(t2,"endpoint_available",key),
    summarize(t[t$original_index %in% ids,],"baseline_matched",key),
    summarize(t2[t2$original_index %in% ids2,],"endpoint_matched",key))
  cat(i,"/84",basename(files[i])," baseline",length(ids)," sensitivity",length(ids2),"\n")
  flush.console()
}
log <- dplyr::bind_rows(logs);counts <- dplyr::bind_rows(counts)
res <- dplyr::bind_rows(results)
stopifnot(nrow(log)==2911L,!anyDuplicated(log$original_index),nrow(counts)==84L,
  sum(counts$B_total)==420000L,sum(counts$B_recovered)==sum(log$recovered))
write_csv(log,file.path(OUT,"endpoint_recovery_audit.csv"))
write_csv(counts,file.path(OUT,"endpoint_counts.csv"))
write_csv(res,file.path(OUT,"endpoint_all_methods_all_groups.csv"))
keys <- c("scenario","n","phi_sq","group","Residual")
dp <- res[res$Residual=="DPIT",]
compare <- merge(dp[dp$sample=="baseline_available",],dp[dp$sample=="endpoint_available",],
                 by=keys,suffixes=c("_baseline","_endpoint"))
for(k in c(paste0("avg_",METRICS),paste0("pooled_",METRICS)))
  compare[[paste0("delta_",k)]] <- compare[[paste0(k,"_endpoint")]]-compare[[paste0(k,"_baseline")]]
write_csv(compare,file.path(OUT,"DPIT_endpoint_sensitivity_pooled.csv"))
write_csv(compare[compare$group=="global",],file.path(OUT,"DPIT_endpoint_sensitivity_global.csv"))
saveRDS(dplyr::bind_rows(recovered),file.path(OUT,"recovered_DPIT_stats_sensitivity.rds"))
print(table(log$reason,useNA="ifany"))
cat("Original baseline is unchanged. Sensitivity only. Results:",OUT,"\n")
if(any(!log$reproduced)|any(grepl("^ERROR:",log$reason))) warning("Some refits/verification failed; inspect audit before interpreting.")
