# ASMBI R2: shared GP diagnostics. Source only; no fitting on source().
# Yang (2024), DOI 10.1080/10618600.2024.2303336, equations (2)-(5).
# Based on the AUVA GitHub implementation, with inclusive inverse and audits.
stopifnot(requireNamespace('glmmTMB', quietly=TRUE))
if (packageVersion('glmmTMB') < '1.1.15') stop('Use glmmTMB >= 1.1.15; preferably the original 1.1.15 environment.')
clip_probability <- function(p, eps=1e-10) pmin(pmax(p,eps),1-eps)
convert_genpois_parameters <- function(mu, phi_sq) {
  stopifnot(all(is.finite(mu) & mu>0), length(phi_sq)==1L,
            is.finite(phi_sq), phi_sq>0)
  phi <- sqrt(phi_sq); alpha <- 1-1/phi
  list(phi=phi, alpha=alpha, lambda1=mu/phi, lambda2=alpha)
}
dgenpois_jz <- function(x, lambda1, lambda2) {
  # Vectorized form of the original GitHub log-PMF.
  term <- lambda1+lambda2*x
  p <- numeric(length(x)); ok <- is.finite(x)&x>=0&x==floor(x)&term>0
  p[ok] <- exp(log(lambda1)+(x[ok]-1)*log(term[ok])-term[ok]-lgamma(x[ok]+1))
  p
}
build_genpois_cdf_grid <- function(mu, phi_sq, y_observed,
                                   tail_tol=1e-10, max_upper=500000L) {
  par <- convert_genpois_parameters(mu,phi_sq)
  a <- par$lambda2; l1 <- par$lambda1
  formal_upper <- if(a<0) max(0,ceiling(-l1/a)-1) else Inf
  upper <- min(max_upper,formal_upper,max(50,ceiling(mu+25*sqrt(mu*phi_sq)+50),y_observed))
  if (!is.finite(upper)) stop('Nonfinite GP grid limit')
  repeat {
    support <- seq.int(0,upper); prob <- dgenpois_jz(support,l1,a)
    if(any(!is.finite(prob))||sum(prob)<=0) stop('Invalid GP PMF')
    mass <- sum(prob)
    if(upper>=formal_upper || mass>=1-tail_tol || upper>=max_upper) break
    upper <- min(max_upper,formal_upper,2*upper)
  }
  reached_endpoint <- is.finite(formal_upper)&&upper>=formal_upper
  cdf <- pmin(cumsum(prob),1)
  # Correct only rounding at the actual finite endpoint, not a material mass defect.
  if(reached_endpoint && abs(mass-1)<=tail_tol) cdf[length(cdf)] <- 1
  list(cdf=cdf,mass=mass,upper=upper,
       finite_support=a<0, reached_endpoint=reached_endpoint, outside=y_observed>formal_upper || y_observed>upper,
       tail_incomplete=!reached_endpoint && mass<1-tail_tol)
}
# F(F^(-1)(s)) = largest CDF value <= s; 0 if no such support point.
# This handles ties inclusively (Yang equation 2) and avoids O(n^2) R loops.
yang_second_pit <- function(cdfs, a) {
  n <- length(a); stopifnot(n>=2L,length(cdfs)==n,all(is.finite(a)),all(a>=0&a<=1))
  total <- numeric(n)
  for(j in seq_len(n)) {
    f <- cdfs[[j]]
    v <- c(0,f)[findInterval(a,f)+1L]
    v[j] <- 0
    total <- total+v
  }
  total/(n-1)
}
compute_dpit_genpois <- function(fit,data,response_variable,scale=c('normal','uniform'),
                                  mass_tol=1e-6, tail_tol=1e-10, mass_accept_tol=1e-4) {
  scale <- match.arg(scale); y <- data[[response_variable]]; n <- length(y)
  mu <- as.numeric(fitted(fit)); ds <- as.numeric(sigma(fit))
  stopifnot(n>=2L,length(mu)==n,all(is.finite(y)&y>=0&y==floor(y)))
  grids <- lapply(seq_len(n),function(j) build_genpois_cdf_grid(mu[j],ds,y[j],tail_tol))
  mass <- vapply(grids,`[[`,numeric(1),'mass')
  outside <- vapply(grids,`[[`,logical(1),'outside')
  tail_bad <- vapply(grids,`[[`,logical(1),'tail_incomplete')
  # Retain the package CDF convention, not a renormalized likelihood.
  # A small finite-support excess can be accepted ONLY if the entire grid
  # agrees with glmmTMB::pgenpois and ends at one. Larger defects are excluded
  # from DPIT only; the other residuals remain available.
  stopifnot(mass_accept_tol >= mass_tol, mass_tol > 0)
  strict_bad <- abs(mass-1)>mass_tol
  endpoint_bad <- vapply(grids,function(g) g$reached_endpoint &&
                           abs(tail(g$cdf,1)-1)>tail_tol,logical(1))
  candidate <- strict_bad | endpoint_bad
  accepted <- mismatch <- rep(FALSE,n)
  package_diff <- rep(NA_real_,n)
  pars <- convert_genpois_parameters(mu,ds)
  for(j in which(candidate)) {
    g <- grids[[j]]
    if(!g$finite_support || !g$reached_endpoint || outside[j] || tail_bad[j] ||
       abs(mass[j]-1)>mass_accept_tol) next
    k <- seq.int(0,g$upper)
    Fpkg <- tryCatch(vapply(k,function(v) glmmTMB::pgenpois(v,pars$lambda1[j],pars$lambda2),numeric(1)),
                     error=function(e) rep(NA_real_,length(k)))
    if(any(!is.finite(Fpkg))) {mismatch[j]<-TRUE; next}
    package_diff[j] <- max(abs(Fpkg-g$cdf))
    if(package_diff[j]>1e-10 || any(Fpkg<0 | Fpkg>1) || any(diff(Fpkg)<0) ||
       abs(tail(Fpkg,1)-1)>tail_tol) {mismatch[j]<-TRUE; next}
    grids[[j]]$cdf <- Fpkg
    grids[[j]]$cdf[length(Fpkg)] <- 1
    accepted[j] <- TRUE
  }
  invalid <- (candidate & !accepted) | outside | tail_bad
  a <- vapply(seq_len(n),function(j) {
    g <- grids[[j]]; g$cdf[min(y[j]+1,length(g$cdf))]
  },numeric(1))
  audit <- c(mass_error_max=max(abs(mass-1)),n_mass_bad=sum(strict_bad),
             n_outside=sum(outside),n_tail_incomplete=sum(tail_bad),
             n_first_at_one=sum(a>=1),n_first_at_zero=sum(a<=0),
             n_second_at_one=NA_real_,n_second_at_zero=NA_real_,n_clipped=NA_real_,
             n_mass_accepted=sum(accepted),n_mass_rejected=sum(candidate & !accepted),
             n_package_cdf_mismatch=sum(mismatch),
             package_cdf_diff_max=if(any(is.finite(package_diff)))max(package_diff,na.rm=TRUE) else NA_real_,
             strict_mass_ok=as.integer(!any(strict_bad | outside | tail_bad)))
  if(any(invalid)) return(list(value=rep(NA_real_,n),audit=audit,ok=FALSE))
  # At s=1 use the CDF of F(Y) at 1, which is 1 by definition.
  u <- yang_second_pit(lapply(grids,`[[`,'cdf'),a)
  u[a>=1] <- 1
  audit[c('n_second_at_one','n_second_at_zero','n_clipped')] <-
    c(sum(u>=1),sum(u<=0),sum(u<1e-10|u>1-1e-10))
  # Clipping only for normal scores; endpoint frequencies are retained in audit.
  list(value=if(scale=='normal') qnorm(clip_probability(u)) else u,
       audit=audit,ok=TRUE)
}
fit_ok <- function(fit) {
  !is.null(fit) && isTRUE(fit$fit$convergence==0) && isTRUE(fit$sdr$pdHess) &&
    isTRUE(is.finite(as.numeric(logLik(fit)))) &&
    all(is.finite(fitted(fit)) & fitted(fit)>0) &&
    isTRUE(is.finite(sigma(fit)) && sigma(fit)>0)
}
working_leverage <- function(fit,data,formula_x) {
  X <- model.matrix(formula_x,data); mu <- as.numeric(fitted(fit))
  stopifnot(nrow(X)==length(mu),all(is.finite(mu)&mu>0))
  q <- qr(sqrt(mu)*X)
  if(q$rank!=ncol(X)) stop('Rank-deficient weighted design')
  h <- rowSums(qr.Q(q)^2)
  stopifnot(all(h>=-1e-10 & h<=1+1e-10),abs(sum(h)-ncol(X))<1e-7)
  pmin(pmax(h,0),1)
}
residuals_gp <- function(fit,data,yvar='y',formula_x=~x,compute_dpit=TRUE,
                         anscombe_alternative=FALSE) {
  y <- data[[yvar]]; mu <- as.numeric(fitted(fit)); ds <- as.numeric(sigma(fit)); phi <- sqrt(ds)
  stopifnot(length(y)==length(mu),identical(as.numeric(model.response(model.frame(fit))),as.numeric(y)))
  h <- working_leverage(fit,data,formula_x)
  p <- (y-mu)/(phi*sqrt(mu)); r <- as.numeric(residuals(fit,type='dunn-smyth'))
  stopifnot(length(r)==length(y))
  d <- sqrt(pmax(1-h,0)); valid <- d>1e-8
  aqr <- lap <- rep(NA_real_,length(y)); aqr[valid] <- r[valid]/d[valid]; lap[valid] <- p[valid]/d[valid]
  out <- data.frame(obs_id=seq_along(y),mu_hat=mu,leverage=h,
                    Pearson=p,RQR=r,AQR=aqr,LAP=lap,
                    Anscombe=(3/2)*(y^(2/3)-mu^(2/3))/(phi*mu^(1/6)))
  stopifnot(isTRUE(all.equal(out$AQR[valid]*d[valid],r[valid],tolerance=1e-10)))
  audit <- NULL
  if(compute_dpit) {
    z <- tryCatch(compute_dpit_genpois(fit,data,yvar),error=function(e) {
      warning('DPIT calculation: ',conditionMessage(e),call.=FALSE)
      list(value=rep(NA_real_,length(y)),audit=setNames(rep(NA_real_,14),
        c('mass_error_max','n_mass_bad','n_outside','n_tail_incomplete','n_first_at_one',
          'n_first_at_zero','n_second_at_one','n_second_at_zero','n_clipped',
          'n_mass_accepted','n_mass_rejected','n_package_cdf_mismatch','package_cdf_diff_max','strict_mass_ok')),ok=FALSE)
    })
    out$DPIT <- z$value; audit <- c(z$audit,dpit_ok=as.integer(z$ok))
  }
  if(anscombe_alternative) {
    q <- 2/(3*phi)
    # Stable evaluation of the reviewer-suggested power; not the main R1 residual.
    z <- rep(-1/q,length(y)); pos <- y>0
    z[pos] <- expm1(q*log(y[pos]/mu[pos]))/q
    out$Anscombe_GP <- sqrt(mu)/phi*z
  }
  list(data=out,dpit_audit=audit)
}
# Moment sums computed ONLY from finite residuals; denominators recorded separately.
raw_summary <- function(v) {
  z <- v[is.finite(v)]; N <- length(z)
  c(N_total=length(v),N=N,sum1=sum(z),sum2=sum(z^2),sum3=sum(z^3),sum4=sum(z^4),
    count2=sum(abs(z)>2),count3=sum(abs(z)>3))
}
finalize_moments <- function(s) {
  N <- s[['N']]; m <- if(N>0) s[['sum1']]/N else NA_real_
  m2 <- if(N>0) s[['sum2']]/N-m^2 else NA_real_
  sd <- if(N>1) sqrt(max(0,m2*N/(N-1))) else NA_real_
  skew <- kurt <- NA_real_
  if(is.finite(sd)&&sd>0) {
    skew <- (s[['sum3']]/N-3*m*s[['sum2']]/N+2*m^3)/sd^3
    kurt <- (s[['sum4']]/N-4*m*s[['sum3']]/N+6*m^2*s[['sum2']]/N-3*m^4)/sd^4
  }
  c(mean=m,sd=sd,skew=skew,kurt=kurt,prop_abs_gt2=if(N>0)s[['count2']]/N else NA_real_,
    prop_abs_gt3=if(N>0)s[['count3']]/N else NA_real_)
}
atomic_save <- function(x,path) {
  tmp <- paste0(path,'.tmp'); saveRDS(x,tmp)
  if(file.exists(path)) stop('Checkpoint already exists: ',path)
  if(!file.rename(tmp,path)) stop('Cannot finalize checkpoint: ',path)
}
write_csv <- function(x,path) utils::write.csv(x,path,row.names=FALSE,na='')
# Deterministic unit tests for inclusive inverse, leave-one-out and empty lower support.
stopifnot(isTRUE(all.equal(yang_second_pit(list(c(.2,.5,1),c(.2,.6,1)),c(.2,.5)),c(.2,.5))))
stopifnot(isTRUE(all.equal(yang_second_pit(list(c(.2,.5,1),c(.3,.6,1)),c(.2,.3)),c(0,.2))))
