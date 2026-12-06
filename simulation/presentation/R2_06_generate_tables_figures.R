# ASMBI R2: reproduce simulation tables S1--S10 and figures 1--5, S1--S5.
# No fitting or simulation. Run in the extracted folder containing data/.
# Dependencies: ggplot2 (and its installed dependency scales); base R tables.
DATA_DIR <- "data"
OUT_DIR <- "R2_tables_figures_R"
if (!requireNamespace("ggplot2", quietly=TRUE))
  stop('Install ggplot2 first: install.packages("ggplot2")')
suppressPackageStartupMessages(library(ggplot2))
dir.create(OUT_DIR, recursive=TRUE, showWarnings=FALSE)
rd <- function(f) {
  f <- file.path(DATA_DIR,f)
  if (!file.exists(f)) stop("Missing input: ",f)
  read.csv(f,stringsAsFactors=FALSE,check.names=FALSE)
}
S <- rd("resid_summary_R2.csv")
X <- rd("Table_S3_corrected.csv")
H <- rd("Table_S4_corrected.csv")
L <- rd("high_leverage_RQR_AQR.csv")
D <- rd("outlier_detection_R2.csv")
T <- rd("test_summary.csv")
F <- rd("fit_summary_R2.csv")
C <- rd("endpoint_counts.csv")
M <- rd("matched_comparison_global.csv")
MP <- rd("matched_comparison_all_groups.csv")
E <- rd("DPIT_endpoint_sensitivity_global.csv")
EP <- rd("DPIT_endpoint_sensitivity_pooled.csv")
oldfit <- rd("fit_summary.csv")
LEV <- rd("leverage_summary.csv")
scs <- c("correct","high_leverage_extrapolation","outlier","leverage_comparable_mean")
scname <- setNames(c("Correct specification","High-leverage/extrapolation","Localized response contamination","Comparable-mean leverage"),scs)
short <- setNames(c("Correct","Extrapolation","Contamination","Comparable mean"),scs)
res <- c("Pearson","LAP","RQR","AQR","DPIT","Anscombe")
phis <- c(.7,.85,1,1.25,1.5,2,3); ns <- c(50,100,200)
keys <- c("scenario","n","phi_sq")
# Reject pilot or incomplete CSVs, and check the final counts.
stopifnot(nrow(S)==504L,nrow(F)==84L,nrow(C)==84L,nrow(T)==84L,
          nrow(oldfit)==84L,nrow(LEV)==84L,
          !anyDuplicated(S[c(keys,"Residual")]),!anyDuplicated(C[keys]),
          all(S$B_attempted==5000),all(F$n_fit_ok==5000),all(T$n_success==5000),
          all(oldfit$n_fail==0),all(C$B_total==5000),
          sum(S$n_success)==6*420000-2911,sum(C$B_baseline)==417089,
          sum(C$B_recovered)==2452,sum(C$B_endpoint)==419541,
          sum(C$B_excluded_endpoint)==459,
          all(C$B_baseline+C$B_recovered==C$B_endpoint),
          all(C$B_endpoint+C$B_excluded_endpoint==C$B_total),
          setequal(S$scenario,scs),setequal(S$Residual,res),
          setequal(S$n,ns),setequal(S$phi_sq,phis))
stopifnot(all(vapply(split(X$N_total,list(X$phi_sq,X$group),drop=TRUE),
  function(x) length(unique(x))==1L,logical(1))))
# Each lookup must yield exactly one row.
one <- function(d,...) {
  crit <- list(...); keep <- rep(TRUE,nrow(d))
  for (k in names(crit)) {
    stopifnot(k %in% names(d)); keep <- keep & !is.na(d[[k]]) & d[[k]]==crit[[k]]
  }
  z <- d[keep,,drop=FALSE]
  if(nrow(z)!=1L) stop("Expected one row: ",paste(names(crit),crit,collapse=", "))
  z
}
fmt <- function(v,k=4L) {
  stopifnot(length(v)==1L,is.finite(v))
  if(abs(v)<.5*10^(-k)) v <- 0
  sprintf(paste0("%.",k,"f"),v)
}
int <- function(v) sprintf("%.0f",v)
metrics <- c("mean","sd","skew","kurt","prop_abs_gt2","prop_abs_gt3")
statrow <- function(z) vapply(seq_along(metrics),function(i)
  fmt(z[[metrics[i]]],if(i<=4) 3L else 4L),character(1))
phi <- "$\\phi^2$"; tail2 <- "$\\widehat P(|r|>2)$"; tail3 <- "$\\widehat P(|r|>3)$"
# TeX writer: same labels and numerical precision as previous R2 bundle.
# RtwoColor is defined in the revised main TeX. Requires booktabs, longtable,
# graphicx (S5), and xcolor. Use \providecommand{\RtwoColor}{} if standalone.
write_table <- function(fn,cap,label,cols,head,rows,long=TRUE,resize=FALSE) {
  rows <- as.matrix(rows); stopifnot(ncol(rows)==length(head),nchar(cols)==length(head))
  br <- paste0(" ",strrep(intToUtf8(92),2))
  h <- paste0(paste(head,collapse=" & "),br)
  rr <- apply(rows,1,function(x) paste0(paste(x,collapse=" & "),br))
  pre <- c("\\begingroup","\\RtwoColor","\\scriptsize\\setlength{\\tabcolsep}{3pt}")
  if(long) {
    text <- c(pre,paste0("\\begin{longtable}{",cols,"}"),
      paste0("\\caption{",cap,"}\\label{",label,"}",br),
      "\\toprule",h,"\\midrule","\\endfirsthead","\\toprule",h,"\\midrule","\\endhead",
      "\\midrule","\\endfoot","\\bottomrule","\\endlastfoot",rr,"\\end{longtable}")
  } else {
    text <- c(pre,"\\begin{table}[!htbp]","\\RtwoColor",
      paste0("\\centering\\caption{",cap,"}\\label{",label,"}"),
      if(resize) "\\resizebox{\\textwidth}{!}{%",
      paste0("\\begin{tabular}{",cols,"}"),"\\toprule",h,"\\midrule",rr,
      "\\bottomrule","\\end{tabular}",if(resize) "}","\\end{table}")
  }
  writeLines(c(text,"\\endgroup"),file.path(OUT_DIR,fn),useBytes=TRUE)
}
# S1: original test fitting counts, R2 residual availability.
rows <- NULL
for(sc in scs) {
  z <- C[C$scenario==sc,]; o <- oldfit[oldfit$scenario==sc,]
  stopifnot(all(o$poisson_fit_rate==1),all(o$gp_fit_rate==1))
  rows <- rbind(rows,c(short[sc],nrow(z),int(sum(z$B_total)),int(sum(o$B_total)),
    int(sum(o$B_total)),int(sum(z$B_baseline)),int(sum(z$B_excluded_baseline))))
}
rows <- rbind(rows,c("Total",nrow(C),int(sum(C$B_total)),int(sum(oldfit$B_total)),
  int(sum(oldfit$B_total)),int(sum(C$B_baseline)),int(sum(C$B_excluded_baseline))))
write_table("supp_table_fit_summary.tex",
  "Fitting and residual availability. The first two model-fit columns refer to the original test study (both models passed the recorded fitting checks); all GP refits in the residual study also passed the stricter convergence checks. DPIT availability refers only to the residual study.",
  "tab:supp_fit_summary","lrrrrrr",c("Scenario","Cells","Attempts","Poisson fits","GP fits","DPIT valid","DPIT excl."),rows,FALSE)
# S2: RQR/DPIT null calibration at n=200.
rows <- NULL
for(p in phis) {
  a <- one(S,scenario="correct",n=200,phi_sq=p,Residual="RQR")
  b <- one(S,scenario="correct",n=200,phi_sq=p,Residual="DPIT")
  rows <- rbind(rows,c(fmt(p,2),fmt(a$mean_sd),fmt(a$mean_prop_abs_gt2),fmt(b$mean_sd),fmt(b$mean_prop_abs_gt2),int(b$n_success)))
}
write_table("supp_table_rqr_dpit_n200.tex",
  "Null calibration of RQR and DPIT under correct specification for $n=200$. SD and tail proportions are averages across valid replications (5000 for RQR).",
  "tab:supp_rqr_dpit_n200","rrrrrr",c(phi,"RQR SD",paste("RQR",tail2),"DPIT SD",paste("DPIT",tail2),"DPIT valid $R$"),rows,FALSE)
# S3: pooled covariate groups; total and valid observation counts.
rows <- NULL
for(p in phis) for(r in res) for(g in 1:3) {
  z <- one(X,phi_sq=p,Residual=r,group=paste0("x_",g))
  rows <- rbind(rows,c(fmt(p,2),r,c("Low","Middle","High")[g],int(z$N_total),int(z$N),statrow(z)))
}
write_table("supp_table_pooled_by_x_group.tex",
  "Pooled residual summaries by covariate tertile under correct specification ($n=200$). Groups are assigned once per data set before residuals are stacked. $N_{\\rm total}$ counts assigned observations and $N_{\\rm valid}$ counts finite residuals; all moments and tail proportions use the latter.",
  "tab:supp_pooled_x","rllrrrrrrrr",c(phi,"Residual","$x$ group","$N_{\\rm total}$","$N_{\\rm valid}$","Mean","SD","Skew.","Kurt.",tail2,tail3),rows)
# S4: RQR and AQR by leverage tertiles.
rows <- NULL
for(p in phis) for(g in 1:3) for(r in c("RQR","AQR")) {
  z <- one(H,phi_sq=p,Residual=r,group=paste0("h_tertile_",g))
  rows <- rbind(rows,c(fmt(p,2),c("Low","Middle","High")[g],r,int(z$N),fmt(z$mean_h),statrow(z)))
}
write_table("supp_table_aqr_leverage_calibration.tex",
  "Pooled RQR and AQR calibration by working-leverage tertile under correct specification ($n=200$). $\\bar h$ is the mean working leverage in the group.",
  "tab:supp_aqr_leverage","rllrrrrrrrr",c(phi,"Leverage","Residual","$N$","$\\bar h$","Mean","SD","Skew.","Kurt.",tail2,tail3),rows)
# S5: retained original working leverage summaries; reproduce R1 range rule.
range_fmt <- function(x,d=3L) {
  a <- range(x); if(diff(a)<5e-5) fmt(a[1],d) else paste0(fmt(a[1],d),"--",fmt(a[2],d))
}
rows <- NULL
for(sc in names(sort(scname))) for(n in ns) {
  z <- LEV[LEV$scenario==sc & LEV$n==n,]; stopifnot(nrow(z)==7L)
  rows <- rbind(rows,c(scname[sc],n,range_fmt(z$mean_leverage_mean,4),range_fmt(z$mean_leverage_max),
    range_fmt(z$mean_prop_h_gt_2p_over_n),range_fmt(z$mean_prop_h_gt_3p_over_n)))
}
write_table("supp_table_leverage_summary.tex",
  "Realized working-leverage summaries. Values are shown as ranges over dispersion settings within each scenario and sample size; maximum leverage refers to the average of the within-replication maxima. The original leverage summaries are retained.",
  "tab:supp_leverage_summary","lrrrrr",c("Scenario","$n$","Mean leverage","Mean max leverage","Prop. $h>2p/n$","Prop. $h>3p/n$"),rows,FALSE,TRUE)
# S6: outlier detection and false positives; replicate-level MCSE.
rows <- NULL
for(p in phis) for(r in res) {
  a <- one(D,n=200,phi_sq=p,Residual=r,group="contaminated")
  b <- one(D,n=200,phi_sq=p,Residual=r,group="uncontaminated")
  rows <- rbind(rows,c(fmt(p,2),r,fmt(a$prop_abs_gt2),fmt(b$prop_abs_gt2),fmt(a$prop_abs_gt3),fmt(b$prop_abs_gt3),fmt(a$mcse_mean_rep_tail2),fmt(b$mcse_mean_rep_tail2)))
}
write_table("supp_table_outlier_detection_n200.tex",
  "Detection (Det.) and false-positive (FP) rates under localized response contamination ($n=200$). Rates refer to absolute residual values. MCSEs for the threshold 2 are computed from the variation in replicate-level proportions, not from independent pooled observations.",
  "tab:supp_outlier_detection","rlrrrrrr",c(phi,"Residual","Det. $>2$","FP $>2$","Det. $>3$","FP $>3$","MCSE Det.","MCSE FP"),rows)
# S7: both leverage scenarios; design-defined high and regular groups.
rows <- NULL
for(sc in scs[c(2,4)]) for(n in ns) for(p in phis) for(g in c("design_high","design_regular")) {
  a <- one(L,scenario=sc,n=n,phi_sq=p,group=g,Residual="RQR")
  b <- one(L,scenario=sc,n=n,phi_sq=p,group=g,Residual="AQR")
  rows <- rbind(rows,c(short[sc],n,fmt(p,2),if(g=="design_high") "High" else "Regular",
    fmt(a$mean_h,3),fmt(a$sd,3),fmt(b$sd,3),fmt(a$prop_abs_gt2),fmt(b$prop_abs_gt2),fmt(a$prop_abs_gt3),fmt(b$prop_abs_gt3)))
}
write_table("supp_table_high_leverage_rqr_aqr.tex",
  "Pooled RQR and AQR calibration for design-defined high-leverage and regular observations in both leverage scenarios. $\\bar h$ denotes average working leverage. The paired columns report RQR then AQR; standard-normal targets are 1, 0.0455 and 0.0027.",
  "tab:supp_high_leverage","lrrlrrrrrrr",c("Design","$n$",phi,"Group","$\\bar h$","SD RQR","SD AQR","$>2$ RQR","$>2$ AQR","$>3$ RQR","$>3$ AQR"),rows)
# S8: all 756 test rates and MCSEs; table at phi^2=1.
rows <- NULL; mc <- list(); ti <- c(score="Score",LR="Signed LR",gradient="Gradient")
for(sc in scs) for(n in ns) for(p in phis) {
  z <- one(T,scenario=sc,n=n,phi_sq=p)
  for(t in names(ti)) {
    vals <- character()
    for(a in c("under","over","two")) {
      v <- z[[paste(t,a,sep="_")]]; se <- sqrt(v*(1-v)/z$n_success)
      stopifnot(abs(se-z[[paste(t,a,"mcse",sep="_")]])<1e-10)
      vals <- c(vals,paste0(fmt(v)," (",fmt(se),")"))
      mc[[length(mc)+1L]] <- data.frame(scenario=sc,n=n,phi_sq=p,test=unname(ti[t]),
        alternative=a,R_valid=z$n_success,rejection_rate=v,MCSE=se)
    }
    if(p==1) rows <- rbind(rows,c(short[sc],n,ti[t],vals))
  }
}
write_table("supp_table_test_mcse_phi1.tex",
  "Empirical rejection rates (Monte Carlo standard errors in parentheses) at $\\phi^2=1$, based on 5000 replications per cell. The contamination scenario has a Poisson baseline but a modified response, so its rates are not empirical sizes under a true equidispersion null.",
  "tab:supp_test_mcse","lrlrrr",c("Scenario","$n$","Test","Underdispersion","Overdispersion","Two-sided"),rows)
MC <- do.call(rbind,mc); stopifnot(nrow(MC)==756L)
write.csv(MC,file.path(OUT_DIR,"test_rejection_rates_MCSE_all.csv"),row.names=FALSE)
# S9: primary and endpoint-sensitivity availability.
rows <- NULL
for(sc in scs) for(n in ns) for(p in phis) {
  z <- one(C,scenario=sc,n=n,phi_sq=p)
  if(z$B_excluded_baseline>0) rows <- rbind(rows,c(short[sc],n,fmt(p,2),int(z$B_baseline),int(z$B_excluded_baseline),int(z$B_recovered),int(z$B_endpoint),int(z$B_excluded_endpoint)))
}
Nexcluded <- nrow(rows)
rows <- rbind(rows,c("Total (all 84)","--","--",int(sum(C$B_baseline)),int(sum(C$B_excluded_baseline)),int(sum(C$B_recovered)),int(sum(C$B_endpoint)),int(sum(C$B_excluded_endpoint))))
write_table("supp_table_dpit_exclusions.tex",
  sprintf("DPIT availability in the primary and finite-endpoint sensitivity analyses. Only the %d settings with primary exclusions are displayed; the remaining %d settings have all 5000 replications available in both analyses.",Nexcluded,nrow(C)-Nexcluded),
  "tab:supp_dpit_exclusions","lrrrrrrr",c("Scenario","$n$",phi,"Primary valid","Excluded","Recovered","Endpoint valid","Excluded"),rows)
# S10: matched and endpoint sensitivities remain distinct from primary results.
rows <- NULL
maxabs <- function(d,k) {stopifnot(k %in% names(d),any(is.finite(d[[k]]))); max(abs(d[[k]]),na.rm=TRUE)}
for(i in seq_along(metrics)) {
  m <- metrics[i]; lab <- c("Mean","SD","Skewness","Kurtosis",tail2,tail3)[i]
  v <- c(maxabs(M[M$Residual!="DPIT",],paste0("delta_avg_",m)),
    maxabs(MP[MP$Residual!="DPIT",],paste0("delta_pooled_",m)),
    maxabs(E,paste0("delta_avg_",m)),maxabs(EP,paste0("delta_pooled_",m)))
  rows <- rbind(rows,c(lab,vapply(v,fmt,character(1),k=6)))
}
write_table("supp_table_dpit_sensitivity.tex",
  "Maximum absolute changes in calibration summaries across the 84 settings. The matched analysis compares the other five residuals on all available and DPIT-valid replications; the endpoint analysis compares primary and augmented DPIT results. Global statistics average within-replication summaries, whereas group statistics pool observations (including the global group).",
  "tab:supp_dpit_sensitivity","lrrrr",c("Criterion","Matched global","Matched pooled","Endpoint global","Endpoint pooled"),rows,FALSE)
message("Tables S1--S10 and MCSE CSV generated.")
# ======================================================================
# FIGURES -- all ten vector PDFs; no simulation and no new model fits.
# ======================================================================
rowlabs <- setNames(c("Correct\nspecification","High-leverage /\nextrapolation","Localized response\ncontamination","Comparable-mean\nleverage"),scs)
ord <- c("Anscombe","AQR","DPIT","LAP","Pearson","RQR")
rlab <- setNames(c("Anscombe-type","AQR","DPIT (Yang)","Leverage-adjusted Pearson","Pearson","RQR"),ord)
cols <- setNames(c("#F8766D","#B79F00","#00BA38","#00BFC4","#619CFF","#F564E3"),ord)
shps <- setNames(c(16,15,17,18,6,3),ord)
ltys <- setNames(c("solid","dashed","dotdash","dotted","solid","dashed"),ord)
base_theme <- theme_minimal(base_size=10,base_family="sans") +
  theme(panel.grid.major=element_line(colour="grey89",linewidth=.3),panel.grid.minor=element_blank(),
    panel.spacing=grid::unit(.9,"lines"),strip.text.x=element_text(size=10),
    strip.text.y.right=element_text(angle=0,hjust=0,size=9),strip.background=element_blank(),
    axis.text=element_text(colour="grey25",size=8),axis.title=element_text(size=10),
    legend.position="bottom",legend.title=element_blank(),legend.text=element_text(size=9),
    legend.key.width=grid::unit(1.4,"cm"),plot.title=element_text(size=13,hjust=.5),plot.margin=margin(8,12,8,8))
add_facets <- function(d) {
  d$Scenario <- factor(unname(rowlabs[d$scenario]),levels=unname(rowlabs[scs]))
  d$Sample <- factor(paste0("n = ",d$n),levels=paste0("n = ",ns)); d
}
xscale <- function() scale_x_continuous(breaks=c(.7,1,1.5,2,2.5,3),limits=c(.64,3.06),expand=expansion(mult=0))
prob_label <- function(k) as.expression(bquote(hat(P)(group("|",r,"|") > .(k))))
save_plot <- function(p,fn) {
  ggsave(file.path(OUT_DIR,fn),plot=p,device="pdf",width=10.6,height=6.6,units="in",bg="white",useDingbats=FALSE)
}
# Figures 1--3: unchanged test results; regenerated with consistent styling.
MCp <- add_facets(MC); MCp$test <- factor(MCp$test,levels=c("Gradient","Score","Signed LR"))
for(a in c("under","over","two")) {
  z <- MCp[MCp$alternative==a,]; stopifnot(nrow(z)==252L)
  ttl <- switch(a,under="Empirical rejection rates for underdispersion tests",over="Empirical rejection rates for overdispersion tests",two="Empirical rejection rates for two-sided equidispersion tests")
  fn <- switch(a,under="figure_underdispersion_tests.pdf",over="figure_overdispersion_tests.pdf",two="figure_two_sided_tests.pdf")
  p <- ggplot(z,aes(phi_sq,rejection_rate,colour=test,shape=test,linetype=test,group=test)) +
    geom_hline(yintercept=.05,colour="grey35",linetype="dashed",linewidth=.4) +
    geom_vline(xintercept=1,colour="grey45",linetype="dotted",linewidth=.4) +
    geom_line(linewidth=.65)+geom_point(size=1.75)+facet_grid(Scenario~Sample)+xscale()+
    scale_y_continuous(breaks=seq(0,1,.25),limits=c(0,1),expand=expansion(mult=.035))+
    scale_colour_manual(values=c(Gradient="#F8766D",Score="#00BA38",`Signed LR`="#619CFF"))+
    scale_shape_manual(values=c(Gradient=16,Score=17,`Signed LR`=15))+
    scale_linetype_manual(values=c(Gradient="solid",Score="dashed",`Signed LR`="dotdash"))+
    labs(title=ttl,y="Rejection rate",x=expression(phi^2))+base_theme
  save_plot(p,fn)
}
# Figures 4--5 and S1--S4: means of within-replication metrics.
Sp <- add_facets(S); Sp$Residual <- factor(Sp$Residual,levels=ord)
plot_resid <- function(col,title,ylab,ref,filename) {
  z <- Sp; z$value <- z[[col]]; stopifnot(nrow(z)==504L,all(is.finite(z$value)))
  lim <- range(c(z$value,ref)); pad <- .07*diff(lim)
  p <- ggplot(z,aes(phi_sq,value,colour=Residual,shape=Residual,linetype=Residual,group=Residual))+
    geom_hline(yintercept=ref,colour="grey35",linetype="dashed",linewidth=.4)+
    geom_vline(xintercept=1,colour="grey45",linetype="dotted",linewidth=.4)+
    geom_line(linewidth=.65)+geom_point(size=1.65,stroke=.55)+facet_grid(Scenario~Sample)+xscale()+
    scale_y_continuous(breaks=scales::breaks_pretty(n=4),limits=lim+c(-pad,pad),expand=expansion(mult=0))+
    scale_colour_manual(values=cols,breaks=ord,labels=unname(rlab[ord]))+
    scale_shape_manual(values=shps,breaks=ord,labels=unname(rlab[ord]))+
    scale_linetype_manual(values=ltys,breaks=ord,labels=unname(rlab[ord]))+
    labs(title=title,y=ylab,x=expression(phi^2))+base_theme+
    guides(colour=guide_legend(nrow=2,byrow=TRUE))
  save_plot(p,filename)
}
plot_resid("mean_sd","Average residual standard deviations","Average SD",1,"figure_residual_sd.pdf")
plot_resid("mean_prop_abs_gt2","Proportion of residuals with absolute value greater than 2",prob_label(2),2*pnorm(-2),"figure_residual_tail_gt2.pdf")
plot_resid("mean_mean","Average residual means","Average mean",0,"supp_figure_residual_mean.pdf")
plot_resid("mean_skew","Average residual skewness","Average skewness",0,"supp_figure_residual_skewness.pdf")
plot_resid("mean_kurt","Average residual kurtosis","Average kurtosis",3,"supp_figure_residual_kurtosis.pdf")
plot_resid("mean_prop_abs_gt3","Proportion of residuals with absolute value greater than 3",prob_label(3),2*pnorm(-3),"supp_figure_residual_tail_gt3.pdf")
# Figure S5: high leverage; common y scale across designs for each metric.
z <- L[L$group=="design_high" & L$scenario %in% scs[c(2,4)],]
stopifnot(nrow(z)==84L,all(z$Residual %in% c("RQR","AQR")))
row_order <- c("Extrapolation\nPooled SD","Comparable mean\nPooled SD","Extrapolation\nP(|r| > 2)","Comparable mean\nP(|r| > 2)")
make_high <- function(col,ref,suffix) {
  d <- z; d$value <- d[[col]]; d$ref <- ref
  d$Panel <- paste0(ifelse(d$scenario==scs[2],"Extrapolation","Comparable mean"),"\n",suffix)
  d$Sample <- factor(paste0("n = ",d$n),levels=paste0("n = ",ns)); d
}
hi <- rbind(make_high("sd",1,"Pooled SD"),make_high("prop_abs_gt2",2*pnorm(-2),"P(|r| > 2)"))
hi$Panel <- factor(hi$Panel,levels=row_order); hi$Residual <- factor(hi$Residual,levels=c("RQR","AQR"))
blank <- NULL
for(rr in list(row_order[1:2],row_order[3:4])) {
  d <- hi[hi$Panel %in% rr,]; lim <- range(c(d$value,d$ref)); pad <- .08*diff(lim)
  b <- expand.grid(Panel=rr,Sample=levels(hi$Sample),value=c(max(0,lim[1]-pad),lim[2]+pad),stringsAsFactors=FALSE)
  b$phi_sq <- 1; blank <- rbind(blank,b)
}
blank$Panel <- factor(blank$Panel,levels=row_order); blank$Sample <- factor(blank$Sample,levels=levels(hi$Sample))
refs <- unique(hi[c("Panel","ref")])
p <- ggplot(hi,aes(phi_sq,value,colour=Residual,shape=Residual,linetype=Residual,group=Residual))+
  geom_blank(data=blank,aes(phi_sq,value),inherit.aes=FALSE)+
  geom_hline(data=refs,aes(yintercept=ref),colour="grey35",linetype="dashed",linewidth=.4)+
  geom_vline(xintercept=1,colour="grey45",linetype="dotted",linewidth=.4)+geom_line(linewidth=.8)+geom_point(size=2)+
  facet_grid(Panel~Sample,scales="free_y")+xscale()+scale_y_continuous(breaks=scales::breaks_pretty(n=3),expand=expansion(mult=0))+
  scale_colour_manual(values=c(RQR="#0072B2",AQR="#D55E00"))+scale_shape_manual(values=c(RQR=16,AQR=15))+
  scale_linetype_manual(values=c(RQR="solid",AQR="dashed"))+
  labs(title="RQR and AQR calibration in design-defined high-leverage observations",y=NULL,x=expression(phi^2))+base_theme
save_plot(p,"supp_figure_high_leverage_rqr_aqr.pdf")
writeLines(capture.output(sessionInfo()),file.path(OUT_DIR,"sessionInfo_assets.txt"))
# Output check: exact file names used in the R2 manuscript.
expected_tables <- c("supp_table_fit_summary","supp_table_rqr_dpit_n200","supp_table_pooled_by_x_group","supp_table_aqr_leverage_calibration","supp_table_leverage_summary","supp_table_outlier_detection_n200","supp_table_high_leverage_rqr_aqr","supp_table_test_mcse_phi1","supp_table_dpit_exclusions","supp_table_dpit_sensitivity")
expected_figs <- c("figure_underdispersion_tests","figure_overdispersion_tests","figure_two_sided_tests","figure_residual_sd","figure_residual_tail_gt2","supp_figure_residual_mean","supp_figure_residual_skewness","supp_figure_residual_kurtosis","supp_figure_residual_tail_gt3","supp_figure_high_leverage_rqr_aqr")
paths <- file.path(OUT_DIR,c(paste0(expected_tables,".tex"),paste0(expected_figs,".pdf"),"test_rejection_rates_MCSE_all.csv"))
stopifnot(all(file.exists(paths)),all(file.info(paths)$size>0))
message("Completed: 10 LaTeX tables, 10 vector PDF figures, 756 test/MCSE rows.")
message("Output directory: ",normalizePath(OUT_DIR))
