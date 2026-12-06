# Run before FULL. Put debug_fit_101408.rds in this directory or R2_debug_101408/.
source('R2_common.R')
f <- c('debug_fit_101408.rds','R2_debug_101408/debug_fit_101408.rds')
f <- f[file.exists(f)][1]
if(is.na(f)) stop('Copy debug_fit_101408.rds to this folder first.')
z <- readRDS(f)
stopifnot(z$seed==101408L,nrow(z$data)==50L)
# Restore fitted model in the current environment, without regenerating data.
mu <- as.numeric(fitted(z$fit)); ds <- as.numeric(sigma(z$fit))
stopifnot(abs(mu[30]-1.16802732885062)<1e-7,abs(ds-.556358439605574)<1e-7)
r <- compute_dpit_genpois(z$fit,z$data,'y')
print(r$audit); print(summary(r$value))
stopifnot(isTRUE(r$ok),all(is.finite(r$value)),length(r$value)==50L,
          r$audit[['n_mass_accepted']]==1,r$audit[['n_mass_rejected']]==0,
          abs(r$audit[['mass_error_max']]-9.21630648331728e-6)<1e-8)
write_csv(as.data.frame(as.list(c(r$audit,dpit_ok=as.integer(r$ok)))), 'DPIT_verify_101408_v2.csv')
write_csv(data.frame(obs_id=seq_along(r$value),DPIT=r$value),'DPIT_residuals_101408_v2.csv')
cat('PASS: all 50 DPIT values finite; one package-verified mass exception recorded.\n')
