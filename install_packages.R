## =====================================================================
## install_packages.R  --  install the OPTIONAL comparator packages into
## your personal R library on the LSHTM HPC login node (which has
## internet access; compute nodes may not).
##
## The BayesDH pipeline RUNS WITHOUT ANY OF THESE: survival and MASS ship
## with R, and they are enough for Cox, all VB methods, and the built-in
## MCMC spike-slab / horseshoe / Bayesian-Lasso samplers. Each package
## below simply switches on an extra comparator:
##   glmnet          -> Lasso, Ridge, ElasticNet
##   ncvreg          -> SCAD, MCP
##   gbm             -> GBM
##   ranger          -> RSF (random survival forest)
## Anything that fails to install is skipped; the pipeline still runs and
## just omits that comparator.
##
## Run on the LOGIN NODE:
##   module load gnu9/9.4.0 && module load R/4.1.2
##   export R_LIBS_USER=$HOME/R/bayesdh-lib && mkdir -p $R_LIBS_USER
##   Rscript hpc/install_packages.R
## =====================================================================

lib <- Sys.getenv("R_LIBS_USER", unset = file.path(Sys.getenv("HOME"), "R", "bayesdh-lib"))
dir.create(lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(lib, .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"))

want <- c("glmnet", "ncvreg", "gbm", "ranger")

## Heavy, optional Bayesian back-ends. OFF by default: the built-in MCMC
## samplers are used automatically when these are absent. To try them,
## set BAYESDH_INSTALL_STAN=1 in the environment before running.
if (nzchar(Sys.getenv("BAYESDH_INSTALL_STAN")))
  want <- c(want, "BhGLM", "rstanarm")

cat("Target library:", lib, "\n")
cat("R version:", R.version.string, "\n\n")

installed <- rownames(installed.packages(lib.loc = lib))
for (pkg in want) {
  if (pkg %in% installed) { cat(sprintf("[ok]   %s already installed\n", pkg)); next }
  cat(sprintf("[install] %s ...\n", pkg))
  ok <- tryCatch({ install.packages(pkg, lib = lib, dependencies = TRUE); TRUE },
                 error = function(e) { cat("   FAILED:", conditionMessage(e), "\n"); FALSE },
                 warning = function(w) { cat("   note:", conditionMessage(w), "\n"); TRUE })
  if (ok && requireNamespace(pkg, lib.loc = lib, quietly = TRUE))
    cat(sprintf("   -> %s OK\n", pkg))
  else
    cat(sprintf("   -> %s NOT available (comparator will be skipped)\n", pkg))
}

cat("\nSummary (library:", lib, "):\n")
final <- rownames(installed.packages(lib.loc = lib))
for (pkg in c("survival", "MASS", want))
  cat(sprintf("  %-16s %s\n", pkg,
      if (requireNamespace(pkg, quietly = TRUE)) "available" else "MISSING (skipped at run time)"))
cat("\nDone. You can now submit the job scripts.\n")
