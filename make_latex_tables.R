## =====================================================================
## make_latex_tables.R  (base R; no dplyr dependency)
##
## Emits LaTeX table bodies (tblN.tex) for predictive and selection
## results plus the DLBCL real-data table, for the revised method set.
## BayesDH rows are bolded.
## =====================================================================

d <- readRDS("sim_main.rds")
ord <- c("BayesDH", "VBHorseshoe", "VBSpikeSlab", "MCMC_Horseshoe",
         "MCMC_SpikeSlab", "BayesLasso", "RSF", "GBM", "Lasso",
         "ElasticNet", "Ridge", "SCAD", "MCP", "Cox")
ord <- intersect(ord, unique(d$method))

metrics <- c("Cindex", "AUC", "TPR", "FPR", "FDR", "FNR", "NVARSEL", "Time")
grp <- d[, c("p", "scenario", "censor", "method")]
m <- aggregate(d[, metrics], by = grp, FUN = function(x) mean(x, na.rm = TRUE))
sdv <- aggregate(d[, metrics], by = grp, FUN = function(x) sd(x, na.rm = TRUE))
names(m)[-(1:4)] <- paste0(metrics, "_m"); names(sdv)[-(1:4)] <- paste0(metrics, "_s")
s <- merge(m, sdv, by = c("p", "scenario", "censor", "method"))

f <- function(m, sd) ifelse(is.nan(m) | is.na(m), "--", sprintf("%.3f (%.3f)", m, sd))
B <- function(x, b) ifelse(b, paste0("\\textbf{", x, "}"), x)
esc <- function(x) gsub("_", "\\\\_", x)   # LaTeX-safe method names (MCMC_Horseshoe)
pick <- function(sub, cn, sc, pp, mth)
  sub[sub$censor == cn & sub$scenario == sc & sub$p == pp & sub$method == mth, ]

predrows <- function(cn) {
  o <- c()
  for (sc in sort(unique(s$scenario))) {
    if (sc != min(s$scenario)) o <- c(o, "\\midrule")
    for (mth in ord) {
      r1 <- pick(s, cn, sc, 100, mth); r2 <- pick(s, cn, sc, 1000, mth)
      if (nrow(r1) == 0 && nrow(r2) == 0) next
      b <- mth == "BayesDH"
      g <- function(r, col) if (nrow(r)) r[[col]] else NA
      o <- c(o, sprintf("    %s & %s & %s & %s & %s & %s \\\\",
        B(esc(mth), b), B(sc, b),
        B(f(g(r1, "AUC_m"), g(r1, "AUC_s")), b), B(f(g(r1, "Cindex_m"), g(r1, "Cindex_s")), b),
        B(f(g(r2, "AUC_m"), g(r2, "AUC_s")), b), B(f(g(r2, "Cindex_m"), g(r2, "Cindex_s")), b)))
    }
  }
  paste(o, collapse = "\n")
}
selrows <- function(pp, cn) {
  o <- c()
  for (sc in sort(unique(s$scenario))) {
    if (sc != min(s$scenario)) o <- c(o, "\\midrule")
    for (mth in ord) {
      r <- pick(s, cn, sc, pp, mth); if (nrow(r) == 0) next
      b <- mth == "BayesDH"
      o <- c(o, sprintf("    %s & %s & %s & %s & %s & %s & %s & %s \\\\",
        B(esc(mth), b), B(sc, b),
        B(f(r$TPR_m, r$TPR_s), b), B(f(r$FPR_m, r$FPR_s), b),
        B(f(r$FDR_m, r$FDR_s), b), B(f(r$FNR_m, r$FNR_s), b),
        B(f(r$NVARSEL_m, r$NVARSEL_s), b), B(f(r$Time_m, r$Time_s), b)))
    }
  }
  paste(o, collapse = "\n")
}

cens <- sort(unique(s$censor)); ps <- sort(unique(s$p))
writeLines(predrows(cens[1]), "tbl1.tex")
if (length(cens) > 1) writeLines(predrows(cens[2]), "tbl2.tex")
idx <- 3
for (cn in cens) for (pp in ps) { writeLines(selrows(pp, cn), sprintf("tbl%d.tex", idx)); idx <- idx + 1 }

## ---- DLBCL real-data table (from tab_dlbcl.csv or legacy k1000) -------
dl_file <- if (file.exists("tab_dlbcl.csv")) "tab_dlbcl.csv" else
           if (file.exists("tab_dlbcl_k1000.csv")) "tab_dlbcl_k1000.csv" else NA
if (!is.na(dl_file)) {
  dl <- read.csv(dl_file, check.names = FALSE)
  dl <- dl[match(intersect(ord, dl$method), dl$method), ]
  dlr <- apply(dl, 1, function(r) {
    b <- trimws(r["method"]) == "BayesDH"
    sprintf("    %s & %s & %s & %s & %s \\\\",
      B(esc(trimws(r["method"])), b), B(trimws(r["Cindex"]), b),
      B(trimws(r["AUC"]), b), B(trimws(r["AvgVarSel"]), b), B(trimws(r["Time"]), b))
  })
  writeLines(paste(dlr, collapse = "\n"), sprintf("tbl%d.tex", idx))
}
cat("make_latex_tables.R done.\n")
