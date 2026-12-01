## =====================================================================
## make_tables.R  (base R; no dplyr/tidyr dependency)
##
## Builds predictive (AUC, C-index) and selection (TPR/FPR/FDR/FNR/#sel/time)
## summary tables from sim_main.rds, for the full revised method set.
## =====================================================================

d <- readRDS("sim_main.rds")

ord <- c("BayesDH", "VBHorseshoe", "VBSpikeSlab", "MCMC_Horseshoe",
         "MCMC_SpikeSlab", "BayesLasso", "RSF", "GBM", "Lasso",
         "ElasticNet", "Ridge", "SCAD", "MCP", "Cox")
ord <- intersect(ord, unique(d$method))
d$method <- factor(d$method, levels = ord)

## group means and sds over the (method, p, scenario, censor) cells
metrics <- c("Cindex", "AUC", "TPR", "FPR", "FDR", "FNR", "NVARSEL", "Time")
grp <- d[, c("p", "scenario", "censor", "method")]
agg_m <- aggregate(d[, metrics], by = grp, FUN = function(x) mean(x, na.rm = TRUE))
agg_s <- aggregate(d[, metrics], by = grp, FUN = function(x) sd(x,   na.rm = TRUE))
names(agg_m)[-(1:4)] <- paste0(metrics, "_m")
names(agg_s)[-(1:4)] <- paste0(metrics, "_s")
summ <- merge(agg_m, agg_s, by = c("p", "scenario", "censor", "method"))
summ <- summ[order(summ$censor, summ$scenario, summ$p,
                   match(summ$method, ord)), ]
saveRDS(summ, "sim_summary.rds")

fmt <- function(m, s) ifelse(is.nan(m) | is.na(m), "--", sprintf("%.3f (%.3f)", m, s))

## ---- predictive table (AUC & C-index, wide over p) -------------------
predtab <- function(cn) {
  s <- summ[summ$censor == cn, ]
  out <- data.frame()
  for (sc in sort(unique(s$scenario))) for (mth in ord) {
    r100  <- s[s$scenario == sc & s$p == 100  & s$method == mth, ]
    r1000 <- s[s$scenario == sc & s$p == 1000 & s$method == mth, ]
    if (nrow(r100) == 0 && nrow(r1000) == 0) next
    g <- function(r, col) if (nrow(r)) r[[col]] else NA
    out <- rbind(out, data.frame(
      method = mth, scenario = sc,
      AUC_p100   = fmt(g(r100, "AUC_m"),    g(r100, "AUC_s")),
      Cindex_p100= fmt(g(r100, "Cindex_m"), g(r100, "Cindex_s")),
      AUC_p1000  = fmt(g(r1000,"AUC_m"),    g(r1000,"AUC_s")),
      Cindex_p1000=fmt(g(r1000,"Cindex_m"), g(r1000,"Cindex_s"))))
  }
  out
}
## ---- selection table -------------------------------------------------
seltab <- function(pp, cn) {
  s <- summ[summ$p == pp & summ$censor == cn, ]
  out <- data.frame()
  for (sc in sort(unique(s$scenario))) for (mth in ord) {
    r <- s[s$scenario == sc & s$method == mth, ]; if (nrow(r) == 0) next
    out <- rbind(out, data.frame(
      method = mth, scenario = sc,
      TPR = fmt(r$TPR_m, r$TPR_s), FPR = fmt(r$FPR_m, r$FPR_s),
      FDR = fmt(r$FDR_m, r$FDR_s), FNR = fmt(r$FNR_m, r$FNR_s),
      AvgVarSel = fmt(r$NVARSEL_m, r$NVARSEL_s), Time = fmt(r$Time_m, r$Time_s)))
  }
  out
}

for (cn in unique(summ$censor)) {
  tag <- sub("\\.", "", sprintf("c%02d", as.integer(round(cn * 100))))
  write.csv(predtab(cn), sprintf("tab_pred_%s.csv", tag), row.names = FALSE)
  for (pp in sort(unique(summ$p)))
    write.csv(seltab(pp, cn), sprintf("tab_sel_p%d_%s.csv", pp, tag), row.names = FALSE)
}

## ---- console headline summaries --------------------------------------
hl <- function(dd) {
  a <- aggregate(cbind(Cindex, AUC, TPR, FDR, NVARSEL) ~ method, data = dd,
                 FUN = function(x) round(mean(x, na.rm = TRUE), 3), na.action = na.pass)
  a[order(match(a$method, ord)), ]
}
cat("=== BayesDH headline (mean across cells, by p x censor) ===\n")
bd <- d[d$method == "BayesDH", ]
print(aggregate(cbind(Cindex, AUC, TPR, FDR, NVARSEL) ~ p + censor, data = bd,
                FUN = function(x) round(mean(x, na.rm = TRUE), 3)), row.names = FALSE)
for (pp in sort(unique(d$p))) {
  cat(sprintf("\n=== p=%d, censor=0.1 (all methods, scenarios averaged) ===\n", pp))
  print(hl(d[d$p == pp & d$censor == 0.1, ]), row.names = FALSE)
}

## ---- Monte-Carlo standard error of key metrics (per method x p) ------
## MCSE = sd / sqrt(R), R = independent data sets per design cell. The sd is
## computed WITHIN each (p, scenario, censor) cell (so different conditions
## are not mixed) and then averaged over scenario x censor for the headline.
## Small MCSE relative to the between-method differences means R is enough.
cellR <- aggregate(rep ~ p + scenario + censor + method, data = d, FUN = length)
if (max(cellR$rep, na.rm = TRUE) < 2) {
  cat("\n(Monte-Carlo SE table skipped: only one data set per cell here --",
      "run the full study, which uses many, to get MCSE.)\n")
} else {
  mcse_tab <- function(metric) {
    cell <- aggregate(d[[metric]],
                      list(p = d$p, scenario = d$scenario, censor = d$censor, method = d$method),
                      function(x) { x <- x[!is.na(x)]; R <- length(x)
                        c(sd = if (R > 1) sd(x) else NA_real_,
                          mcse = if (R > 1) sd(x) / sqrt(R) else NA_real_, R = R) })
    cell <- data.frame(cell[, 1:4], sd = cell$x[, "sd"],
                       mcse = cell$x[, "mcse"], R = cell$x[, "R"])
    mn <- aggregate(d[[metric]], list(p = d$p, method = d$method),
                    function(x) mean(x, na.rm = TRUE))
    ag <- aggregate(cbind(sd, mcse, R) ~ p + method, data = cell,
                    FUN = function(x) mean(x, na.rm = TRUE), na.action = na.pass)
    out <- merge(setNames(mn, c("p", "method", "mean")), ag, by = c("p", "method"))
    data.frame(p = out$p, method = out$method, metric = metric,
               mean = round(out$mean, 3), sd = round(out$sd, 3),
               MCSE = round(out$mcse, 4), R = round(out$R), stringsAsFactors = FALSE)
  }
  mcse_all <- do.call(rbind, lapply(c("Cindex", "AUC", "TPR", "FDR"), mcse_tab))
  mcse_all <- mcse_all[order(mcse_all$metric, mcse_all$p, match(mcse_all$method, ord)), ]
  write.csv(mcse_all, "mcse_summary.csv", row.names = FALSE)
  for (mt in c("Cindex", "FDR")) {
    cat(sprintf("\n=== %s: mean / within-cell sd / Monte-Carlo SE (per method x p) ===\n", mt))
    print(mcse_all[mcse_all$metric == mt, c("p", "method", "mean", "sd", "MCSE", "R")],
          row.names = FALSE)
  }
}
cat("\nmake_tables.R done.\n")
