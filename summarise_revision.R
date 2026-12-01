## Summarise revision outputs into CSV files (mean and SD over data sets)
OUT <- Sys.getenv("REV_OUT", "../out"); SUM <- Sys.getenv("REV_SUM", "../summ")
dir.create(SUM, showWarnings = FALSE)
msd <- function(df, by, cols) {
  do.call(rbind, lapply(split(df, df[[by]]), function(z) {
    r <- data.frame(method = z[[by]][1], n = nrow(z))
    for (cc in cols) { r[[paste0(cc, "_m")]] <- mean(z[[cc]], na.rm = TRUE); r[[paste0(cc, "_sd")]] <- sd(z[[cc]], na.rm = TRUE) }
    r }))
}
main <- list(); rk <- list(); pr <- list(); cv <- list(); cens <- list()
for (f in list.files(OUT, "^rev_strong_.*\\.rds$", full.names = TRUE)) {
  tag <- sub("rev_strong_(.*)\\.rds", "\\1", basename(f)); r <- readRDS(f); ok <- !sapply(r, is.character)
  if (any(!ok)) cat("FAILED in", tag, ":", unique(unlist(r[!ok])), "\n"); r <- r[ok]
  sel <- do.call(rbind, lapply(r, `[[`, "sel")); names(sel)[names(sel) == "Time.elapsed"] <- "Time"
  s <- msd(sel, "method", c("TPR","FPR","FDR","FNR","NVARSEL","Time")); s$cell <- tag; main[[tag]] <- s
  k <- do.call(rbind, lapply(r, `[[`, "rank")); k <- msd(k, "method", c("AP","FDR_TPR90","FDR_TPR100","TPR_at_s")); k$cell <- tag; rk[[tag]] <- k
  q <- do.call(rbind, lapply(r, `[[`, "pred")); q <- msd(q, "method", c("Cindex","AUC")); q$cell <- tag; pr[[tag]] <- q
  v <- do.call(rbind, lapply(r, `[[`, "conv")); v$Etheta[is.na(v$Etheta)] <- -1
  v <- msd(v, "method", c("iters","mono","Time","tau2")); v$minmono <- NA; v$cell <- tag; cv[[tag]] <- v
  allmono <- do.call(rbind, lapply(r, `[[`, "conv"))
  cens[[tag]] <- data.frame(cell = tag, cens_m = mean(sapply(r, `[[`, "cens")), cens_sd = sd(sapply(r, `[[`, "cens")),
     frac_mono_all = mean(allmono$mono), min_mono = min(allmono$mono), max_iter_hit = mean(allmono$iters >= 300), n = length(r))
}
write.csv(do.call(rbind, main), file.path(SUM, "sel.csv"), row.names = FALSE)
write.csv(do.call(rbind, rk), file.path(SUM, "rank.csv"), row.names = FALSE)
write.csv(do.call(rbind, pr), file.path(SUM, "pred.csv"), row.names = FALSE)
write.csv(do.call(rbind, cv), file.path(SUM, "conv.csv"), row.names = FALSE)
write.csv(do.call(rbind, cens), file.path(SUM, "cens.csv"), row.names = FALSE)
## sensitivity
f <- file.path(OUT, "rev_sens.rds"); if (file.exists(f)) { r <- readRDS(f); r <- do.call(rbind, r[!sapply(r, is.character)])
  a <- aggregate(cbind(TPR, FDR, NV, ELBO) ~ study + p + method + value, data = transform(r, value = ifelse(is.na(value), -1, value)), FUN = mean)
  s <- aggregate(cbind(TPR, FDR) ~ study + p + method + value, data = transform(r, value = ifelse(is.na(value), -1, value)), FUN = sd)
  names(s)[5:6] <- c("TPR_sd", "FDR_sd"); a <- merge(a, s)
  ## data-driven ELBO choice of tau per data set
  tt <- r[r$study == "tau", ]; best <- do.call(rbind, lapply(split(tt, list(tt$p, tt$method, tt$dd), drop = TRUE), function(z) z[which.max(z$ELBO), ]))
  write.csv(a, file.path(SUM, "sens.csv"), row.names = FALSE); write.csv(best, file.path(SUM, "sens_elbo_best.csv"), row.names = FALSE) }
f <- file.path(OUT, "rev_mcmc_budget.rds"); if (file.exists(f)) { r <- readRDS(f); bad <- sapply(r, is.character); if (any(bad)) print(unique(unlist(r[bad])))
  r <- do.call(rbind, r[!bad])
  ff <- file.path(OUT, "rev_mcmc_budget_fix.rds")    # reruns of jobs that failed before the ESS guard
  if (file.exists(ff)) { fx <- readRDS(ff); fx <- do.call(rbind, fx[!sapply(fx, is.character)])
    r <- rbind(r[!(paste(r$dd, r$type, r$budget) %in% paste(fx$dd, fx$type, fx$budget)), ], fx) }
  cat("mcmc rows:", nrow(r), "\n"); a <- aggregate(cbind(time_per_chain, Rhat_logL, ESS_logL, ESS_active_median, TPR, FDR, NV) ~ type + budget, r, mean)
  s <- aggregate(cbind(TPR, FDR, Rhat_logL) ~ type + budget, r, sd); names(s)[3:5] <- paste0(names(s)[3:5], "_sd")
  write.csv(merge(a, s), file.path(SUM, "mcmc.csv"), row.names = FALSE); write.csv(r, file.path(SUM, "mcmc_raw.csv"), row.names = FALSE) }
f <- file.path(OUT, "rev_weak.rds"); if (file.exists(f)) { r <- readRDS(f); bad <- sapply(r, is.character); if (any(bad)) print(unique(unlist(r[bad])))
  r <- do.call(rbind, r[!bad]); write.csv(msd(r, "method", c("TPR","FDR","FPR","NVARSEL","Cindex","AUC","Time","cens")), file.path(SUM, "weak.csv"), row.names = FALSE)
  cat("weak n datasets:", length(unique(r$dataset)), " cens", mean(r$cens), "\n") }
f <- file.path(OUT, "rev_timing.rds"); if (file.exists(f)) { r <- readRDS(f); bad <- sapply(r, is.character); if (any(bad)) print(unique(unlist(r[bad])))
  r <- do.call(rbind, r[!bad]); r$cell <- paste0("p", r$p, "_sc", r$sc)
  a <- do.call(rbind, lapply(split(r, r$cell), function(z) { m <- msd(z, "method", "Time"); m$cell <- z$cell[1]; m }))
  write.csv(a, file.path(SUM, "timing.csv"), row.names = FALSE) }
cat("summarised\n")
## weak-signal threshold-free summaries (VB family + penalised paths)
f <- file.path(OUT, "rev_weak_p100_sc1_cr0.1.rds"); if (file.exists(f)) { r <- readRDS(f); r <- r[!sapply(r, is.character)]
  k <- do.call(rbind, lapply(r, `[[`, "rank")); k <- msd(k, "method", c("AP","FDR_TPR90","FDR_TPR100","TPR_at_s"))
  write.csv(k, file.path(SUM, "rank_weak.csv"), row.names = FALSE) }
