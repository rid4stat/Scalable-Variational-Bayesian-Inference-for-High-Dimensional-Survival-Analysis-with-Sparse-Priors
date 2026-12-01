## Summarise the third-revision MCMC reruns (means and SDs over data sets)
OUT <- Sys.getenv("REV_OUT", "../out"); SUM <- Sys.getenv("REV_SUM", "../summ"); dir.create(SUM, showWarnings = FALSE)
msd <- function(df, cols) do.call(rbind, lapply(split(df, df$method), function(z) {
  r <- data.frame(method = z$method[1], n = nrow(z))
  for (cc in cols) { r[[paste0(cc, "_m")]] <- mean(z[[cc]], na.rm = TRUE); r[[paste0(cc, "_sd")]] <- sd(z[[cc]], na.rm = TRUE) }; r }))
sel <- pred <- list()
for (d in list.dirs(file.path(OUT, "mcmc_ck"), recursive = FALSE)) {
  tag <- basename(d); r <- lapply(sort(list.files(d, full.names = TRUE)), readRDS); bad <- sapply(r, is.character)
  if (any(bad)) cat(tag, ": ", sum(bad), " failed data sets\n"); r <- r[!bad]
  s <- do.call(rbind, lapply(r, `[[`, "sel")); x <- msd(s, c("TPR","FPR","FDR","FNR","NVARSEL","Time","ESS","accept")); x$cell <- tag; sel[[tag]] <- x
  q <- do.call(rbind, lapply(r, `[[`, "pred")); y <- msd(q, c("Cindex","AUC")); y$cell <- tag; pred[[tag]] <- y
}
write.csv(do.call(rbind, sel), file.path(SUM, "mcmc_sel.csv"), row.names = FALSE)
write.csv(do.call(rbind, pred), file.path(SUM, "mcmc_pred.csv"), row.names = FALSE)
f <- file.path(OUT, "mcmc_diag.rds"); if (file.exists(f)) { r <- readRDS(f); bad <- sapply(r, is.character); if (any(bad)) print(unique(unlist(r[bad])))
  r <- do.call(rbind, r[!bad]); write.csv(r, file.path(SUM, "mcmc_diag_raw.csv"), row.names = FALSE)
  a <- do.call(rbind, lapply(split(r, list(r$method, r$p, r$sc), drop = TRUE), function(z) data.frame(method = z$method[1], p = z$p[1], sc = z$sc[1],
        n = nrow(z), Rhat_med = median(z$Rhat), Rhat_max = max(z$Rhat), frac_rhat_lt_1.1 = mean(z$Rhat < 1.1),
        ESS_med = median(z$ESS_logL), ESSA_med = median(z$ESS_active), accept = mean(z$accept), agree = mean(z$agree))))
  write.csv(a, file.path(SUM, "mcmc_diag.csv"), row.names = FALSE) }
cat("ok\n")
