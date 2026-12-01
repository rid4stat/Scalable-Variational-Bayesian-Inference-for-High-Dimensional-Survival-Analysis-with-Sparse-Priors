## Summarise the DLBCL rerun of the variational family
D <- Sys.getenv("REAL_DIR", "../out/real"); SUM <- Sys.getenv("REV_SUM", "../summ")
cv <- readRDS(file.path(D, "real_scr_rows.rds")); st <- readRDS(file.path(D, "real_stability.rds"))
pr <- do.call(rbind, lapply(split(cv, cv$method), function(z) data.frame(method = z$method[1],
  C_m = mean(z$Cindex, na.rm = TRUE), C_sd = sd(z$Cindex, na.rm = TRUE),
  A_m = mean(z$AUC, na.rm = TRUE), A_sd = sd(z$AUC, na.rm = TRUE), Time = mean(z$Time))))
sm <- st$summary[, c("method", "AvgNsel", "NStable", "Stability")]
out <- merge(pr, sm, by = "method")
top <- do.call(rbind, lapply(names(st$freq), function(m) { f <- sort(st$freq[[m]], decreasing = TRUE)
  data.frame(method = m, top_gene = names(f)[1], top_freq = f[1], n_ge_0.2 = sum(f >= 0.2)) }))
out <- merge(out, top, by = "method"); print(out)
write.csv(out, file.path(SUM, "dlbcl.csv"), row.names = FALSE)
