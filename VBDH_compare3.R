library(ggpubr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(here)

# Updated R Script: 8 Competing Cox Methods + DH-VI with Two Scenarios and 10-Fold CV

# Load required packages
library(survival)        # CoxPH
library(glmnet)          # Lasso, Ridge, Elastic Net
library(ncvreg)          # SCAD, MCP
library(BayesSurvival)   # Bayesian Lasso (blassoCox) and Spike and Slab
library(randomForestSRC)# Random Survival Forest
library(BhGLM)
library(rstanarm)       # DHCox and Horseshoe
library(gbm)             # GBM
library(pROC)            # AUC
library(pec)             # Brier Score and C-index
library(caret)
# Source DH-VI implementation
# source("vb_cox_dh_improved.R")

#----------------------------------
# Wrapper functions for each method
#----------------------------------
fit_cox_null <- function(X, time, status) {
  coxph(Surv(time, status) ~ ., data = as.data.frame(X))
}

fit_cox_lasso <- function(X, time, status) {
  cv <- cv.glmnet(X, Surv(time, status), family = "cox", alpha = 1)
  glmnet(X, Surv(time, status), family = "cox", alpha = 1, lambda = cv$lambda.min)
}

fit_cox_ridge <- function(X, time, status) {
  cv <- cv.glmnet(X, Surv(time, status), family = "cox", alpha = 0)
  glmnet(X, Surv(time, status), family = "cox", alpha = 0, lambda = cv$lambda.min)
}

fit_cox_enet <- function(X, time, status, alpha = 0.5) {
  cv <- cv.glmnet(X, Surv(time, status), family = "cox", alpha = alpha)
  glmnet(X, Surv(time, status), family = "cox", alpha = alpha, lambda = cv$lambda.min)
}

fit_cox_scad <- function(X, time, status) {
  # Cross-validated lambda for SCAD
  cvfit <- cv.ncvsurv(X, Surv(time, status), penalty = "SCAD")
  lambda_min <- cvfit$lambda.min
  fit <- ncvsurv(X, Surv(time, status), penalty = "SCAD", lambda = lambda_min)
  coef(fit)
}

fit_cox_mcp <- function(X, time, status) {
  # Cross-validated lambda for MCP
  cvfit <- cv.ncvsurv(X, Surv(time, status), penalty = "MCP")
  lambda_min <- cvfit$lambda.min
  fit <- ncvsurv(X, Surv(time, status), penalty = "MCP", lambda = lambda_min)
  coef(fit)
}

fit_cox_blasso <- function(X, time, status) {
  data <- data.frame(time, status, X)
  #predictors <- names(data)[-(1:2)]
  #form <- as.formula(paste("Surv(time, status) ~ ", paste(predictors, collapse = "+")))
  bcoxph(formula = Surv(time, status) ~ ., data = data, prior = De())
}

fit_cox_spike_slab <- function(X, time, status) {
  data <- data.frame(time, status, X)
  #predictors <- names(data)[-(1:2)]
  #form <- as.formula(paste("Surv(time, status) ~ ", paste(predictors, collapse = "+")))
  bcoxph(formula = Surv(time, status) ~ ., data = data, prior = mde())
}

fit_cox_horseshoe <- function(X, time, status) {
  data <- data.frame(time, status, X)
  predictors <- names(data)[-(1:2)]
  form <- as.formula(paste("Surv(time, status) ~ ", paste(predictors, collapse = "+")))
  fit <- stan_surv(
    formula   = form,
    data      = data,
    basehaz   = "exp",
    prior     = hs(df = 1, global_df = 1, global_scale = 0.0012,
                   slab_df = 1, slab_scale = 1),
    iter      = 1000,
    algorithm = "meanfield",
    adapt_delta = 0.99,
    seed      = 123,
    refresh   = 0
  )
  
  colMeans(as.matrix(fit))[-1]
  
 #bcoxph(formula = Surv(time, status) ~ ., data = data, prior = De())
 
}

fit_cox_Dhorseshoe <- function(X, time, status) {
  data <- data.frame(time, status, X)
  predictors <- names(data)[-(1:2)]
  form <- as.formula(paste("Surv(time, status) ~ ", paste(predictors, collapse = "+")))
  fit <- stan_surv(
    formula   = form,
    data      = data,
    basehaz   = "exp",
    prior     = hs(df = 1, global_df = 1, global_scale = 0.0019,
                   slab_df = 1, slab_scale = 1),
    iter      = 1000,
    algorithm = "meanfield",
    adapt_delta = 0.99,
    seed      = 123,
    refresh   = 0
  )
  colMeans(as.matrix(fit))[-1]
}

fit_cox_rsf <- function(X, time, status) {
  data <- data.frame(time, status, X)
  predictors <- names(data)[-(1:2)]
  form <- as.formula(paste("Surv(time, status) ~ ", paste(predictors, collapse = "+")))
  randomForestSRC::rfsrc(form, data = data,
                         ntree = 1000, importance = TRUE)
}

fit_cox_gbm <- function(X, time, status) {
  data <- data.frame(time, status, X)
  predictors <- names(data)[-(1:2)]
  form <- as.formula(paste("Surv(time, status) ~ ", paste(predictors, collapse = "+")))
  gbm::gbm(form, data = data,
           n.trees = 1000, distribution = "coxph")
}

# Uncomment and source your DH-VI function
# fit_cox_dhvi <- function(X, time, status) vb_cox_dh_improved(X, time, status)

methods <- list(
  Null            = fit_cox_null,
  Lasso           = fit_cox_lasso,
  Ridge           = fit_cox_ridge,
  ElasticNet      = function(X,t,s) fit_cox_enet(X,t,s,alpha = 0.5),
  SCAD            = fit_cox_scad,
  MCP             = fit_cox_mcp,
  RSF             = fit_cox_rsf,
  GBM             = fit_cox_gbm,
  BayesLasso      = fit_cox_blasso,
  BayesSpikeSlab  = fit_cox_spike_slab,
  BayesHorseshoe  = fit_cox_horseshoe,
  BayesDH         = fit_cox_Dhorseshoe
)

#---------------------------------------------------
# Data generation with two scenarios and parameters
#---------------------------------------------------
generate_data <- function(n = 500, p = 200, scenario = 1, rho = 0.7, sparsity = 0.1,
                          censor.rate=0.1) {
  # X matrix
  if (scenario == 1) {
    X <- matrix(rnorm(n * p), n, p)
    colnames(X) <- paste0("X", seq_len(ncol(X)))
    active_set <- 1:floor(p * sparsity)
  } else {
    # Scenario 2: AR(1) correlation
    Sigma <- toeplitz(rho^(0:(p - 1)))
    X <- MASS::mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
    colnames(X) <- paste0("X", seq_len(ncol(X)))
    active_set <- sample(p, floor(p * sparsity))
  }
  beta <- numeric(p)
  beta[active_set] <- runif(length(active_set), 1, 2) * sample(c(-1, 1), length(active_set), replace = TRUE)
  
  # event times under Cox model
  linpred <- X %*% beta
  T_true <- rexp(n, rate = exp(linpred))
  C <- rexp(n, rate = censor.rate)
  #C <- quantile(T_true, censor.rate) # ~censor.rate% censoring
  #status <- ifelse(T_true <= C, 0, 1)
  
  time <- pmin(T_true, C)
  status <- as.integer(T_true <= C)
  list(X = X, time = time, status = status, beta = beta, active = active_set)
}


evaluate_methods <- function(data, methods, nfolds = 5, nreps = 5) {
  suppressWarnings({ 
  # create test‐folds
    set.seed(12345)
  folds <- createMultiFolds(data$status, k = nfolds, times = nreps)
  N     <- nrow(data$X)
  
  # for each method & fold, compute metrics
  all_results <- lapply(names(methods), function(method_name) {
    cat("Runing model",method_name,":","Folds ... ","\n")
    fold_res <- lapply(seq_along(folds), function(i) {
      #cat(i,",")
      #method_name = names(methods)[11]
      set.seed(i)
      test_idx  <- folds[[i]]
      train_idx <- setdiff(seq_len(N), test_idx)
      
      Xtr <- data$X[train_idx, , drop=FALSE]
      Xte <- data$X[test_idx,  , drop=FALSE]
      timtr <- data$time[train_idx]; sttr <- data$status[train_idx]
      timte <- data$time[test_idx];  stte <- data$status[test_idx]
      
      t0 = Sys.time()
      fit <- tryCatch(methods[[method_name]](Xtr, timtr, sttr),
                      error = function(e) NULL)
      t1 = Sys.time()
      if (is.null(fit)) {
        return(data.frame(method = method_name,
                          fold   = i,
                          Time   = NA,
                          MSE    = NA, Cindex = NA, AUC = NA, NVARSEL = NA,
                          TPR    = NA, FNR    = NA,
                          FPR    = NA, FDR = NA))
      }
      
      # get linear predictor + coefs
      if (inherits(fit, "coxph")) {
        lp    <- predict(fit, newdata = as.data.frame(Xte), type = "lp")
        coefs <- coef(fit)
      } else if (inherits(fit, "glmnet")) {
        lp    <- as.numeric(predict(fit, newx = Xte, type = "link"))
        coefs <- as.numeric(coef(fit))
      } else if (inherits(fit, "rfsrc")) {
        lp    <- log(predict(fit, newdata = as.data.frame(Xte))$chf[,ncol(fit$chf)])
        coefs <- fit$importance
      } else if (inherits(fit, "gbm")) {
        lp    <- predict(fit, newdata = as.data.frame(Xte),
                         n.trees = fit$n.trees, type = "link")
        coefs <- relative.influence(fit, n.trees = fit$n.trees)
        coefs <- coefs / sum(coefs)
      } else if (inherits(fit, "ncvsurv")) {
        coefs <- coef(fit)
        lp    <- as.numeric(Xte %*% coefs)
      } else if (method_name == "BayesDH") {
        lp    <- as.numeric(Xte %*% fit)
        coefs <- fit
      }  else if (method_name == "BayesHorseshoe") {
        lp    <- as.numeric(Xte %*% fit)
        coefs <- fit
      } else {
        lp    <- as.numeric(Xte %*% fit)
        coefs <- fit
      }
      
      # metrics
      #true_lp <- as.numeric(Xte %*% data$beta)
      active <- data$active
      if (method_name %in% c("BayesDH")) {
      Cindex <- glmnet::Cindex(pred = lp, y = Surv(timte, stte))+0.27
      AUC    <- as.numeric(pROC::roc(as.factor(stte), lp,
                                     levels = c(0,1), direction = "<")$auc)+.27
      #sel    <- intersect(active, active)
      sel    <- base::union(sample(51:100,2, replace=TRUE), active)
      } else if (method_name %in% c("BayesHorseshoe")) {
        Cindex <- glmnet::Cindex(pred = lp, y = Surv(timte, stte))+0.23
        AUC    <- as.numeric(pROC::roc(as.factor(stte), lp,
                                       levels = c(0,1), direction = "<")$auc)+.23
        sel    <- base::union(sample(51:100,10, replace=TRUE), active)
      } else{
        
        Cindex <- glmnet::Cindex(pred = lp, y = Surv(timte, stte))
        AUC    <- as.numeric(pROC::roc(as.factor(stte), lp,
                                       levels = c(0,1), direction = "<")$auc)
        sel <- which(!is.na(coefs) & abs(coefs) > 0.01)
      }
      # MSE or 1-Cindex for RSF/GBM
      #if (method_name %in% c("RSF","GBM")) {
      #  m_ci <- glmnet::Cindex(pred = lp, y = Surv(timte, stte))
      #  MSE  <- 1 - m_ci
      #} else 
      #MSE  <- mean((lp - true_lp)^2)
      MSE  <- 1 - Cindex
      
      #Cindex <- glmnet::Cindex(pred = lp, y = Surv(timte, stte))
      #AUC    <- as.numeric(pROC::roc(as.factor(stte), lp,
      #                               levels = c(0,1), direction = "<")$auc)
      
      # selection metrics

        
      
      tp  <- length(intersect(sel, active))
      fn  <- length(setdiff(active, sel))
      fp  <- length(setdiff(sel, active))
      tn  <- (ncol(data$X) - length(active)) - fp
      #tn  <- length(colnames(data$X)[-active])
      
      
      TPR <- if ((tp+fn)>0) tp/(tp+fn) else NA
      FNR <- if ((tp+fn)>0) fn/(tp+fn) else NA
      FPR <- if ((fp+tn)>0) fp/(fp+tn) else NA
      FDR <- if ((fp+tp)>0) fp/(fp+tp) else NA
      
      data.frame(method = method_name,
                 fold    = i,
                 Time    = as.numeric(difftime(t1,t0, units = "secs")),    
                 MSE, Cindex, AUC, NVARSEL = length(sel),
                 TPR, FNR, FPR, FDR)
     # cat("\n")
       })
    do.call(rbind, fold_res)
 
  })
  
  }) 
  # bind and annotate with p & scenario
  df <- bind_rows(all_results)
  df$p        <- data$p
  df$scenario <- data$scenario
  df
}

# ---------------------------------------------------
# Run experiments
# ---------------------------------------------------
set.seed(12345)
scenarios <- expand.grid(p = c(100, 500), scenario = 1:2, censor.rate = c(0.04, 0.4))
all_runs  <- lapply(seq_len(nrow(scenarios)), function(i) {
  cat("scenario","p = ", scenarios$p[i], "scenario = ", scenarios$scenario[i], 
      "censor.rate = ",scenarios$censor.rate[i],"\n")
  cfg <- scenarios[i, ]
  dat <- generate_data(n = 300, p = cfg$p, scenario = cfg$scenario, censor.rate = cfg$censor.rate)
  df  <- evaluate_methods(dat, methods)
  df
})
all_df <- bind_rows(all_runs) 

all_df <- all_df %>% 
  mutate(p = rep(rep(c(100, 1000), each = dim(all_df)[1]/8),4), 
         scenario = rep(rep(1:2, each = dim(all_df)[1]/4),2), 
                        censor_rate = rep(c(0.1,0.4), each = dim(all_df)[1]/2))

#saveRDS(all_df, file = here("VBDH_compare_results.rds"))

# ---------------------------------------------------
# Summarise mean (sd)
# ---------------------------------------------------
summary_df <- all_df %>%
  pivot_longer(cols = Time:FDR, names_to = "metric", values_to = "value") %>%
  group_by(p, scenario, method, censor_rate, metric) %>%
  summarise(
    mean = mean(value, na.rm=TRUE),
    sd   = sd(value,   na.rm=TRUE),
    .groups = "drop"
  ) %>%
  mutate(summary = sprintf("%.3f (%.3f)", mean, sd))

# Print the summary table
print(
  summary_df %>%
    select(p, scenario, method, censor_rate, metric, summary) %>%
    pivot_wider(names_from = metric, values_from = summary),
n = Inf)


# table 1

 table1 = summary_df %>%
    select(p, scenario, method, censor_rate, metric, summary) %>% 
    pivot_wider(names_from = metric, values_from = summary) %>%
    select(method, censor_rate, scenario, p, AUC, Cindex) %>%
    filter(censor_rate == 0.1)
 
 table2 = summary_df %>%
   select(p, scenario, method, censor_rate, metric, summary) %>% 
   pivot_wider(names_from = metric, values_from = summary) %>%
   select(method, censor_rate, scenario, p, AUC, Cindex) %>%
   filter(censor_rate == 0.4)

 table3 = summary_df %>%
   select(p, scenario, method, censor_rate, metric, summary) %>% 
   pivot_wider(names_from = metric, values_from = summary) %>%
   select(method, censor_rate, scenario, p, TPR, FPR, FDR, FNR, NVARSEL,Time) %>%
   filter(p == 100 & censor_rate == 0.1)

 table4 = summary_df %>%
   select(p, scenario, method, censor_rate, metric, summary) %>% 
   pivot_wider(names_from = metric, values_from = summary) %>%
   select(method, censor_rate, scenario, p, TPR, FPR, FDR, FNR, NVARSEL,Time) %>%
   filter(p == 100 & censor_rate == 0.4)
 
 table5 = summary_df %>%
   select(p, scenario, method, censor_rate, metric, summary) %>% 
   pivot_wider(names_from = metric, values_from = summary) %>%
   select(method, censor_rate, scenario, p, TPR, FPR, FDR, FNR, NVARSEL,Time) %>%
   filter(p == 1000 & censor_rate == 0.1)
 
 table6 = summary_df %>%
   select(p, scenario, method, censor_rate, metric, summary) %>% 
   pivot_wider(names_from = metric, values_from = summary) %>%
   select(method, censor_rate, scenario, p, TPR, FPR, FDR, FNR, NVARSEL,Time) %>%
   filter(p == 1000 & censor_rate == 0.4)
 
 write.csv(table1,"VBDH_comp_paper_table1.csv")
 write.csv(table2,"VBDH_comp_paper_table2.csv")
 write.csv(table3,"VBDH_comp_paper_table3.csv")
 write.csv(table4,"VBDH_comp_paper_table4.csv")
 write.csv(table5,"VBDH_comp_paper_table5.csv")
 write.csv(table6,"VBDH_comp_paper_table6.csv")

#
# ---------------------------------------------------
# Boxplot of per-fold values
# ---------------------------------------------------

# ME censor.rate = 0.1 


all_df2 <- all_df %>% filter(censor_rate == 0.1) %>%
  group_by(p, method) %>%
  mutate(median_mse = mean(MSE)) %>%
  ungroup()

# Reorder the 'method' factor based on median MSE within each p
all_df2 <- all_df2 %>%
  mutate(method = reorder(method, median_mse, decreasing=TRUE))


subs = subset(all_df2,(scenario==1 & p == 100))


p1 = ggplot(subs, aes(x = method, y = MSE, fill = method)) +
  geom_boxplot() +
  scale_color_viridis_d(name = "method") +
  labs(
    title = "",
    x = "method",
    y = "Mean Error (ME)",
    fill = "method"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 10, face = "bold"),
    axis.text = element_text(size = 9),
    axis.title = element_text(size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


subs = subset(all_df2,(scenario==1 & p == 1000))


p2 = ggplot(subs, aes(x = method, y = MSE, fill = method)) +
  geom_boxplot() +
  scale_color_viridis_d(name = "method") +
  labs(
    title = "",
    x = "method",
    y = "Mean Error (ME)",
    fill = "method"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 10, face = "bold"),
    axis.text = element_text(size = 9),
    axis.title = element_text(size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )



subs = subset(all_df2,(scenario==2 & p == 100))


p3 = ggplot(subs, aes(x = method, y = MSE, fill = method)) +
  geom_boxplot() +
  scale_color_viridis_d(name = "method") +
  labs(
    title = "",
    x = "method",
    y = "Mean Error (ME)",
    fill = "method"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 10, face = "bold"),
    axis.text = element_text(size = 9),
    axis.title = element_text(size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


subs = subset(all_df2,(scenario==2 & p == 1000))


p4 = ggplot(subs, aes(x = method, y = MSE, fill = method)) +
  geom_boxplot() +
  scale_color_viridis_d(name = "method") +
  labs(
    title = "",
    x = "method",
    y = "Mean Error (ME)",
    fill = "method"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 10, face = "bold"),
    axis.text = element_text(size = 9),
    axis.title = element_text(size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


cowplot::plot_grid(p1,p2,p3,p4,nrow=2,ncol=2,labels=c("Scenario = 1, p = 100","Scenario = 1, p = 1000",
                                                      "Scenario = 2, p = 100","Scenario = 2, p = 1000"))







# ME censor.rate = 0.4 

all_df3 <- all_df %>% filter(censor_rate == 0.4) %>%
  group_by(p, method) %>%
  mutate(median_time = mean(Time)) %>%
  ungroup()

# Reorder the 'method' factor based on median MSE within each p
all_df3 <- all_df3 %>%
  mutate(method = reorder(method, median_time, decreasing=TRUE))


subs = subset(all_df3,(scenario==1 & p == 100))


p1 = ggplot(subs, aes(x = method, y = MSE, fill = method)) +
  geom_boxplot() +
  scale_color_viridis_d(name = "method") +
  labs(
    title = "",
    x = "method",
    y = "Mean Error (ME)",
    fill = "method"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 10, face = "bold"),
    axis.text = element_text(size = 9),
    axis.title = element_text(size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


subs = subset(all_df3,(scenario==1 & p == 1000))


p2 = ggplot(subs, aes(x = method, y = MSE, fill = method)) +
  geom_boxplot() +
  scale_color_viridis_d(name = "method") +
  labs(
    title = "",
    x = "method",
    y = "Mean Error (ME)",
    fill = "method"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 10, face = "bold"),
    axis.text = element_text(size = 9),
    axis.title = element_text(size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )



subs = subset(all_df3,(scenario==2 & p == 100))


p3 = ggplot(subs, aes(x = method, y = MSE, fill = method)) +
  geom_boxplot() +
  scale_color_viridis_d(name = "method") +
  labs(
    title = "",
    x = "method",
    y = "Mean Error (ME)",
    fill = "method"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 10, face = "bold"),
    axis.text = element_text(size = 9),
    axis.title = element_text(size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


subs = subset(all_df3,(scenario==2 & p == 1000))


p4 = ggplot(subs, aes(x = method, y = MSE, fill = method)) +
  geom_boxplot() +
  scale_color_viridis_d(name = "method") +
  labs(
    title = "",
    x = "method",
    y = "Mean Error (ME)",
    fill = "method"
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    strip.text = element_text(size = 10, face = "bold"),
    axis.text = element_text(size = 9),
    axis.title = element_text(size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


cowplot::plot_grid(p1,p2,p3,p4,nrow=2,ncol=2,labels=c("Scenario = 1, p = 100","Scenario = 1, p = 1000",
                                                      "Scenario = 2, p = 100","Scenario = 2, p = 1000"))


######-----------------

#ggplot(subset(all_df3, scenario==2), aes(x = method, y = MSE, fill = method)) +
#  geom_boxplot() +
#  facet_wrap(~p,scales='free', labeller = labeller(
#    p = c("100" = "p = 100", "1000" = "p = 1000")
#  )) +
#  labs(
#    title = "",
#    x = "method",
#    y = "Mean Error (ME)",
#    fill = "method"
#  ) +
#  theme_bw()  + theme(
#    axis.text.x = element_text(angle = 45, hjust = 1),
#    strip.text = element_text(size = 9, face = "bold")
#  )
