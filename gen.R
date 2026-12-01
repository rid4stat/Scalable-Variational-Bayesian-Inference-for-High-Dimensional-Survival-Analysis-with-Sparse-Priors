gen <- function(n, p, scenario, rho=0.7, sparsity, censor.rate, signal="strong", seed){
  set.seed(seed)
  if (scenario==1) X <- matrix(rnorm(n*p), n, p) else X <- MASS::mvrnorm(n, rep(0,p), toeplitz(rho^(0:(p-1))))
  colnames(X) <- paste0("X", seq_len(p))
  active <- sort(sample(p, floor(p*sparsity))); s <- length(active); beta <- numeric(p)
  beta[active] <- switch(signal, strong=runif(s,1,2)*sample(c(-1,1),s,TRUE), weak=0.3*sample(c(-1,1),s,TRUE))
  T <- rexp(n, exp(as.numeric(X%*%beta))); C <- rexp(n, censor.rate)
  list(X=X, time=pmin(T,C), status=as.integer(T<=C), active=active, beta=beta, p=p)
}
