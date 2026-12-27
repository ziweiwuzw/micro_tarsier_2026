# Brownian-covariance GLS and residual permutation test for PCo1.
gls_pgls <- function(y,group,C,iter=9999L,seed=20261212L) {
  n <- length(y); x0 <- matrix(1,n,1); x1 <- model.matrix(~factor(group))
  stopifnot(nrow(C)==n,ncol(C)==n,ncol(x1)<n)
  L <- t(chol(C)); yw <- as.vector(forwardsolve(L,matrix(y,n,1)))
  a0 <- forwardsolve(L,x0); a1 <- forwardsolve(L,x1)
  Q0 <- qr.Q(qr(a0)); Q1 <- qr.Q(qr(a1))
  e0 <- yw-as.vector(Q0%*%crossprod(Q0,yw))
  ss0 <- sum(e0^2)
  resid1 <- function(v) v-as.vector(Q1%*%crossprod(Q1,v))
  ss1 <- sum(resid1(yw)^2)
  df1 <- ncol(x1)-1L; df2 <- n-ncol(x1)
  Fobs <- ((ss0-ss1)/df1)/(ss1/df2)
  R2 <- (ss0-ss1)/ss0
  # Randomize residuals under the intercept-only GLS model after whitening.
  fitted0 <- yw-e0
  set.seed(seed)
  greater <- 0L
  for(i in seq_len(iter)) {
    yp <- fitted0+sample(e0,n,replace=FALSE)
    p0 <- yp-as.vector(Q0%*%crossprod(Q0,yp))
    p1 <- resid1(yp)
    Fp <- ((sum(p0^2)-sum(p1^2))/df1)/(sum(p1^2)/df2)
    if(Fp>=Fobs-1e-12) greater <- greater+1L
  }
  c(R2=R2,F=Fobs,P=(1+greater)/(iter+1))
}
