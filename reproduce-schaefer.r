source("code/createU.r")
source("code/U_sparsity.r")
source("code/vecchia_specify.r")
Rcpp::sourceCpp("code/src/maxmin-ra.cpp")
Rcpp::sourceCpp("code/src/U_NZentries.cpp")



### Simulating data for illustration
set.seed(1988)
spatial.dim <- 2
n <- 200
locs <- matrix(c((0:(n - 1)) / (n - 1), rep(0, n)), ncol = 2)


sig2 <- 1
range <- .1
smooth <- 0.5
covparms <- c(sig2, range, smooth)
rho <- 2









### rho-based RA vecchia approximation 
approx <- vecchia_specify(locs, rho, cond.yz = "y",
                          ic0 = TRUE, conditioning = "RA")
approx$U.prep$n.cores <- 1
o <- approx$ord
ro <- order(o)
sig_y <- sig2 * Matrix::Matrix(exp(-fields::rdist(locs)/range))
prec <- Matrix::solve(sig_y)


S <- Matrix::sparseMatrix(i = approx$ord_obj$rowval + 1,
                          j = approx$ord_obj$colval + 1,
                          x = 1)

L <- Matrix::t(GPvecchia::ichol(sig_y[o, o], S))
Sig_a <- (L %*% Matrix::t(L))[ro, ro]

pdf("figures/hist-schaefer.pdf")
hist(as.numeric(Sig_a - sig_y))
dev.off()
