source("code/U2V.r")
source("code/createU.r")
source("code/U_sparsity.r")
source("code/vecchia_specify.r")
Rcpp::sourceCpp("code/src/maxmin-ra.cpp")
Rcpp::sourceCpp("code/src/maxmin.cpp")
Rcpp::sourceCpp("code/src/U_NZentries.cpp")
library(gridExtra)


### Simulating data for illustration
set.seed(1988)
spatial.dim <- 2
n <- 200
m <- 20
locs <- matrix(c((0:(n - 1)) / (n - 1), rep(0, n)), ncol = 2)


sig2 <- 1
range <- .1
smooth <- 0.5
covparms <- c(sig2, range, smooth)
rho <- 2
nugget <- 1e-8
nuggets <- rep(nugget, n)

# true latent covariance
sig_y <- sig2 * Matrix::Matrix(exp(-fields::rdist(locs)/range))
sig_z <- sig_y + diag(n) * nugget

# true latent precision
prec_y <- Matrix::solve(sig_y)
W <- Matrix::solve(sig_z)


getV <- function(approx, M, nuggets) {
    Uc <- createU(approx, NULL, nuggets, covmodel = as.matrix(M))
    lat_inds <- Uc$latent
    L_c <- Uc$U[lat_inds, lat_inds]
    return(L_c)
}

### rho-based RA vecchia - used for approximating covariance
approx_ra <- vecchia_specify(locs, rho, cond.yz = "y",
                             ic0 = TRUE, conditioning = "RA")
approx_ra$U.prep$n.cores <- 1

### rho-based vecchia
approx_rho <- vecchia_specify(locs, rho, cond.yz = "y",
                              ic0 = TRUE, conditioning = "NN")
### standard vecchia
approx_org <- GPvecchia::vecchia_specify(locs, m, cond.yz = "y")

V_rho <- getV(approx_rho, sig_y, nuggets)
prec_rho <- (Matrix::tcrossprod(V_rho))
I_rho <- prec_rho %*% sig_z

V_ra <- getV(approx_ra, sig_y, nuggets)
prec_ra <- (Matrix::tcrossprod(V_ra))
I_ra <- prec_ra %*% sig_z

V_org <- getV(approx_org, sig_y, nuggets)
prec_org <- (Matrix::tcrossprod(V_org))
I_org <- prec_org %*% sig_z

p1 <- Matrix::image(I_rho, colorkey = TRUE, useRaster=TRUE, main="rho-based")
p2 <- Matrix::image(I_ra, colorkey = TRUE, useRaster=TRUE, main="rho-based-ra")
p3 <- Matrix::image(I_org, colorkey = TRUE, useRaster=TRUE, main="std. Vecchia")

pdf("figures/matrices.pdf", height=18, width=6)
grid.arrange(p1, p2, p3, ncol=1)
dev.off()

## approximate covariance
P <- Matrix::sparseMatrix(i=n:1, j=1:n, x=1)
Pv <- Matrix::sparseMatrix(i=approx_ra$ord, j=1:n, x=1)
Prv <- Matrix::sparseMatrix(i=rev(approx_ra$ord), j=1:n, x=1)

PLP <- P %*% prec_y %*% P
PrLPr <- Prv %*% prec_y %*% Matrix::t(Prv)
PPrLPrP <- P %*% Prv %*% prec_y %*% Matrix::t(Prv) %*% P
PPvLPvP <- P %*% Pv %*% prec_y %*% Matrix::t(Pv) %*% P
variants <- list(prec_y, PrLPr, PPrLPrP, PPvLPvP)

for (i in seq_along(variants)) {
    print(i)
    Wi <- variants[[i]]
    V_cov <- getV(approx_ra, Wi, 1/nuggets)
    sig_z_a <- (Matrix::tcrossprod(Matrix::t(V_cov)))
    a <- Matrix::image(Prv %*% sig_z_a %*% Matrix::t(Prv), useRaster=TRUE)
    d <- Matrix::image(sig_z - sig_z_a, useRaster=TRUE, colorKey=TRUE, useAbs=FALSE)
    pdf(sprintf("figures/approximation_%d.pdf", i))
    grid.arrange(a, d, ncol=1)
    dev.off()
}
    

pdf("figures/true.pdf")
Matrix::image(sig_z, useRaster=TRUE)
dev.off()

pdf("figures/precision.pdf")
Matrix::image(prec_y, useRaster=TRUE)
dev.off()
