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
nugget <- 0.1
nuggets <- rep(n, nugget)

# true latent covariance
sig_y <- sig2 * Matrix::Matrix(exp(-fields::rdist(locs)/range))
sig_z <- sig_y + diag(n) * nugget

# true latent precision
prec <- Matrix::solve(sig_y)
W <- Matrix::solve(sig_z)






### rho-based RA vecchia - used for approximating covariance
approx_ra <- vecchia_specify(locs, rho, cond.yz = "y",
                          ic0 = TRUE, conditioning = "RA")
approx_ra$U.prep$n.cores <- 1

### rho-based vecchia
approx_rho <- vecchia_specify(locs, rho, cond.yz = "y",
                          ic0 = TRUE, conditioning = "NN")
### standard vecchia
approx_org <- GPvecchia::vecchia_specify(locs, m, cond.yz = "y")



Uc <- createU(approx_rho, NULL, nuggets, covmodel = as.matrix(sig_y))
ro <- order(approx_rho$ord)
lat_inds <- Uc$latent
L_c <- Uc$U[lat_inds, lat_inds]
prec_rho <- (Matrix::tcrossprod(L_c))
I_rho <- prec_rho %*% sig_y





Uc <- createU(approx_ra, NULL, nuggets, covmodel = as.matrix(sig_y))
lat_inds <- Uc$latent
L_c <- Uc$U[lat_inds, lat_inds]
prec_ra <- (Matrix::tcrossprod(L_c))
I_ra <- prec_ra %*% sig_y




Uc <- createU(approx_org, NULL, nuggets, covmodel = as.matrix(sig_y))
lat_inds <- Uc$latent
L_c <- Uc$U[lat_inds, lat_inds]
prec_org <- (Matrix::tcrossprod(L_c))
I_org <- prec_org %*% sig_y

p1 <- Matrix::image(I_rho, colorkey = TRUE)
p2 <- Matrix::image(I_ra, colorkey = TRUE)
p3 <- Matrix::image(I_org, colorkey = TRUE)

pdf("figures/matrices.pdf", height=18, width=6)
grid.arrange(p1, p2, p3, ncol=1)
dev.off()

## approximate covariance
Up <- createU(approx_ra, NULL, nuggets, covmodel = as.matrix(prec))

lat_inds <- Up$latent
L_p <- Matrix::t(Up$U[lat_inds, lat_inds])
sig_a <- (Matrix::tcrossprod(L_p))

pdf("figures/true.pdf")
Matrix::image(sig_y, useRaster=TRUE)
dev.off()

pdf("figures/precision.pdf")
Matrix::image(prec, useRaster=TRUE)
dev.off()

pdf("figures/approximate1.pdf")
Matrix::image(sig_a, useRaster=TRUE)
dev.off()

pdf("figures/diff1.pdf")
Matrix::image(sig_y - sig_a, useRaster=TRUE)
dev.off()
