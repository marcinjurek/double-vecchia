source("code/cU.r")
source("code/U2V.r")
source("code/createU.r")
source("code/U_sparsity.r")
source("code/vecchia_specify.r")
Rcpp::sourceCpp("code/src/ic0.cpp")
Rcpp::sourceCpp("code/src/maxmin-ra.cpp")
Rcpp::sourceCpp("code/src/maxmin.cpp")
Rcpp::sourceCpp("code/src/U_NZentries.cpp")
library(gridExtra)
library(Matrix)


### Simulating data for illustration
set.seed(1988)
spatial.dim <- 2
n <- 100
m <- 20
locs <- matrix(c((0:(n - 1)) / (n - 1)))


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
sig_ygz <- sig_y - sig_y %*% Matrix::solve(sig_y + Diagonal(n, nugget)) %*% sig_y


# true latent precision
prec_y <- Matrix::solve(sig_y)
W <- Matrix::solve(sig_z)

getV <- function(approx, M, nuggets) {
    covmodel <- GPvecchia::getMatCov(approx, as.matrix(M))
    Uc <- GPvecchia::createU(approx, c(0, 0, 0), nuggets, covmodel = covmodel)
    #browser()
    #Uc <- createU(approx, covparms, nuggets, covmodel = as.matrix(M))
    lat_inds <- Uc$latent
    L_c <- Uc$U[lat_inds, lat_inds]
    return(L_c)
}

### rho-based RA vecchia - used for approximating covariance
approx_ra <- vecchia_specify(locs, rho, cond.yz = "y",
                             ic0 = TRUE, conditioning = "RA")
approx_ra$U.prep$n.cores <- 1



### standard vecchia
approx_mra <- GPvecchia::vecchia_specify(locs, m, "maxmin", conditioning = "mra")
#approx_org <- GPvecchia::vecchia_specify(locs, m)

approx <- approx_mra
o <- approx$ord
ro <- order(o)
cov_mra <- GPvecchia::getMatCov(approx, as.matrix(sig_y))
L <- GPvecchia::createL(approx, cov_mra) # this is the square root of the matrix
U <- solve(L)



V1 <- getV(approx, t(U) %*% U, 1/nuggets)[ro, ]

image(V1 %*% t(V1))

V2 <- getV(approx, prec_y, 1/nuggets)[ro, ]

image(V2 %*% t(V2))





## covmodel_mra <- GPvecchia::getMatCov(approx_mra, as.matrix(sig_y))
## Ulist <- GPvecchia::createU(approx_mra, NULL, nuggets, covmodel = covmodel_mra)


## U <- Ulist$U[Ulist$latent, Ulist$latent]
## Ui <- Matrix::solve(U)
## Up <- U
## Uip <- Ui
## Uip@x <- rep(1, length(Ui@x))
## Up@x <- rep(1, length(Up@x)) 
## L <- Matrix::t(U)


## mraMatCov <- GPvecchia::getMatCov(approx_mra, as.matrix(sig_y))
## U_mra <- createU_mra(approx_mra, covparms, nuggets, mraMatCov, latent=TRUE)
## Prhv <- Matrix::sparseMatrix(i=rev(approx_mra$ord), j=1:n, x=1)
## Phv <- Matrix::sparseMatrix(i=approx_mra$ord, j=1:n, x=1)







## ## approximate covariance
## P <- Matrix::sparseMatrix(i=n:1, j=1:n, x=1)
## Pv <- Matrix::sparseMatrix(i=approx_ra$ord, j=1:n, x=1)
## Prv <- Matrix::sparseMatrix(i=rev(approx_ra$ord), j=1:n, x=1)

## PLP <- P %*% prec_y %*% P
## PrLPr <- Prv %*% prec_y %*% Matrix::t(Prv)
## PPrLPrP <- P %*% Prv %*% prec_y %*% Matrix::t(Prv) %*% P
## PPvLPvP <- P %*% Pv %*% prec_y %*% Matrix::t(Pv) %*% P
## variants <- list(prec_y, PrLPr, PPrLPrP, PPvLPvP)

## for (i in seq_along(variants)) {
##     print(i)
##     Wi <- variants[[i]]
##     V_cov <- getV(approx_ra, Wi, 1/nuggets)
##     sig_z_a <- (Matrix::tcrossprod(Matrix::t(V_cov)))
##     a <- Matrix::image(Prv %*% sig_z_a %*% Matrix::t(Prv), useRaster=TRUE)
##     d <- Matrix::image(sig_z - sig_z_a, useRaster=TRUE, colorKey=TRUE, useAbs=FALSE)
##     pdf(sprintf("figures/approximation_%d.pdf", i))
##     grid.arrange(a, d, ncol=1)
##     dev.off()
## }
