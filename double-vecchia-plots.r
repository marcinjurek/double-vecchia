## Imports
## -----------------------------------------------------------------------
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

## Settings
## -----------------------------------------------------------------------
n <- 200
m <- 90

sig2 <- 1
range <- .1
smooth <- 0.5
rho <- 9
nugget <- 1e-10

ms <- list(c(20, 2), c(40, 6), c(60, 9), c(80, 12))
apps <- c("mra", "std", "RA")
targets <- c("cov", "prec")

## Functions
## -----------------------------------------------------------------------

getV <- function(approx, M, nuggets) {
    if (approx$conditioning=="mra") {
        covmodel <- GPvecchia::getMatCov(approx, as.matrix(M))
    } else {
        covmodel <- as.matrix(M)
    }
    Uc <- createU(approx, covparms, nuggets, covmodel = covmodel)
    lat_inds <- Uc$latent
    L_c <- Uc$U[lat_inds, lat_inds]
    if (approx$conditioning %in% c("mra", "std")) {
        ro <- order(approx$ord)
        L_c <- L_c[ro, ]
    }
    
    return(L_c)
}

## Main script
## -----------------------------------------------------------------------
covparms <- c(sig2, range, smooth)
nuggets <- rep(nugget, n)
locs <- matrix(c((0:(n - 1)) / (n - 1)))

# true covariance
sig_y <- sig2 * Matrix::Matrix(exp(-fields::rdist(locs)/range))
sig_z <- sig_y + diag(n) * nugget
sig_ygz <- sig_y - sig_y %*% Matrix::solve(sig_y + Diagonal(n, nugget)) %*% sig_y

# true precision
prec_y <- Matrix::solve(sig_y)
W <- Matrix::solve(sig_z)
meff <- 0


for (cset in ms) {
    m <- cset[1]
    rho <- cset[2]
    for (target in targets) {

        if (target=="cov") {
            true_mat <- prec_y
            inv_tar <- "prec"
        } else if(target=="prec") {
            true_mat <- sig_y
            inv_tar <- "cov"
        }

        for (app in apps) {

            if (app=="mra") {
                approx <- GPvecchia::vecchia_specify(locs, m, "maxmin", conditioning = "mra", cond.yz="y")
                cov_mra <- GPvecchia::getMatCov(approx, as.matrix(true_mat))
                L <- GPvecchia::createL(approx, cov_mra) # this is the square root of the matrix
                U <- t(solve(L))
                meff <- ncol(approx$U.prep$revNNarray)
            } else if (app=="RA") {
                approx <- vecchia_specify(locs, rho, cond.yz = "y",
                                          ic0 = TRUE, conditioning = "RA")
                approx$U.prep$n.cores <- 1
                U <- getV(approx, true_mat, nuggets)
            } else {
                approx <- GPvecchia::vecchia_specify(locs, meff, cond.yz="y")
                U <- getV(approx, true_mat, nuggets)
            }
            
            
            V1 <- getV(approx, U %*% t(U), nuggets)
            V1 <- V2 <- getV(approx, true_mat, nuggets)
            
            if (app=="RA") {
                cond <- sprintf("rho = %d", rho)
            } else {
                cond <- sprintf("m = %d", meff)
            }
            t1 <- sprintf("true %s", target)
            t2 <- sprintf("VV' from UU', %s", cond) 
            t3 <- sprintf("VV' from true %s, %s", inv_tar, cond)
            t4 <- sprintf("true %s * (VV' from UU')", inv_tar)
            t5 <- sprintf("true %s * (VV' from true %s')", inv_tar, inv_tar)
            t6 <- sprintf("true %s - (VV' from true %s')", target, inv_tar)
            
            pdf(sprintf("figures/VV/VVs-%s-%s-%s.pdf", target, app, cond), width=12, height=7)
            M1 <- Matrix::Matrix(V1 %*% t(V1), sparse=FALSE)
            M2 <- Matrix::Matrix(V2 %*% t(V2), sparse=FALSE)
            
            im1 <- image(solve(true_mat), main=t1, useAbs=FALSE, useRaster=TRUE)    
            im2 <- image(M1, useAbs=FALSE, main=t2, useRaster=TRUE)
            im3 <- image(M2, useAbs=FALSE, main=t3, useRaster=TRUE)
            
            im4 <- image(true_mat %*% V1 %*% t(V1), main=t4, useAbs=FALSE, useRaster=TRUE)
            im5 <- image(true_mat %*% V2 %*% t(V2), main=t5, useAbs=FALSE, useRaster=TRUE)
            im6 <- image(solve(true_mat) - V2 %*% t(V2), main=t6, useAbs=FALSE, useRaster=TRUE)
            grid.arrange(im1, im2, im3, im4, im5, im6, ncol=3)
            dev.off()
        }
    }
}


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
