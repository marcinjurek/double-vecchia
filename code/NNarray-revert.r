source("code/createU.r")
source("code/U_sparsity.r")
source("code/vecchia_specify.r")
Rcpp::sourceCpp("code/src/ic0.cpp")
library(gridExtra)
library(Matrix)

### Simulating data for illustration
set.seed(1988)
spatial.dim <- 2
n <- 10
m <- 6
locs <- matrix(c((0:(n - 1)) / (n - 1)))

sig2 <- 1
range <- .1
smooth <- 2.5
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


### standard vecchia
approx <- GPvecchia::vecchia_specify(locs, m, "maxmin",
                                     conditioning = "firstm")

o <- approx$ord
ro <- order(o)
cov_mra <- GPvecchia::getMatCov(approx, as.matrix(sig_y))
Uo <- GPvecchia::createU(approx, NULL, nuggets, covmodel=cov_mra) # this is the square root of the matrix
U <- Uo$U[Uo$latent, Uo$latent] ## U = rchol(\hat{C}^{-1})
Lt <- Matrix::solve(U, sparse=TRUE)


### reversed conditioning
NNarray <- approx$U.prep$revNNarray

NNarray <- NNarray[n:1, ]
nan <- which(!is.na(NNarray))
NNarray[nan] <- n - NNarray[nan] + 1

cond_sets <- vector("list", n)
for (i in 1:n) {
    r <- NNarray[i, ]
    items <- r[!is.na(r)]
    for (item in items) {
        if (is.null(cond_sets[[item]])) {
            cond_sets[[item]] <- c(i)
        } else {
            cond_sets[[item]] <- c(cond_sets[[item]], i)
        }
    }    
}




rNNarray <- matrix(rep(0, n*n), ncol=n)
for (i in 1:length(cond_sets)) {
    row <- rep(NA, n - length(cond_sets[[i]]))
    row <- c(row, cond_sets[[i]])
    rNNarray[i, ] <- row
}

cArray <- matrix(rep(FALSE, n**2), ncol=n)
cArray[!is.na(rNNarray)] <- TRUE


getV <- function(approx, M, nuggets=NULL, factor=FALSE) {
    if (any(is.null(nuggets))) {
        nuggets <- rep(1e-8, nrow(approx$locs))
    }
    covmodel <- GPvecchia::getMatCov(approx, as.matrix(M), factor=factor)
    Uc <- GPvecchia::createU(approx, c(3, 0.2, 2.5), nuggets, covmodel = covmodel)
    lat_inds <- Uc$latent
    L_c <- Uc$U[lat_inds, lat_inds]
    return(L_c)
}



U.prep <- U_sparsity(locs, rNNarray, rep(TRUE, n), cArray)
approx_n <- approx
#approx_n$ord <- n - o + 1#(n:1)#[o]#rev(o)#n - approx_n$ord + 1
#approx_n$U.prep <- U.prep

UtU <- U %*% t(U)
V <- getV(approx_n, UtU[ro, ro])

pdf("prec-ord.pdf")
print(Matrix::image(prec_y))
dev.off()

pdf("V.pdf", height=10, width=10)
print(Matrix::image(V, colorKey=FALSE))
dev.off()

pdf("Vt.pdf", height=10, width=10)
print(Matrix::image(t(V), colorKey=FALSE))
dev.off()

pdf("U.pdf", height=10, width=10)
print(Matrix::image(U, colorKey=FALSE))
dev.off()

pdf("U'U.pdf", height=10, width=10)
print(Matrix::image(UtU[ro, ro], colorKey=FALSE))
dev.off()

VVt <- (V %*% t(V))
pdf("VV'.pdf")
print(Matrix::image(VVt, useAbs=FALSE))
dev.off()


pdf("VV' - cov.pdf")
print(Matrix::image(VVt - sig_y[o, o], useAbs=FALSE))
dev.off()


pdf("LL' - cov.pdf")
print(Matrix::image(t(Lt) %*% Lt - sig_y[o, o], useAbs=FALSE))
dev.off()



pdf("LL'.pdf")
print(Matrix::image(Matrix::t(Lt) %*% Lt, useAbs=FALSE))
dev.off()

pdf("L - Vt.pdf")
print(Matrix::image(Matrix::t(Lt) - t(V), useAbs=FALSE))
dev.off()


pdf("L.pdf", height=10, width=10)
print(Matrix::image(Matrix::t(Lt), colorKey=FALSE, useAbs=FALSE))
dev.off()
