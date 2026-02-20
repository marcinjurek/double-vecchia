library(GPvecchia)
source("createU.r")
source("U_sparsity.r")
source("vecchia_specify.r")
Rcpp::sourceCpp("maxmin-r.cpp")
Rcpp::sourceCpp("U_NZentries.cpp")


getL <- function(vecchia.approx, covfun, locs) {
  Sig.sel <- GPvecchia::getMatCov(vecchia.approx, covfun)
  inds <- Filter(function(i) !is.na(i), as.vector(t(vecchia.approx$U.prep$revNNarray - 1)))
  ptrs <- c(0, cumsum(apply(vecchia.approx$U.prep$revNNarray, 1, function(r) sum(!is.na(r)))))
  cov.vals <- Filter(function(i) !is.na(i), c(t(Sig.sel)))
  vals <- GPvecchia::ic0(ptrs, inds, cov.vals)
  Laux <- Matrix::sparseMatrix(j=inds, p=ptrs, x=vals, index1=FALSE)
  ro <- order(vecchia.approx$ord)
  return(Laux[ro, ])
}


buildNN <- function(r, c) {

    if (length(r) == 0 || length(c) == 0) {
        return(matrix(NA, nrow = 0, ncol = 0))
    }
    
    num_rows <- max(r)
    row_col_indices_list <- split(c, factor(r, levels = 1:num_rows))
    m <- max(lengths(row_col_indices_list))
    padded_rows_list <- lapply(row_col_indices_list, function(x) {
        length(x) <- m
        return(x)
    })
    N <- do.call(rbind, padded_rows_list)
    rownames(N) <- c()
    N <- N[, m:1]
    return(N)
}


### Simulating data for illustration
set.seed(1988)
spatial.dim <- 2
n <- 200
locs <- matrix(c((0:(n - 1)) / (n - 1), rep(0, n)), ncol = 2)



## beta=2
sig2 <- 1
range <- .1
smooth <- 0.5
covparms <- c(sig2, range, smooth)
nuggets <- rep(1e-16, n)



## ### vecchia approximation
rho <- 2
approx <- vecchia_specify(locs, rho, cond.yz = "y", ic0 = TRUE)
#approx <- GPvecchia::vecchia_specify(locs, m = 50, cond.yz = "y")
approx$U.prep$n.cores <- 1
sig_y <- sig2 * Matrix::Matrix(exp(-fields::rdist(locs)/range))
prec <- Matrix::solve(sig_y)


U_obj_p <- createU(approx, NULL, nuggets, covmodel = as.matrix(prec[approx$ord, approx$ord]))
lat_inds <- U_obj_p$latent



U_yy <- U_obj_p$U[lat_inds, lat_inds]
p_mat <- U_yy %*% Matrix::t(U_yy) 
ro <- order(approx$ord)
p_mat_c <- p_mat[ro, ro]
inds0 <- Matrix::which(p_mat_c <= 0)
p_mat_c[inds0] <- 1e-16
print(max(abs(p_mat_c - sig_y)))




get




col <- lattice::level.colors(as.numeric(sig_y), at = lattice::do.breaks(c(0, 1), 30),
                      col.regions = hcl.colors)


pdf("true.pdf")
vals <- sort(c(0, 1, as.numeric(abs(sig_y))))
colt <- lattice::level.colors(vals, at = lattice::do.breaks(c(0, 1), 300),
                      col.regions = hcl.colors)
Matrix::image(sig_y, useRaster = TRUE, useAbs = FALSE)#, col.regions = colt)
dev.off()

pdf("precision.pdf")
Matrix::image(prec, useRaster = TRUE, colorkey = TRUE)
dev.off()

pdf("approximate1.pdf")
Matrix::image(p_mat_c, useRaster = TRUE,
              useAbs = FALSE)
dev.off()

pdf("diff1.pdf")
Matrix::image(sig_y - p_mat_c, useRaster = TRUE, colorkey=TRUE)
dev.off()
