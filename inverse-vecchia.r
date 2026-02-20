#library(GPvecchia)
library(Matrix)
library(fields)
source("createU.r")
source("U2V.r")
source("U_sparsity.r")
source("vecchia_specify.r")
Rcpp::sourceCpp("maxmin-r.cpp")
Rcpp::sourceCpp("U_NZentries.cpp")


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
n <- 10
locs <- matrix(cbind(runif(n), runif(n)), ncol = 2)



#M <- Matrix::sparseMatrix(i = ord$rowval + 1, j = ord$colval + 1, x = 1)

## beta=2
sig2 <- 1
range <- .1
smooth <- 0.5
covparms <- c(sig2, range, smooth)
nuggets <- rep(.1, n)



## ### vecchia approximation
rho <- 1.2
approx <- vecchia_specify(locs, rho, cond.yz = "y", ic0 = TRUE)

S <- Matrix::sparseMatrix(i = approx$ord_obj$rowval + 1,
                          j = approx$ord_obj$colval + 1,
                          x = 1)

covmodel <- sig2 * exp(-fields::rdist(locs)/range)


U.obj <- createU(approx, covparms, nuggets, covmodel = covmodel)

V <- U2V(U.obj)
Vsp <- V * S



image(V)
