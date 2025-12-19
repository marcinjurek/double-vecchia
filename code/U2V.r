ichol <- function(M, S = NULL) {

    #### checking input
    if(dim(M)[1] !=dim(M)[2]) {
        stop("The matrix to be decomposed is not square.")
    }
    
    if (!is.null(S) && sum(abs(dim(M) - dim(S))) > 0) {
        stop("sparsity pattern has different dimensions than the matrix")
    }

    # we need only the upper triangle
    if(!methods::is(M, "CsparseMatrix") || !Matrix::isTriangular(M)) {
        M <- methods::as(Matrix::triu(M), "CsparseMatrix")
    }
    
    if(Matrix::isTriangular(M) && attr(Matrix::isTriangular(M), "kind")=="L") {
        M <- Matrix::t(M)
    }
    
    if(!is.null(S)) {
        if(!Matrix::isTriangular(S)) {
            S <- methods::as(Matrix::triu(S), "CsparseMatrix")
        } else if (attr(Matrix::isTriangular(S), "kind") == "L") {
            S <- Matrix::t(S)
        }
    }
    
    if(!methods::is(M, "sparseMatrix") && dim(M)[1] > 100) {
        warning("Decomposing a large dense matrix. This might be slow depending on the sparsity pattern.")
    }
    
    #### Actual decomposition
    if(!is.null(S)) {
        p <- S@p
        i <- S@i
        M <- M * S
    } else {
        p <- M@p
        i <- M@i
    }
    vals <- GPvecchia::ic0(p, i, M@x)
    Msp <- Matrix::sparseMatrix(i = i, p = p, x = vals, index1 = FALSE)
    Msp@x <- vals
    return(Msp)
}


revMat <- function(mat) {
    mat[nrow(mat):1, ncol(mat):1, drop = FALSE]
}


U2V <- function(U_obj) {
### when changing this function make sure it returns a dtCMatrix!
### Otherwise solve in the parent function will be very slow
    browser()
    U_y <- U_obj$U[U_obj$latent, ]
    
    if (U_obj$cond.yz == "zy") {

        V_ord <- revMat(U_y[, U_obj$latent, drop=FALSE])
        
    } else if (U_obj$ord.pred != "obspred") {
        
        W <- Matrix::tcrossprod(U_y)
        W_rev <- revMat(W)
        
        if (U_obj$ic0) {
            V_ord <- Matrix::t(ichol(W_rev))
        } else {
            V_ord <- Matrix::t(Matrix::chol(W_rev))
        }
        
        V_ord <- methods::as(V_ord, "triangularMatrix")
        
        
    } else {  # for obspred ordering
        
        last_obs <- max(which(!U_obj$latent))
        latents_before <- sum(U_obj$latent[1:last_obs])
        latents_after <- sum(U_obj$latent[-(1:last_obs)])
        
        # pred columns are unchanged
        V_pr <- revMat(U_y[, (last_obs+1):ncol(U_y), drop = FALSE])
        
        # have to compute cholesky for obs block
        U_oo <- U.y[1:latents_before, 1:last_obs]
        A <- Matrix::tcrossprod(U_oo)
        A_rev <- revMat(A)
        if (U.obj$ic0) {
            V_oor <- Matrix::t(ichol(A_rev))
        } else {
            V_oor <- Matrix::t(Matrix::chol(A_rev))
        }
        
        # combine the blocks into one matrix
        dims <- c(latents.after, latents.before)
        zeromat_sparse <- Matrix::sparseMatrix(c(), c(), dims = dims)
        V_or <- rbind(zeromat_sparse, V_oor)
        
        V_ord <- methods::as(cbind(V_pr, V_or), "triangularMatrix")
        
    }
    
    return(V_ord)
}
