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


#' specify a general vecchia approximation
#'
#' specify the vecchia approximation for later use in likelihood evaluation or prediction.
#' This function does not depend on parameter values, and only has to be run once before
#' repeated likelihood evaluations.
#' @param locs nxd matrix of observed locs
#' @param m Number of nearby points to condition on
#' @param ordering options are 'coord' or 'maxmin'
#' @param cond.yz options are 'y', 'z', 'SGV', 'SGVT', 'RVP', 'LK', and 'zy'
#' @param locs.pred nxd matrix of locations at which to make predictions
#' @param ordering.pred options are 'obspred' or 'general'
#' @param pred_cond prediction conditioning, options are 'general' or 'independent'
#' @param conditioning conditioning on 'NN' (nearest neighbor) or 'firstm' (fixed set for low rank)
#'  or 'mra'
#' @param mra.options Settings for number of levels and neighbors per level
#' @param ic0 Specifies if ic0 decomposition should be used as opposed to regular Cholesky
#' @param verbose Provide more detail when using MRA calculations.  Default is false.
#'
#' @return An object that specifies the vecchia approximation for later use in likelihood
#' evaluation or prediction.
#' @examples
#' locs=matrix(1:5,ncol=1); vecchia_specify(locs,m=2)
#' @export

# specify the vecchia approximation, prepare U
# this fct does not depend on data or parameter values
# only has to be run once before repeated likelihood evals

vecchia_specify <- function(locs, rho, ordering, cond.yz,
                           locs_pred, ordering.pred, pred_cond,
                           conditioning, mra.options = NULL,
                           ic0 = FALSE, verbose = FALSE, n_cores = NULL) {

    if (!is.matrix(locs)) {
        warning("Locations must be in matrix form")
        return(NA)
    }
    
    spatial.dim <- ncol(locs)
    n <- nrow(locs)
    
    # check that locs_preds does not contain any locations in locs
    if (!missing(locs_pred)) {
        locs.all <- rbind(locs, locs_pred)
        if (anyDuplicated(locs.all) > 0)
            err <- "Prediction locations contain observed location(s), remove redundancies."
            stop(err)
    }
    
    if (conditioning=="RA") {
        ord_obj <- MaxMincpp_ra(locs, rho, 1)
    } else {
        ord_obj <- MaxMincpp(locs, rho, 1)
    }

    revNNarray <- buildNN(rev(ord_obj$rowval + 1), rev(ord_obj$colval + 1))
    revCond <- matrix(as.logical(revNNarray),
                      ncol = ncol(revNNarray))


    ord.z <- ord_obj$P + 1
    locsord <- locs[ord_obj$P + 1, , drop = FALSE]
    obs <- rep(TRUE, n)
    ordering.pred <- "general"


    ### determine the sparsity structure of U
    U.prep <- U_sparsity(locsord, revNNarray, obs, revCond)
    if (!is.null(n_cores)) {
        U.prep$n.cores <- n_cores
    }
    

    ### object that specifies the vecchia approximation
    vecchia.approx <- list(locsord = locsord, obs = obs, ord = ord_obj$P + 1, 
                           ord.z = ord.z, ord.pred = ordering.pred,
                           U.prep = U.prep, cond.yz = cond.yz,
                           ic0 = ic0, conditioning = "NN", ord_obj = ord_obj)
    # U.prep has attributes: revNNarray, revCond, n.cores, size,
    #                        rowpointers, colindices, y.ind

    return(vecchia.approx)

}
