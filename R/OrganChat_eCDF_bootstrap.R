################################################################################
# eCDF bootstrap module
#   argsort_expr()            rank all the gene-by-cell entries of one organ
#   ecdf_expr()               turn the ranks into a gene-by-cell eCDF matrix
#   cal_netchat_ecdf_pvalue() permutation p-value (against random cells) and bootstrap
#                             statistics of every inferred pathway, on the eCDF scale
#   Export_ecdf_replicates()  the bootstrap and null replicates of one pathway
################################################################################

#' @title Global rank of a single-organ expression matrix
#' @description
#' Rank every gene-by-cell entry of the expression matrix of one organ against all the other entries of the matrix
#' (the whole matrix is one sample). For a sparse matrix, the zeros share one rank and are not expanded.
#' Negative values (e.g. uptake flux) are ranked below the zeros.
#'
#' @param data a gene-by-cell expression matrix of one organ (matrix, Matrix or dgCMatrix).
#' @param ties.method how the ties are ranked: "average" (default), "max" or "min" (see rank).
#' @param output "sparse" (only the ranks of the non-zero entries are stored), "dense", or "auto" (default, sparse for a sparse input).
#' @param return.order whether to return the argsort (the indices that sort the entries), FALSE by default.
#' @param max.dense the largest number of entries allowed for a dense output, 2e8 by default.
#' @param verbose whether to report the size of the matrix.
#'
#' @return an OCrankMatrix object, a list with the ranks, the rank of the zeros (zero.rank) and the numbers of entries,
#' zeros and negative values. Use as.matrix() to get the gene-by-cell matrix of ranks.
#'
#' @import Matrix
#' @importFrom methods as is
#' @export
argsort_expr <- function(data,
                         ties.method = "average",
                         output = "auto",
                         return.order = FALSE,
                         max.dense = 2e8,
                         verbose = TRUE) {

  # check the inputs
  if( !output %in% c("auto", "sparse", "dense") ){
    stop("The input 'output' must be one of 'auto', 'sparse' or 'dense'.")
  }
  if( !ties.method %in% c("average", "max", "min") ){
    stop("The input 'ties.method' must be one of 'average', 'max' or 'min'.")
  }
  if( !inherits(x = data, what = c("matrix", "Matrix", "dgCMatrix")) ){
    stop("The input 'data' must be a gene-by-cell expression matrix (matrix, Matrix or dgCMatrix).")
  }
  if( length(dim(data))!=2 || any(dim(data)==0) ){
    stop("The input 'data' must be a two-dimensional matrix with at least one gene and one cell.")
  }

  is.sparse.input = inherits(x = data, what = "sparseMatrix")
  if(output=="auto"){
    if(is.sparse.input){
      output = "sparse"
    }else{
      output = "dense"
    }
  }

  d = dim(data)
  dn = dimnames(data)
  n = prod(as.numeric(d))

  if( output=="dense" && n > max.dense ){
    stop("This matrix has ", format(n, big.mark = ",", scientific = FALSE), " gene-by-cell entries, which is above ",
         "the 'max.dense' limit. Use output = 'sparse', or raise 'max.dense' if the memory is available.")
  }

  if(output=="sparse"){

    # sparse matrix: the zeros are ranked together and never expanded
    if( !inherits(x = data, what = "dgCMatrix") ){
      data = as(as(as(data, "dMatrix"), "generalMatrix"), "CsparseMatrix")
    }
    data = Matrix::drop0(data)

    x = data@x
    if(anyNA(x)){
      stop("The input 'data' contains NA values. Please impute or remove them before ranking.")
    }
    n.zero = n - length(x)
    n.neg = sum(x < 0)

    if(verbose){
      message("Ranking ", format(n, big.mark = ",", scientific = FALSE), " gene-by-cell entries (",
              d[1], " genes x ", d[2], " cells); ", sprintf("%.1f%%", 100*n.zero/n), " are zero.")
    }

    # rank among the non-zero entries; the positive values are above the zeros
    r = rank(x, ties.method = ties.method)
    r[x > 0] = r[x > 0] + n.zero

    # the rank shared by all the zeros
    if(n.zero==0){
      zero.rank = NA_real_
    }else if(ties.method=="average"){
      zero.rank = n.neg + (n.zero + 1)/2
    }else if(ties.method=="max"){
      zero.rank = n.neg + n.zero
    }else{
      zero.rank = n.neg + 1
    }

    ranks = data
    ranks@x = as.numeric(r)
    res = list(ranks = ranks, zero.rank = zero.rank, n = n, n.zero = n.zero, n.neg = n.neg,
               ties.method = ties.method, sparse = TRUE, dim = d, dimnames = dn)

  }else{

    # dense matrix: rank all the entries
    x = as.vector(as.matrix(data))
    if(anyNA(x)){
      stop("The input 'data' contains NA values. Please impute or remove them before ranking.")
    }
    n.zero = sum(x == 0)
    n.neg = sum(x < 0)

    if(verbose){
      message("Ranking ", format(n, big.mark = ",", scientific = FALSE), " gene-by-cell entries (",
              d[1], " genes x ", d[2], " cells); ", sprintf("%.1f%%", 100*n.zero/n), " are zero.")
    }

    r = rank(x, ties.method = ties.method)
    ranks = matrix(as.numeric(r), nrow = d[1], ncol = d[2], dimnames = dn)
    res = list(ranks = ranks, zero.rank = NA_real_, n = n, n.zero = n.zero, n.neg = n.neg,
               ties.method = ties.method, sparse = FALSE, dim = d, dimnames = dn)
  }

  # the argsort
  if(isTRUE(return.order)){
    if(n > max.dense){
      stop("'return.order' produces one index per gene-by-cell entry, which is above the ",
           "'max.dense' limit for this matrix.")
    }
    res$order = order(as.vector(as.matrix(data)))
  }

  class(res) = "OCrankMatrix"
  return(res)
}

#' @title Convert an OCrankMatrix to a gene-by-cell matrix
#'
#' @param x an OCrankMatrix object
#' @param ... not used
#'
#' @return a gene-by-cell matrix of ranks
#' @exportS3Method base::as.matrix
as.matrix.OCrankMatrix <- function(x, ...) {
  if(!isTRUE(x$sparse)){
    return(x$ranks)
  }
  m = as.matrix(x$ranks)
  if(x$n.zero > 0){
    m[m == 0] = x$zero.rank
  }
  dimnames(m) = x$dimnames
  return(m)
}

#' @title Print an OCrankMatrix object
#'
#' @param x an OCrankMatrix object
#' @param ... not used
#'
#' @return x, invisibly
#' @exportS3Method base::print
print.OCrankMatrix <- function(x, ...) {
  cat("An OCrankMatrix: global ranks of", format(x$n, big.mark = ",", scientific = FALSE),
      "gene-by-cell entries\n")
  cat("  dimensions  :", x$dim[1], "genes x", x$dim[2], "cells\n")
  if(isTRUE(x$sparse)){
    cat("  storage     :", "sparse (zero block kept implicit)", "\n")
  }else{
    cat("  storage     :", "dense", "\n")
  }
  cat("  ties.method :", x$ties.method, "\n")
  zero.text = ""
  if(!is.na(x$zero.rank)){
    zero.text = paste0(", shared rank ", format(x$zero.rank, digits = 10))
  }
  cat("  zeros       :", format(x$n.zero, big.mark = ",", scientific = FALSE),
      sprintf("(%.1f%%)", 100*x$n.zero/x$n), zero.text, "\n")
  if(x$n.neg > 0){
    cat("  negatives   :", format(x$n.neg, big.mark = ",", scientific = FALSE), "(ranked below the zero block)\n")
  }
  invisible(x)
}

# rank -> probability
.oc_rank_to_p <- function(r, n, type) {
  if(type=="plain"){
    return(r/n)
  }else if(type=="midpoint"){
    return((r - 0.5)/n)
  }else{
    return(r/(n + 1))
  }
}

#' @title Gene-by-cell matrix of empirical cumulative probabilities
#' @description
#' The global ranks of one organ (argsort_expr) are turned into eCDF values, so that each entry is its percentile
#' within the organ.
#'
#' @param data a gene-by-cell expression matrix of one organ, or an OCrankMatrix returned by argsort_expr.
#' @param ties.method how the ties are ranked, see argsort_expr. Not used if data is an OCrankMatrix.
#' @param type the denominator: "plain" (r/n, default), "midpoint" ((r - 0.5)/n) or "plus.one" (r/(n + 1)).
#' @param output "auto" (default), "sparse" or "dense", see argsort_expr.
#' @param verbose whether to report the progress.
#'
#' @return an OCecdfMatrix object, a list with the eCDF values and the value of the zeros (zero.value).
#' Use as.matrix() to get the gene-by-cell matrix.
#'
#' @import Matrix
#' @export
ecdf_expr <- function(data,
                      ties.method = "average",
                      type = "plain",
                      output = "auto",
                      verbose = TRUE) {

  # check the inputs
  if( !type %in% c("plain", "midpoint", "plus.one") ){
    stop("The input 'type' must be one of 'plain', 'midpoint' or 'plus.one'.")
  }
  if( !output %in% c("auto", "sparse", "dense") ){
    stop("The input 'output' must be one of 'auto', 'sparse' or 'dense'.")
  }

  if(inherits(x = data, what = "OCrankMatrix")){
    rk = data
    if( output!="auto" && identical(output=="sparse", !isTRUE(rk$sparse)) ){
      if(rk$sparse){ storage = "sparse" }else{ storage = "dense" }
      stop("The supplied OCrankMatrix is stored as ", storage,
           ", but output = '", output, "' was requested. Re-run argsort_expr() with that output, ",
           "or leave output = 'auto'.")
    }
  }else{
    rk = argsort_expr(data = data, ties.method = ties.method, output = output, verbose = verbose)
  }

  n = rk$n
  if(isTRUE(rk$sparse)){
    values = rk$ranks
    values@x = .oc_rank_to_p(values@x, n, type)
    if(is.na(rk$zero.rank)){
      zero.value = NA_real_
    }else{
      zero.value = .oc_rank_to_p(rk$zero.rank, n, type)
    }
  }else{
    values = .oc_rank_to_p(rk$ranks, n, type)
    zero.value = NA_real_
  }

  if(verbose){
    if(is.na(zero.value)){
      zero.text = "-- (no zeros)"
    }else{
      zero.text = sprintf("%.4f", zero.value)
    }
    message("eCDF transformation done (type = '", type, "'); the zero block maps to ", zero.text, ".")
  }

  res = list(values = values, zero.value = zero.value, n = n, n.zero = rk$n.zero, n.neg = rk$n.neg,
             ties.method = rk$ties.method, type = type, sparse = rk$sparse, dim = rk$dim,
             dimnames = rk$dimnames)
  class(res) = "OCecdfMatrix"
  return(res)
}

#' @title Convert an OCecdfMatrix to a gene-by-cell matrix
#'
#' @param x an OCecdfMatrix object
#' @param ... not used
#'
#' @return a gene-by-cell matrix of eCDF values
#' @exportS3Method base::as.matrix
as.matrix.OCecdfMatrix <- function(x, ...) {
  if(!isTRUE(x$sparse)){
    return(x$values)
  }
  m = as.matrix(x$values)
  if(x$n.zero > 0){
    m[m == 0] = x$zero.value
  }
  dimnames(m) = x$dimnames
  return(m)
}

#' @title Print an OCecdfMatrix object
#'
#' @param x an OCecdfMatrix object
#' @param ... not used
#'
#' @return x, invisibly
#' @exportS3Method base::print
print.OCecdfMatrix <- function(x, ...) {
  cat("An OCecdfMatrix:", format(x$n, big.mark = ",", scientific = FALSE),
      "gene-by-cell eCDF values in [0, 1]\n")
  cat("  dimensions  :", x$dim[1], "genes x", x$dim[2], "cells\n")
  if(isTRUE(x$sparse)){
    cat("  storage     :", "sparse (zero block kept implicit)", "\n")
  }else{
    cat("  storage     :", "dense", "\n")
  }
  cat("  type        :", x$type, "/ ties.method:", x$ties.method, "\n")
  zero.text = ""
  if(!is.na(x$zero.value)){
    zero.text = sprintf(", all mapped to %.4f", x$zero.value)
  }
  cat("  zeros       :", format(x$n.zero, big.mark = ",", scientific = FALSE),
      sprintf("(%.1f%%)", 100*x$n.zero/x$n), zero.text, "\n")
  invisible(x)
}


################################################################################
# helpers of the bootstrap
################################################################################

# Hill function (as in cal_singlechat_prob)
.oc_hill <- function(x, K, N) {
  x[x < 0] = 0
  return(x^N/(x^N + K^N))
}

# select the rows 'comps' and the columns 'cells' of an OCecdfMatrix. For a sparse matrix the
# values are stored as (eCDF - base). The rows that are constant over these cells are marked, so
# that their mean is exactly the constant value.
.oc_prep_rows <- function(ec, comps, cells) {

  comp = intersect(comps, ec$dimnames[[1]])
  cells = intersect(cells, ec$dimnames[[2]])

  if( length(comp)==0 || length(cells)==0 ){
    return(list(S = NULL, base = 0, comp = comp, cells = cells, const = logical(0), const.val = numeric(0)))
  }

  if(isTRUE(ec$sparse)){
    if(is.na(ec$zero.value)){
      base = 0
    }else{
      base = ec$zero.value
    }
    S = ec$values[comp, cells, drop = FALSE]
    S@x = S@x - base
    # a row without non-zero entries is constant
    nnz.row = tabulate(S@i + 1L, nbins = length(comp))
    const = nnz.row == 0
    const.val = rep(base, length(comp))
  }else{
    base = 0
    S = ec$values[comp, cells, drop = FALSE]
    rmin = apply(S, 1, min)
    rmax = apply(S, 1, max)
    const = rmin == rmax
    const.val = rmin
  }

  return(list(S = S, base = base, comp = comp, cells = cells, const = const, const.val = const.val))
}

# TRUE for the prepared rows that have the same value in all the cells. P$const marks the rows
# without non-zero entries (sparse) or with min = max (dense); a sparse row can also have the same
# non-zero value in every cell.
.oc_const_rows <- function(P) {
  const = P$const
  if( !is.null(P$S) && isTRUE(inherits(P$S, "sparseMatrix")) ){
    row = P$S@i + 1L
    n.entry = tabulate(row, nbins = length(P$comp))
    full = n.entry == length(P$cells)
    if(any(full)){
      on = full[row]
      rmin = tapply(P$S@x[on], row[on], min)
      rmax = tapply(P$S@x[on], row[on], max)
      same = as.integer(names(rmin)[rmin == rmax])
      const[same] = TRUE
    }
  }
  return(const)
}

# mean of each prepared row over its cells
.oc_row_means <- function(P) {
  if(is.null(P$S)){
    return(stats::setNames(numeric(0), character(0)))
  }
  m = P$base + as.numeric(Matrix::rowSums(P$S))/length(P$cells)
  m[P$const] = P$const.val[P$const]
  names(m) = P$comp
  return(m)
}

# mean of each prepared row over 'size' cells drawn at random (with or without replacement),
# n_boot times; the output is a [component x n_boot] matrix
.oc_draw_means <- function(P, size, n_boot, replace, seed = NULL) {

  nc = length(P$cells)
  B = matrix(NA_real_, nrow = length(P$comp), ncol = n_boot, dimnames = list(P$comp, NULL))
  if( is.null(P$S) || size < 1 ){
    return(B)
  }

  if(!is.null(seed)){ set.seed(seed) }

  # one cell (with replacement), or all the cells (without replacement): no variation
  if( (replace && nc == 1) || (!replace && size >= nc) ){
    B[] = .oc_row_means(P)
    return(B)
  }

  # the replicates are computed in blocks
  blk = max(1, min(n_boot, floor(2e7/size)))
  done = 0
  while (done < n_boot) {
    nb = min(blk, n_boot - done)
    if(replace){
      idx = sample.int(nc, size*nb, replace = TRUE)
    }else{
      idx = matrix(0L, nrow = size, ncol = nb)
      for (b in 1:nb) {
        idx[, b] = sample.int(nc, size)
      }
      idx = as.vector(idx)
    }
    # W[i, b]: the number of times cell i is drawn in replicate b
    W = Matrix::sparseMatrix(i = idx, j = rep(1:nb, each = size), x = 1, dims = c(nc, nb))
    B[, (done + 1):(done + nb)] = P$base + as.matrix(P$S %*% W)/size
    done = done + nb
  }

  if(any(P$const)){
    B[P$const, ] = P$const.val[P$const]
  }
  return(B)
}

# The seeds of the bootstrap draws. Two aims: (1) different draws get different seeds, so they are not
# correlated; (2) each draw is reproducible on its own: the cells drawn for a group do not depend on the
# other draws (other organ pairs, the order of the analysis).
#
# Seeds of the bootstrap draws. Each draw (one cell group, or one group size for the null) gets its own
# seed, so that it does not depend on the draws done before it, and an organ is resampled in the same
# way in every organ pair (needed by MOOC_organ_specificity):
#   seed + 1000003*organ + 10007*group + 101*type   (modulo 2147483647)
# organ / group: their positions, or integers from their names (seed.key = "name"); for the null,
# group is the number of cells drawn. type: 1 bootstrap, 2 null.
# The constants are fixed: changing them would change all the bootstrap and null results.

# integer from a name (seed.key = "name"): character codes weighted by 1, 31, ..., 31^5 (repeated),
# summed, modulo 999983
.oc_name_key <- function(x) {
  codes = utf8ToInt(enc2utf8(as.character(x)))
  if(length(codes)==0){
    return(0L)
  }
  weights = 31^((seq_along(codes) - 1) %% 6)
  return(as.integer(sum(codes * weights) %% 999983))
}

# seed of one draw: seed + 1000003*organ + 10007*group + 101*type, modulo 2147483647 (2^31 - 1)
.oc_mix_seed <- function(seed, organ, group, type) {
  if(is.null(seed)){
    return(NULL)
  }
  s = as.numeric(seed) + 1000003*organ + 10007*group + 101*type
  return(as.integer(s %% 2147483647))
}

# bootstrap of one cell group: list(obs, B, n.cell), or NULL if the group has no cell.
# Po: the rows prepared over the whole organ
.oc_boot_one_group <- function(ec, Po, idents.o, group, o, n_boot, seed = NULL, gkey = NULL) {

  if( is.null(Po) || is.null(Po$S) ){
    return(NULL)
  }
  cells = intersect(names(idents.o)[idents.o == group], Po$cells)
  if(length(cells)==0){
    return(NULL)
  }

  Pg = .oc_prep_rows(ec, Po$comp, cells)
  if(is.null(gkey)){
    gi = match(group, levels(idents.o))
  }else{
    gi = gkey
  }
  B = .oc_draw_means(Pg, size = length(cells), n_boot = n_boot, replace = TRUE,
                     seed = .oc_mix_seed(seed, o, gi, 1))

  return(list(obs = .oc_row_means(Pg), B = B, n.cell = length(cells)))
}

# eCDF of each data source of organ o: the expression matrix (RNA), the single-cell metabolite
# data (scMeta) and the cluster-level LS data given to each cell of the cluster (LSdata)
.oc_ls_ecdfs <- function(object, o, con.layer, LS.all, scMeta = NULL, use.LSdata = TRUE,
                         ties.method = "average", ecdf.type = "plain", verbose = TRUE,
                         label = NULL) {

  organ = object@organs[o]
  if(is.null(label)){
    label = paste0("Organ '", organ, "'")
  }
  out = list(RNA = NULL, scMeta = NULL, LSdata = NULL)

  # expression data
  if(verbose){ message(label, ": eCDF of the expression matrix") }
  out$RNA = ecdf_expr(data = object@data.list[[o]], ties.method = ties.method, type = ecdf.type,
                      verbose = verbose)

  # single-cell metabolite data
  if(!is.null(scMeta)){
    shared = intersect(colnames(scMeta), names(object@idents.list[[o]]))
    scMeta = scMeta[, shared, drop = FALSE]
    if(length(intersect(rownames(scMeta), LS.all)) > 0){
      if(verbose){ message("Organ '", organ, "': eCDF of the single-cell metabolite matrix") }
      out$scMeta = ecdf_expr(data = scMeta, ties.method = ties.method, type = ecdf.type, verbose = verbose)
    }
  }

  # cluster-level LS data
  if(isTRUE(use.LSdata)){
    LSdf = object@LSdata[[con.layer]][[organ]]
    if( !is.null(LSdf) && nrow(LSdf) > 0 ){

      idents.o = fct_drop(factor(object@idents.list[[o]]))
      clusters = intersect(colnames(LSdf), levels(idents.o))

      if(length(clusters) > 0){
        # only the LS that are not in the expression matrix (or in scMeta)
        keep = intersect(rownames(LSdf), LS.all)
        if(is.null(out$scMeta)){
          keep = setdiff(keep, rownames(object@data.list[[o]]))
        }else{
          keep = setdiff(keep, c(rownames(object@data.list[[o]]), rownames(scMeta)))
        }
        if(length(keep) > 0){
          if(verbose){
            message("Organ '", organ, "': eCDF of ", length(keep),
                    " cluster-level LS, broadcast to every cell of the cluster")
          }
          cells.o = names(idents.o)[idents.o %in% clusters]
          Mcl = as.matrix(LSdf[keep, clusters, drop = FALSE])
          Mcell = Mcl[, as.character(idents.o[cells.o]), drop = FALSE]
          dimnames(Mcell) = list(keep, cells.o)
          out$LSdata = ecdf_expr(data = Mcell, ties.method = ties.method, type = ecdf.type,
                                 output = "dense", verbose = verbose)
        }
      }
    }
  }

  return(out)
}


#' @title Permutation p-value and bootstrap statistics of the inferred pathways (eCDF scale)
#' @description
#' The expression matrix of each organ is turned into eCDF values (ecdf_expr), and the communication probability
#' of each pathway in object@net is recalculated with the mean eCDF of each component in the sender and receiver groups (chatP.ecdf).
#' Significance: the sender and/or the receiver group is replaced by the same number of random cells of the organ,
#' n_boot times, and the p-value is the proportion of null scores not lower than the observed score.
#' Stability: the cells of each group are resampled with replacement, n_boot times (bootstrap mean, sd, CI of the score).
#'
#' @param object an OrganChat object after filter_OCnet0.
#' @param n_boot the number of bootstrap and null replicates, 1000 by default.
#' @param K half-saturation constant of the Hill function, the default value is 0.5.
#' @param N Hill coefficient, the default value is 2.
#' @param CI the confidence level of the bootstrap interval, 0.95 by default.
#' @param null.model "both.sides" (default): the p-value is the larger of the sender-side and receiver-side p-values;
#' "joint": both sides are replaced by random cells at the same time.
#' @param p.adjust.method the method of p-value adjustment over all the tested pathways, "BH" by default.
#' @param scMeta.list an optional list of single-cell metabolite matrices (metabolite-by-cell), named by the organs.
#' @param use.LSdata whether to use the cluster-level LS data (object@LSdata) when an LS has no cell-level data, TRUE by default.
#' @param em.column the column of the SE, "SE" by default.
#' @param ecdf.type the eCDF convention, "plain" by default (see ecdf_expr).
#' @param ties.method tie handling of the ranks, "average" by default (see argsort_expr).
#' @param keep.replicates whether to keep the replicates in object@options$ecdf.pvalue (used by Export_ecdf_replicates), TRUE by default.
#' @param single.condition the input is TRUE by default.
#' @param seed an integer seed, NULL by default. Each organ, cell group and group size has its own seed derived from it.
#' @param seed.key how the seeds identify the organs and cell groups: "position" (default) or "name". With "name", an organ
#' in several objects (several comparison analyses, or the organ pairs of MO_pairwise_analysis) gets the same resamples in all of them.
#' @param verbose whether to report the progress.
#'
#' @return an OrganChat object. The following columns are added to each pathway table in object@net: LS.source, LS.ecdf,
#' Receptor.ecdf, SE.ecdf, Target.ecdf, DG.CI.above, chatP.ecdf, chatP.ecdf.mean, chatP.ecdf.sd, chatP.ecdf.cv, chatP.ecdf.CI.low,
#' chatP.ecdf.CI.high, chatP.null.mean, chatP.null.sd, ecdf.pval.sender, ecdf.pval.receiver, ecdf.pval, boot.pval and ecdf.pval.adj.
#' The table of all the tested pathways is stored in object@options$ecdf.pvalue$table.
#'
#' @importFrom forcats fct_drop
#' @importFrom stats sd quantile p.adjust setNames
#' @export
cal_netchat_ecdf_pvalue <- function(object,
                                    n_boot = 1000,
                                    K = 0.5,
                                    N = 2,
                                    CI = 0.95,
                                    null.model = "both.sides",
                                    p.adjust.method = "BH",
                                    scMeta.list = NULL,
                                    use.LSdata = TRUE,
                                    em.column = "SE",
                                    ecdf.type = "plain",
                                    ties.method = "average",
                                    keep.replicates = TRUE,
                                    single.condition = TRUE,
                                    seed = NULL,
                                    seed.key = "position",
                                    verbose = TRUE) {

  object = .oc_se_compat(object)
  if(identical(em.column, "TF")){ em.column = "SE" }

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  # check the inputs
  if( !null.model %in% c("both.sides", "joint") ){
    stop("The input 'null.model' must be either 'both.sides' or 'joint'.")
  }
  if( !ecdf.type %in% c("plain", "midpoint", "plus.one") ){
    stop("The input 'ecdf.type' must be one of 'plain', 'midpoint' or 'plus.one'.")
  }
  if( !seed.key %in% c("position", "name") ){
    stop("The input 'seed.key' must be either 'position' or 'name'.")
  }
  if(length(object@organs) < 2){
    stop("This function expects the two-organ OrganChat object used by filter_OCnet0().")
  }
  if(nrow(object@net0)==0){
    stop("'object@net0' is empty. Run OCnet0_infer() and filter_OCnet0() first.")
  }
  if(!em.column %in% colnames(object@net0)){
    stop("The column '", em.column, "' was not found in 'object@net0'. ",
         "Set 'em.column' to the column holding the SE (usually 'SE').")
  }
  if( is.null(n_boot) || n_boot < 2 ){
    stop("The input 'n_boot' must be at least 2; 1000 is the default.")
  }
  if( !is.numeric(K) || length(K)!=1 || K <= 0 ){
    stop("The input 'K' must be one positive number.")
  }
  if( !is.numeric(N) || length(N)!=1 || N <= 0 ){
    stop("The input 'N' must be one positive number.")
  }
  if(!is.null(scMeta.list)){
    if( !is.list(scMeta.list) || is.null(names(scMeta.list)) ){
      stop("The input 'scMeta.list' must be a list of metabolite-by-cell matrices named with the organ names.")
    }
    unknown = setdiff(names(scMeta.list), object@organs)
    if(length(unknown) > 0){
      stop("These names in 'scMeta.list' are not organs of this object: ", paste(unknown, collapse = ", "))
    }
  }

  # sender and receiver organs of each direction
  dirs = c("forward", "backward", "self_organ1", "self_organ2")
  organ.map = list(forward = c(1, 2), backward = c(2, 1), self_organ1 = c(1, 1), self_organ2 = c(2, 2))

  # key of organ o in the seeds
  okey <- function(o){
    if(seed.key=="name"){
      return(.oc_name_key(object@organs[o]))
    }
    return(o)
  }

  ##############################################################################
  # the components of the pathways to test
  net.LS = list(character(0), character(0))
  net.DG = list(character(0), character(0))
  n.rows = 0
  for (dir in dirs) {
    for (d in object@net[[con.layer]][[dir]]) {
      if( is.null(dim(d)) || nrow(d)==0 ){ next }
      s.o = organ.map[[dir]][1]
      r.o = organ.map[[dir]][2]
      net.LS[[s.o]] = union(net.LS[[s.o]], d$LS)
      net.DG[[r.o]] = union(net.DG[[r.o]], c(d$Receptor, d[[em.column]], d$Target))
      n.rows = n.rows + nrow(d)
    }
  }
  if(n.rows==0){
    stop("'object@net' holds no pathways. Run filter_OCnet0() first.")
  }
  comps.RNA = list(unique(c(net.LS[[1]], net.DG[[1]])), unique(c(net.LS[[2]], net.DG[[2]])))

  ##############################################################################
  # 1. eCDF of each organ and each data source
  LS.all = unique(object@net0$LS)
  ecs = list()
  idents = list()
  for (o in 1:2) {
    if(is.null(scMeta.list)){
      scMeta = NULL
    }else{
      scMeta = scMeta.list[[object@organs[o]]]
    }
    ecs[[o]] = .oc_ls_ecdfs(object = object, o = o, con.layer = con.layer, LS.all = LS.all, scMeta = scMeta,
                            use.LSdata = use.LSdata, ties.method = ties.method, ecdf.type = ecdf.type,
                            verbose = verbose)
    idents[[o]] = fct_drop(factor(object@idents.list[[o]]))
  }

  # rows of each organ and data source over all the cells (computed once)
  prep.cache = new.env(parent = emptyenv())
  prep_organ <- function(o, src){
    key = paste(o, src, sep = "|")
    if(exists(key, envir = prep.cache, inherits = FALSE)){
      return(get(key, envir = prep.cache))
    }
    ec = ecs[[o]][[src]]
    P = NULL
    if(!is.null(ec)){
      if(src=="RNA"){
        comps = comps.RNA[[o]]
      }else{
        comps = net.LS[[o]]
      }
      P = .oc_prep_rows(ec, comps, intersect(ec$dimnames[[2]], names(idents[[o]])))
    }
    assign(key, P, envir = prep.cache)
    return(P)
  }

  ##############################################################################
  # 2. draws: each cell group is resampled once, and the null of each (organ, group size) is drawn once
  draw.cache = new.env(parent = emptyenv())

  # bootstrap of one group: list(obs, B, n.cell)
  boot_of <- function(o, src, group){
    key = paste("boot", o, src, group, sep = "|")
    if(exists(key, envir = draw.cache, inherits = FALSE)){
      return(get(key, envir = draw.cache))
    }
    gkey = NULL
    if(seed.key=="name"){
      gkey = .oc_name_key(group)
    }
    res = .oc_boot_one_group(ecs[[o]][[src]], prep_organ(o, src), idents[[o]], group, okey(o),
                             n_boot = n_boot, seed = seed, gkey = gkey)
    assign(key, res, envir = draw.cache)
    return(res)
  }

  # null of one organ and group size: [component x n_boot]
  null_of <- function(o, src, size){
    key = paste("null", o, src, size, sep = "|")
    if(exists(key, envir = draw.cache, inherits = FALSE)){
      return(get(key, envir = draw.cache))
    }
    Po = prep_organ(o, src)
    res = NULL
    if( !is.null(Po) && !is.null(Po$S) ){
      res = .oc_draw_means(Po, size = size, n_boot = n_boot, replace = FALSE,
                           seed = .oc_mix_seed(seed, okey(o), size, 2))
    }
    assign(key, res, envir = draw.cache)
    return(res)
  }

  # communication probability
  chat <- function(ls, r, em, tt){
    return(.oc_hill(ls*r, K, N) * .oc_hill(r*em, K, N) * .oc_hill(em*tt, K, N))
  }
  q = c((1-CI)/2, 1-(1-CI)/2)

  # for each receiver group: whether the lower bound of the bootstrap interval of each component is
  # above its mean eCDF over the whole organ (used for DG.CI.above)
  lb.cache = new.env(parent = emptyenv())
  above_bg <- function(o, group, rb){
    key = paste(o, group, sep = "|")
    if(exists(key, envir = lb.cache, inherits = FALSE)){
      return(get(key, envir = lb.cache))
    }
    res = NULL
    if(!is.null(rb)){
      Po = prep_organ(o, "RNA")
      lb = apply(rb$B, 1, quantile, probs = q[1], names = FALSE)
      bg = .oc_row_means(Po)[names(rb$obs)]
      res = lb > bg
      names(res) = names(rb$obs)
      # a component with the same value in all the cells of the organ is never above its mean
      # (lb and bg can then differ by a rounding error only)
      ckey = paste("const", o, sep = "|")
      if(!exists(ckey, envir = lb.cache, inherits = FALSE)){
        assign(ckey, Po$comp[.oc_const_rows(Po)], envir = lb.cache)
      }
      res[names(res) %in% get(ckey, envir = lb.cache)] = FALSE
    }
    assign(key, res, envir = lb.cache)
    return(res)
  }

  # mean or sd of each row (NA if the row has NA)
  rowstat <- function(M, f){
    return(apply(M, 1, function(z) if(anyNA(z)) NA_real_ else f(z)))
  }

  ##############################################################################
  # 3. each sender-receiver pair of each direction
  tab.rows = list()
  n.pairs = 0

  for (dir in dirs) {

    net.dir = object@net[[con.layer]][[dir]]
    if(length(net.dir)==0){ next }
    s.o = organ.map[[dir]][1]
    r.o = organ.map[[dir]][2]

    for (k in 1:length(net.dir)) {

      df = net.dir[[k]]
      if( is.null(dim(df)) || nrow(df)==0 ){ next }
      sg = as.character(df$Sender.group[1])
      rg = as.character(df$Receiver.group[1])
      nr = nrow(df)

      if(verbose){
        message("Direction '", dir, "': ", sg, " -> ", rg, " (", nr, " pathway(s))")
      }

      # LS: from the first data source that has it (RNA, scMeta, LSdata)
      LS.obs = rep(NA_real_, nr)
      LS.src = rep(NA_character_, nr)
      LSb = matrix(NA_real_, nr, n_boot)
      LSn = matrix(NA_real_, nr, n_boot)
      for (src in c("RNA", "scMeta", "LSdata")) {
        need = which(is.na(LS.obs))
        if(length(need)==0){ break }
        bt = boot_of(s.o, src, sg)
        if(is.null(bt)){ next }
        hit = match(df$LS[need], names(bt$obs))
        got = which(!is.na(hit))
        if(length(got)==0){ next }
        nl = null_of(s.o, src, bt$n.cell)
        rows = need[got]
        LS.obs[rows] = bt$obs[hit[got]]
        LSb[rows, ] = bt$B[hit[got], , drop = FALSE]
        LSn[rows, ] = nl[hit[got], , drop = FALSE]
        LS.src[rows] = src
      }

      # receptor, SE and target: from the receiver group (expression data)
      rb = boot_of(r.o, "RNA", rg)
      rn = NULL
      if(!is.null(rb)){
        rn = null_of(r.o, "RNA", rb$n.cell)
      }
      grab <- function(genes){
        out = list(obs = rep(NA_real_, nr), B = matrix(NA_real_, nr, n_boot), N = matrix(NA_real_, nr, n_boot))
        if(is.null(rb)){
          return(out)
        }
        hit = match(genes, names(rb$obs))
        ok = which(!is.na(hit))
        if(length(ok) > 0){
          out$obs[ok] = rb$obs[hit[ok]]
          out$B[ok, ] = rb$B[hit[ok], , drop = FALSE]
          out$N[ok, ] = rn[hit[ok], , drop = FALSE]
        }
        return(out)
      }
      R = grab(df$Receptor)
      EM = grab(df[[em.column]])
      TT = grab(df$Target)

      # observed, bootstrap and null scores
      obs = chat(LS.obs, R$obs, EM$obs, TT$obs)
      Sb = chat(LSb, R$B, EM$B, TT$B)
      Sn = chat(LSn, R$N, EM$N, TT$N)

      pfun <- function(Snull, ref){
        p = (1 + rowSums(Snull >= ref))/(n_boot + 1)
        p[is.na(obs)] = NA_real_
        return(p)
      }
      Obs = matrix(obs, nr, n_boot)

      # significance: the null scores against the observed score
      # (one-sided null: the other side keeps its observed value)
      p.send = pfun(chat(LSn, R$obs, EM$obs, TT$obs), Obs)
      p.recv = pfun(chat(LS.obs, R$N, EM$N, TT$N), Obs)
      if(null.model=="joint"){
        pv = pfun(Sn, Obs)
      }else{
        pv = pmax(p.send, p.recv)
      }

      # stability: null replicate b against bootstrap replicate b
      # (one-sided null: the other side keeps its bootstrap replicate)
      if(null.model=="joint"){
        bp = pfun(Sn, Sb)
      }else{
        bp = pmax(pfun(chat(LSn, R$B, EM$B, TT$B), Sb), pfun(chat(LSb, R$N, EM$N, TT$N), Sb))
      }

      ci = apply(Sb, 1, function(z) if(anyNA(z)) c(NA_real_, NA_real_) else quantile(z, q, names = FALSE))

      df$LS.source = LS.src
      df$LS.ecdf = LS.obs
      df$Receptor.ecdf = R$obs
      df[[paste0(em.column, ".ecdf")]] = EM$obs
      df$Target.ecdf = TT$obs
      ab = above_bg(r.o, rg, rb)
      if(is.null(ab)){
        df$DG.CI.above = NA_integer_
      }else{
        df$DG.CI.above = as.integer(ab[df$Receptor]) + as.integer(ab[df[[em.column]]]) + as.integer(ab[df$Target])
      }
      df$chatP.ecdf = obs
      df$chatP.ecdf.mean = rowstat(Sb, mean)
      df$chatP.ecdf.sd = rowstat(Sb, sd)
      df$chatP.ecdf.cv = df$chatP.ecdf.sd/df$chatP.ecdf.mean
      df$chatP.ecdf.CI.low = ci[1, ]
      df$chatP.ecdf.CI.high = ci[2, ]
      df$chatP.null.mean = rowstat(Sn, mean)
      df$chatP.null.sd = rowstat(Sn, sd)
      df$ecdf.pval.sender = p.send
      df$ecdf.pval.receiver = p.recv
      df$ecdf.pval = pv
      df$boot.pval = bp

      net.dir[[k]] = df
      n.pairs = n.pairs + 1
      tab.rows[[length(tab.rows) + 1]] = data.frame(dir = dir, list.index = k, row = 1:nr,
                                                    ecdf.pval = pv, stringsAsFactors = FALSE)
    }
    object@net[[con.layer]][[dir]] = net.dir
  }

  ##############################################################################
  # 4. adjust the p-values of all the tested pathways
  idx = do.call(rbind, tab.rows)
  idx$ecdf.pval.adj = stats::p.adjust(idx$ecdf.pval, method = p.adjust.method)
  tab.cols = c("Path", "LS", "LS_name", "category", "Receptor", em.column, "Target",
               "Sender.group", "Receiver.group", "LS.source", "LS.ecdf", "Receptor.ecdf",
               paste0(em.column, ".ecdf"), "Target.ecdf", "chatP.ecdf",
               "chatP.null.mean", "chatP.null.sd", "ecdf.pval.sender",
               "ecdf.pval.receiver", "ecdf.pval", "ecdf.pval.adj",
               "chatP.ecdf.mean", "chatP.ecdf.sd", "chatP.ecdf.cv",
               "chatP.ecdf.CI.low", "chatP.ecdf.CI.high", "boot.pval", "DG.CI.above")
  tab = list()
  for (dir in unique(idx$dir)) {
    net.dir = object@net[[con.layer]][[dir]]
    for (k in unique(idx$list.index[idx$dir == dir])) {
      sel = idx$dir == dir & idx$list.index == k
      df = net.dir[[k]]
      df$ecdf.pval.adj = idx$ecdf.pval.adj[sel][order(idx$row[sel])]
      net.dir[[k]] = df
      keep = intersect(tab.cols, colnames(df))
      tab[[length(tab) + 1]] = data.frame(dir = dir, df[, keep, drop = FALSE], stringsAsFactors = FALSE)
    }
    object@net[[con.layer]][[dir]] = net.dir
  }
  tab = do.call(rbind, tab)
  rownames(tab) = NULL

  # replicates
  reps = NULL
  if(isTRUE(keep.replicates)){
    reps = as.list(draw.cache)
    reps = reps[!unlist(lapply(reps, is.null))]
  }

  if(verbose){
    message("Done: ", format(nrow(tab), big.mark = ","), " pathway rows in ", n.pairs,
            " sender-receiver pair(s); ", sum(tab$ecdf.pval.adj <= 0.05, na.rm = TRUE),
            " with adjusted p <= 0.05 (", p.adjust.method, ").")
  }

  object@options$ecdf.pvalue = list(n_boot = n_boot, K = K, N = N, CI = CI,
                                    null.model = null.model,
                                    p.adjust.method = p.adjust.method,
                                    ecdf.type = ecdf.type, ties.method = ties.method,
                                    em.column = em.column, use.LSdata = use.LSdata, seed = seed,
                                    seed.key = seed.key,
                                    organs = object@organs[1:2], table = tab, replicates = reps)
  return(object)
}


#' @title Bootstrap and null replicates of one pathway
#' @description
#' Get the replicates of one pathway stored by cal_netchat_ecdf_pvalue (keep.replicates = TRUE).
#'
#' @param object an OrganChat object after cal_netchat_ecdf_pvalue (or cal_netchat_bootstrap).
#' @param path the pathway, as in the column 'Path' ("LS*R*SE*T").
#' @param sender.group the sender cell group.
#' @param receiver.group the receiver cell group.
#' @param dir the direction of comunication, "forward" by default. The input should be one of the following: 'forward', 'backward', 'self_organ1', or 'self_organ2'.
#' @param single.condition the input is TRUE by default.
#'
#' @return a 6 x n_boot matrix: bootstrap, null, null.sender, null.receiver, null.sender.boot and null.receiver.boot.
#' The observed score and the p-values are stored as attributes.
#' @export
Export_ecdf_replicates <- function(object,
                                   path,
                                   sender.group,
                                   receiver.group,
                                   dir = "forward",
                                   single.condition = TRUE) {

  object = .oc_se_compat(object)

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  pv = object@options$ecdf.pvalue
  if(is.null(pv)){
    stop("This object has not been through cal_netchat_ecdf_pvalue() yet.")
  }
  if(is.null(pv$replicates)){
    stop("The replicates were not kept. Re-run cal_netchat_ecdf_pvalue() with keep.replicates = TRUE.")
  }
  organ.map = list(forward = c(1, 2), backward = c(2, 1), self_organ1 = c(1, 1), self_organ2 = c(2, 2))
  if(!dir %in% names(organ.map)){
    stop("The input 'dir' should be 'forward', 'backward', 'self_organ1', or 'self_organ2'.")
  }
  s.o = organ.map[[dir]][1]
  r.o = organ.map[[dir]][2]

  # the table of this sender-receiver pair
  df = NULL
  for (d in object@net[[con.layer]][[dir]]) {
    if( is.null(dim(d)) || nrow(d)==0 ){ next }
    if( as.character(d$Sender.group[1]) == sender.group && as.character(d$Receiver.group[1]) == receiver.group ){
      df = d
      break
    }
  }
  i = NA
  if(!is.null(df)){
    i = match(path, df$Path)
  }
  if(is.na(i)){
    stop("Pathway '", path, "' was not found for ", sender.group, " -> ", receiver.group,
         " in direction '", dir, "'.")
  }
  if(is.na(df$LS.source[i])){
    stop("This pathway could not be scored (a component has no data).")
  }

  reps = pv$replicates
  sb = reps[[paste("boot", s.o, df$LS.source[i], sender.group, sep = "|")]]
  rb = reps[[paste("boot", r.o, "RNA", receiver.group, sep = "|")]]
  sn = reps[[paste("null", s.o, df$LS.source[i], sb$n.cell, sep = "|")]]
  rn = reps[[paste("null", r.o, "RNA", rb$n.cell, sep = "|")]]
  em = pv$em.column

  # score of the pathway from the sender (Bs) and receiver (Br) replicates
  one <- function(Bs, Br){
    ls = Bs[df$LS[i], ]
    r = Br[df$Receptor[i], ]
    e = Br[df[[em]][i], ]
    t = Br[df$Target[i], ]
    return(.oc_hill(ls*r, pv$K, pv$N) * .oc_hill(r*e, pv$K, pv$N) * .oc_hill(e*t, pv$K, pv$N))
  }
  B = ncol(sn)
  sobs = matrix(sb$obs, nrow = length(sb$obs), ncol = B, dimnames = list(names(sb$obs), NULL))
  robs = matrix(rb$obs, nrow = length(rb$obs), ncol = B, dimnames = list(names(rb$obs), NULL))
  M = rbind(bootstrap = one(sb$B, rb$B), null = one(sn, rn),
            null.sender = one(sn, robs), null.receiver = one(sobs, rn),
            null.sender.boot = one(sn, rb$B), null.receiver.boot = one(sb$B, rn))
  colnames(M) = paste0("rep", 1:ncol(M))
  attr(M, "observed") = df$chatP.ecdf[i]
  attr(M, "pval") = df$ecdf.pval[i]
  attr(M, "boot.pval") = df$boot.pval[i]
  return(M)
}
