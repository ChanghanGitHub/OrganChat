# Quantiles of every row of a sparse matrix S (gene-by-cell of one cluster), the same as
# apply(as.matrix(S), 1, quantile, probs = probs) (type 7) but much faster: the zeros are not expanded.
# The output is a gene-by-length(probs) matrix.
#
# Type 7: with the n values of a gene sorted, x(1) <= ... <= x(n), and r = 1 + (n - 1)*p,
#   Q(p) = x(lo) + (r - lo)*(x(hi) - x(lo)),  lo = floor(r), hi = ceiling(r).
# The sorted values of a gene are its negative values, then its zeros, then its positive values,
# so x(k) is found without sorting the zeros.
.oc_group_quantile7 <- function(S, probs) {

  ng = nrow(S)
  n = ncol(S)

  # non-zero values, sorted by gene and then by value
  S = as(S, "TsparseMatrix")
  keep = S@x != 0
  gene = S@i[keep]
  x = S@x[keep]
  o = order(gene, x)
  gene = gene[o]
  x = x[o]

  # for each gene: position of its first value in x (minus 1), number of negative values and of zeros
  n.nonzero = tabulate(gene + 1L, nbins = ng)
  first = c(0L, cumsum(n.nonzero))[seq_len(ng)]
  n.neg = tabulate(gene[x < 0] + 1L, nbins = ng)
  n.zero = n - n.nonzero

  # x(k) of every gene
  kth_value <- function(k){
    v = numeric(ng)                     # 0 if x(k) is one of the zeros
    neg = k <= n.neg                    # x(k) is the k-th negative value
    v[neg] = x[first[neg] + k]
    pos = k > n.neg + n.zero            # x(k) is a positive value
    v[pos] = x[first[pos] + (k - n.zero[pos])]
    return(v)
  }

  out = matrix(NA_real_, nrow = ng, ncol = length(probs))
  r = 1 + max(n - 1, 0) * probs
  lo = floor(r)
  hi = ceiling(r)
  for (j in 1:length(probs)) {
    q = kth_value(lo[j])
    if( r[j] > lo[j] ){
      # interpolation, written as in stats::quantile so that the results are identical
      x.hi = kth_value(hi[j])
      h = r[j] - lo[j]
      sel = x.hi != q
      q[sel] = (1 - h) * q[sel] + h * x.hi[sel]
    }
    out[, j] = q
  }

  return(out)
}


#' @title Calculate the mean expression level from a given expression matrix
#' @description
#' Calculate the mean expression level in each cluster based on the normalized expression matrix (gene-by-cell), for one condition.
#' The output is a data frame (gene-by-cluster).
#'
#' @param data normalized expression matrix (gene-by-cell).
#' @param celluse a char contains cell barcodes to be used to select cells.
#' @param geneuse a char contains gene symbols to be used to select genes.
#' @param idents a char of cluster labels to group the cells.
#' @param mean_method it is NULL by default and the trimean (0.25*Q1 + 0.5*Q2 + 0.25*Q3) will be calculated, which is more robust against noise.
#' If the input is "mean", then the arithmetic mean will be calculated.
#'
#' @importFrom forcats fct_drop
#' @importFrom stats quantile
#' @importFrom data.table setDT
#'
#' @return a data frame
#' @export
cal_meanExpr <- function(data,
                         celluse = NULL,
                         geneuse = NULL,
                         idents = NULL,
                         mean_method = NULL){

  if(length(geneuse)==0){
    stop("The input 'geneuse' is empty.")
  }

  # cluster label of each cell
  if( !all(celluse %in% names(idents)) ){
    stop("The cells in 'celluse' and the names of 'idents' do not match.")
  }
  group_label = as.character(fct_drop(idents[celluse]))

  # the clusters are sorted as in data.table (keyby)
  lab = unique(group_label)
  groups = sort(lab[!is.na(lab)], method = "radix")
  if(anyNA(lab)){
    groups = c(NA_character_, groups)
  }

  S = data[geneuse, celluse, drop = FALSE]

  if(is.null(mean_method)){
    # trimean, computed from the sparse matrix
    if(!inherits(S, "dgCMatrix")){
      S = as(as(as(as.matrix(S), "dMatrix"), "generalMatrix"), "CsparseMatrix")
    }
    if(anyNA(S@x)){
      stop("missing values and NaN's not allowed if 'na.rm' is FALSE")
    }
    q = c(.25, .5, .75)
    res = matrix(NA_real_, nrow = length(geneuse), ncol = length(groups))
    for (g in seq_along(groups)) {
      if(is.na(groups[g])){
        cols = which(is.na(group_label))
      }else{
        cols = which(group_label == groups[g])
      }
      Q = .oc_group_quantile7(S[, cols, drop = FALSE], q)
      res[, g] = 0.25*Q[, 1] + 0.5*Q[, 2] + 0.25*Q[, 3]
    }
    meanExpr.df = as.data.frame(res)
    rownames(meanExpr.df) = geneuse
  }else if(mean_method=="mean"){
    meanExpr.df = .oc_meanExpr_datatable(S, geneuse, group_label)
  }else{
    stop("The input 'mean_method' must be NULL (trimean) or \"mean\".")
  }

  colnames(meanExpr.df) = groups

  return(meanExpr.df)
}


# arithmetic mean of each gene in each cluster (data.table), for blocks of genes
.oc_meanExpr_datatable <- function(S, geneuse, group_label, block = 2000L) {

  out = list()
  n.block = ceiling(length(geneuse)/block)
  for (b in 1:n.block) {
    rows = ((b-1)*block + 1):min(b*block, length(geneuse))
    df1 = as.data.frame(t(as.matrix(S[rows, , drop = FALSE])))
    colnames(df1) = geneuse[rows]
    df1$group_label = group_label
    yy = setDT(df1)[, lapply(.SD, mean), keyby = group_label]
    out[[b]] = t(yy[, -1])
  }
  meanExpr.df = as.data.frame(do.call(rbind, out))
  rownames(meanExpr.df) = geneuse

  return(meanExpr.df)
}


# Helpers for scaling the LS data. The max are taken over all the tables scaled together:
# both organs (single condition), both organs in both conditions (CA_) or all organs in both conditions (MO_).
#   flux:    x > 0: x / max(release) * scale.max;  x < 0: x / max(|uptake|) * scale.max
#   amount:  x / max(|x|) * scale.max
#   RNA:     x / max(mean expression of all genes and clusters) * scale.max

# largest finite value of f(v), where v holds all the numeric values of a list of tables (NA if none)
.oc_scale_max <- function(tab.list, f = identity) {
  v = c()
  for (k in seq_along(tab.list)) {
    d = tab.list[[k]]
    if(is.data.frame(d)){
      d = d[unlist(lapply(d, is.numeric))]
    }
    v = c(v, as.vector(as.matrix(d)))
  }
  v = f(v)
  v = v[is.finite(v)]
  if(length(v)==0){
    return(NA_real_)
  }
  return(max(v))
}


# x / M * scale.max for all values ("all"), the positive values ("pos") or the negative values ("neg")
.oc_scale_values <- function(x, M, scale.max, which = "all") {
  if(which=="all"){
    k = rep(TRUE, length(x))
  }else if(which=="pos"){
    k = !is.na(x) & x > 0
  }else{
    k = !is.na(x) & x < 0
  }
  x[k] = x[k]/M*scale.max
  return(x)
}

# scale the numeric columns of a data frame (or a matrix)
.oc_scale_table <- function(d, M, scale.max, which = "all") {
  if(is.data.frame(d)){
    for (j in seq_along(d)) {
      if(is.numeric(d[[j]])){
        d[[j]] = .oc_scale_values(d[[j]], M, scale.max, which)
      }
    }
  }else{
    d[] = .oc_scale_values(d, M, scale.max, which)
  }
  return(d)
}

# scale a list of metabolite tables together; by.direction = TRUE for flux (release and uptake
# separately), FALSE for amount
.oc_scale_flux <- function(tab.list, scale.max, by.direction = TRUE) {

  if(is.null(scale.max)){
    return(tab.list)
  }

  if(isTRUE(by.direction)){
    m.pos = .oc_scale_max(tab.list, function(v) v[!is.na(v) & v > 0])
    m.neg = .oc_scale_max(tab.list, function(v) -v[!is.na(v) & v < 0])
    if( is.na(m.pos) & is.na(m.neg) ){
      warning("The metabolite data have no non-zero value; they were not scaled.")
      return(tab.list)
    }
    for (k in seq_along(tab.list)) {
      if(!is.na(m.pos)){
        tab.list[[k]] = .oc_scale_table(tab.list[[k]], m.pos, scale.max, "pos")
      }
      if(!is.na(m.neg)){
        tab.list[[k]] = .oc_scale_table(tab.list[[k]], m.neg, scale.max, "neg")
      }
    }
  }else{
    M = .oc_scale_max(tab.list, abs)
    if( is.na(M) || M==0 ){
      warning("The metabolite data have no non-zero value; they were not scaled.")
      return(tab.list)
    }
    for (k in seq_along(tab.list)) {
      tab.list[[k]] = .oc_scale_table(tab.list[[k]], M, scale.max, "all")
    }
  }

  return(tab.list)
}

# common denominator of the RNA data: the largest mean expression (NA if it is not positive)
.oc_rna_denominator <- function(ref.list) {
  M = .oc_scale_max(ref.list)
  if( is.na(M) || M<=0 ){
    warning("The largest mean expression is not positive; the expression data were not scaled.")
    return(NA_real_)
  }
  return(M)
}


# put the scMeta inputs into a list with one element per organ
.oc_scMeta_inputs <- function(object, scMeta.data, organ.name, idents, conditions.label = NULL) {

  # one matrix (one organ) or a list of matrices (several organs)
  if( is.list(scMeta.data) & !is.data.frame(scMeta.data) ){
    dat = scMeta.data
  }else{
    dat = list(scMeta.data)
  }
  if( is.list(idents) & !is.data.frame(idents) ){
    id = idents
  }else{
    id = list(idents)
  }
  if(is.null(conditions.label)){
    cl = vector("list", length(dat))
  }else if( is.list(conditions.label) & !is.data.frame(conditions.label) ){
    cl = conditions.label
  }else{
    cl = list(conditions.label)
  }

  if(is.null(organ.name)){ organ.name = names(dat) }
  if( is.null(organ.name) || length(organ.name)!=length(dat) ){
    stop("Must specify the organ name of every scMeta.data matrix ('organ.name').")
  }
  if(!all(organ.name %in% object@organs)){
    stop("The organ names must be among the organs of the object: ", paste(object@organs, collapse = ", "), ".")
  }
  if(anyDuplicated(organ.name)){
    stop("Each organ can be given only once.")
  }
  if(length(id)!=length(dat)){
    stop("'idents' must have one entry per scMeta.data matrix.")
  }
  if(length(cl)!=length(dat)){
    stop("'conditions.label' must have one entry per scMeta.data matrix.")
  }

  inp = list()
  for (k in seq_along(dat)) {
    inp[[k]] = list(organ = organ.name[k], data = dat[[k]], idents = id[[k]], conditions = cl[[k]])
  }
  return(inp)
}

# cluster means of the metabolite matrix of one organ
.oc_scMeta_means <- function(object, organ.name, data, idents, mean_method) {

  if(is.data.frame(data)){ data = as.matrix(data) }
  if( !(is.matrix(data) | methods::is(data, "Matrix")) ){
    stop("'scMeta.data' must be a metabolite-by-cell matrix.")
  }

  idents = fct_drop(factor(idents))
  x = setdiff( levels(idents), levels(object@idents.list[[organ.name]]) )
  if( length(x)>0 ){
    stop("The cell clusters in the scMETA.data and the object@data.list$organ.name must be the same.")
  }else{
    idents = factor(idents, levels = levels(object@idents.list[[organ.name]]) )
  }

  if (!identical(names(idents), colnames(data))) {
    warning("The cell barcodes in 'idents' is different from those in the used data matrix.
              We now simply assign the colnames in the data matrix to the names of 'idents'!")
    names(idents) <- colnames(data)
  }

  meanExpr.df = cal_meanExpr(data = data,
                             celluse = names(idents),
                             geneuse = rownames(data),
                             idents = idents,
                             mean_method = mean_method)
  return(meanExpr.df)
}

# warning when the scMeta data of only some organs are given
.oc_scMeta_partial <- function(object, organs, scale.max) {
  if( !is.null(scale.max) & !all(object@organs %in% organs) ){
    warning("scMeta data were given for ", paste(organs, collapse = ", "), " only, so they are scaled with a ",
            "denominator over these organ(s) only. Give the data of all organs in one call (as lists) so that ",
            "the organs share one denominator and their values can be compared.")
  }
}

# add the new LS data to object@LSdata[[con.layer]][[organ]]
.oc_write_LS <- function(object, con.layer, organ, data.new) {
  if(nrow(object@LSdata[[con.layer]][[organ]])==0){
    object@LSdata[[con.layer]][[organ]] = data.new
  }else if( length( setdiff(colnames(object@LSdata[[con.layer]][[organ]]), colnames(data.new)) )==0 ){
    data.new = data.new[ setdiff(rownames(data.new), rownames(object@LSdata[[con.layer]][[organ]])) , colnames(object@LSdata[[con.layer]][[organ]])]
    object@LSdata[[con.layer]][[organ]] = rbind(object@LSdata[[con.layer]][[organ]], data.new)
  }else{
    warning("The colnames of the existing and new data frames are not identical, skip the new data frame.")
  }
  return(object)
}


#' @title Calculate the mean expression level from single-cell metabolite data
#' @description
#' If single-cell metabolite data is available, then this function can be applied to calculate the
#' average metabolite amount (or flux) in each cell cluster, for one condition. The input must be the normalized matrix.
#' The data of both organs should be given in one call (as lists), so that they are scaled together.
#'
#' @param object an OrganChat object
#' @param scMeta.data normalized metabolite matrix (metabolite-by-cell) of one organ, or a list of matrices (one per organ).
#' @param organ.name the organ name of each matrix; it can be NULL if scMeta.data is a list named by the organs.
#' @param idents the cluster labels of the cells; a list (one per organ) if scMeta.data is a list.
#' @param mean_method it is NULL by default and the trimean will be calculated (which is more robust against noise).
#' If the input is "mean", then the arithmetic mean will be calculated.
#' @param scale.max the maximum value used to scale the data, which is 10 by default. No scaling will be performed if the input is NULL.
#' @param type for metabolite data, OrganChat accepts two types of measurements, "amount" and "flux". The default type is "amount",
#' which means the data should be non-negative values. The "flux" data may have both negative (uptake) and positive (release) values.
#' The flux is scaled by the largest release (positive values) and the largest uptake (negative values) separately.
#' @param single.condition the input is TRUE by default.
#'
#' @importFrom forcats fct_drop
#'
#' @return an OrganChat object
#' @export
cal_scMeta.bygroup <- function(object,
                               scMeta.data,
                               organ.name = NULL,
                               idents = NULL,
                               mean_method = NULL,
                               scale.max = 10,
                               type = "amount",
                               single.condition = TRUE){

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  # check the input 'type'
  if(is.null(type)){ type = "amount" }
  if( !type %in% c("amount", "flux") ){
    stop("The input 'type' must be either 'amount' or 'flux'.")
  }

  # one element per organ
  inp = .oc_scMeta_inputs(object, scMeta.data, organ.name, idents)

  # mean values in each cluster
  organs = c()
  tabs = list()
  for (k in 1:length(inp)) {
    organs[k] = inp[[k]]$organ
    tabs[[k]] = .oc_scMeta_means(object, inp[[k]]$organ, inp[[k]]$data, inp[[k]]$idents, mean_method)
  }

  # scale all the organs together
  .oc_scMeta_partial(object, organs, scale.max)
  tabs = .oc_scale_flux(tabs, scale.max = scale.max, by.direction = (type == "flux"))

  # merge the data
  for (k in 1:length(inp)) {
    data.new = tabs[[k]]
    data.new$Type = type
    object = .oc_write_LS(object, con.layer, organs[k], data.new)
  }

  return(object)
}


#' @title Calculate the mean expression level from single-cell transcriptomics data
#' @description
#' Single-cell transcriptomics data of two organs are requested to perform OOC. This function can be applied to
#' calculate the average gene expression of the long-range signals (LS) and downstream genes (DG) in each cell cluster, respectively (for both organs under one condition).
#' The LS and DG will be inferred using the corresponding OrganChatDB.
#' The outputs will be stored in "Object - LSdata/DGdata - organ".
#'
#' @param object an OrganChat object
#' @param DB the OrganChatDB used in the analysis, OrganChatDB_mouse (default) or OrganChatDB_human.
#' @param mean_method it is NULL by default and the trimean will be calculated (which is more robust against noise).
#' If the input is "mean", then the arithmetic mean will be calculated.
#' @param scale.max the maximum value used to scale the LS data, which is 10 by default. No scaling will be performed if the input is NULL.
#' Both organs are scaled by the same value, the largest mean expression over all genes and clusters of the two organs.
#' @param single.condition the input is TRUE by default.
#' @param scale.DG whether to scale the DG data in the same way as the LS data, FALSE by default.
#'
#' @importFrom forcats fct_drop
#'
#' @return an OrganChat object
#' @export
cal_scRNA.bygroup <- function(object,
                              DB = OrganChat::OrganChatDB_mouse,
                              mean_method = NULL,
                              scale.max = 10,
                              single.condition = TRUE,
                              scale.DG = FALSE){

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  # get the LS names from the DB
  LS.list = unique(DB[[1]]$from)

  # mean expression of all the genes in each cluster, for both organs
  meanExpr.list = list()
  for (i in 1:2) {
    idents.select = object@idents.list[[i]]
    data.select = object@data.list[[i]]
    meanExpr.list[[i]] = cal_meanExpr(data = data.select,
                                      celluse = names(idents.select),
                                      geneuse = rownames(data.select),
                                      idents = idents.select,
                                      mean_method = mean_method)
  }

  # the same scaling value for both organs
  M = NA
  if(!is.null(scale.max)){
    M = .oc_rna_denominator(meanExpr.list)
  }

  for (i in 1:2) {

    organ.select = object@organs[i]

    meanExpr.df = meanExpr.list[[i]]
    if(!is.na(M)){
      meanExpr.df = .oc_scale_table(meanExpr.df, M, scale.max)
    }

    # DG data
    if(isTRUE(scale.DG)){
      object@DGdata[[1]][[organ.select]] = meanExpr.df
    }else{
      object@DGdata[[1]][[organ.select]] = meanExpr.list[[i]]
    }

    # find the matched LS (it may be empty)
    meanExpr.LS = meanExpr.df[rownames(meanExpr.df) %in% LS.list, , drop = FALSE]

    if( nrow(meanExpr.LS)>0 ){

      # merge
      data.new = meanExpr.LS
      data.new$Type = "amount"

      if(nrow(object@LSdata[[con.layer]][[organ.select]])==0){
        object@LSdata[[con.layer]][[organ.select]] = data.new
      }else if( length( setdiff(colnames(object@LSdata[[con.layer]][[i]]), colnames(data.new)) )==0 ){
        data.new = data.new[ setdiff(rownames(data.new), rownames(object@LSdata[[con.layer]][[i]])) , colnames(object@LSdata[[con.layer]][[i]])]
        object@LSdata[[con.layer]][[i]] = rbind(object@LSdata[[con.layer]][[i]], data.new)
      }else{
        warning("The colnames of the existing and new data frames are not identical, skip the new data frame.")
      }
    }

  }

  return(object)
}


#' @title Merge existing cluster-level metabolite amount/flux data
#' @description
#' If the metabolite amount/flux data for both organs are ready, and are not calculated using th cal_scMeta.bygroup function,
#' they can still be integrated into the OrganChat object using this function.
#' This is usually because when single-cell metabolite data is unavailable, then the metabolite flux data can be inferred via METAFlux using OrganChat built-in modules.
#' Note the metabolites are only considered as the LS, the outputs will be stored in "Object - LSdata - organ".
#'
#' @param object an OrganChat object
#' @param metabolitedata.list a list of metabolite data (average amount/flux for each cluster) for two organs
#' @param scale.max the maximum value used to scale the data, which is 10 by default. No scaling will be performed if the input is NULL.
#' The two organs are scaled together. For flux data, the release (positive values) and the uptake (negative values)
#' are scaled by their own maximum; for amount data, all values are scaled by the maximum absolute value.
#' @param type for metabolite data, OrganChat accepts two types of measurements, "amount" and "flux". The default type is "amount",
#' which means the data should be non-negative values. The "flux" data may have both negative (uptake) and positive (release) values.
#' @param single.condition the input is TRUE by default.
#'
#' @return an OrganChat object
#' @export
merge_metabolite.bygroup <- function(object,
                                     metabolitedata.list = NULL,
                                     scale.max = 10,
                                     type = "flux",
                                     single.condition = TRUE){

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  # check the input 'type'
  if(is.null(type)){ type = "amount" }
  if( !type %in% c("amount", "flux") ){
    stop("The input 'type' must be either 'amount' or 'flux'.")
  }

  if( length(metabolitedata.list)!=2 ){
    stop("The input 'metabolitedata.list' should have two data frames representing the flux data of the two organs.")
  }

  # scale the data of both organs together
  if(!is.null(scale.max)){
    metabolitedata.list = .oc_scale_flux(metabolitedata.list, scale.max = scale.max,
                                         by.direction = (type == "flux"))
  }

  # merge the data
  for (i in 1:2) {

    data.new = metabolitedata.list[[i]]
    data.new$Type = type

    if(nrow(object@LSdata[[con.layer]][[i]])==0){
      object@LSdata[[con.layer]][[i]] = data.new
    }else if( length( setdiff(colnames(object@LSdata[[con.layer]][[i]]), colnames(data.new)) )==0 ){
      data.new = data.new[ setdiff(rownames(data.new), rownames(object@LSdata[[con.layer]][[i]])) , colnames(object@LSdata[[con.layer]][[i]])]
      object@LSdata[[con.layer]][[i]] = rbind(object@LSdata[[con.layer]][[i]], data.new)
    }else{
      warning("The colnames of the existing and new data frames are not identical, skip the new data frame.")
    }
  }

  return(object)
}


#' @title LS-R-SE-T pathway inference
#' @description
#' Infer LS-R-SE-T pathways using OrganChatDB, pathways with duplicated genes will be removed.
#' The output will be a data frame and stored in "Object - net0".
#'
#' @param object an OrganChat object
#' @param DB the OrganChatDB used in the analysis, OrganChatDB_mouse (default) or OrganChatDB_human.
#' @param LS the list of LS used for inferring the pathways, the input is NULL by default, which means all will be used
#' @param receptor the list of Receptor used for inferring the pathways, the input is NULL by default, which means all will be used
#' @param se the list of signaling effectors (SE) used for inferring the pathways, the input is NULL by default, which means all will be used
#' @param target  the list of Target used for inferring the pathways, the input is NULL by default, which means all will be used
#' @param single.condition the input is TRUE by default.
#' @param hmdb_dictionary OrganChat-provided database matching "metabolite name" and the HMDB ID.
#' @param tf the former name of 'se', still accepted.
#'
#' @importFrom forcats fct_drop
#' @importFrom dplyr inner_join join_by
#'
#' @return a data frame
#' @export
OCnet0_infer <- function(object,
                         DB = OrganChat::OrganChatDB_mouse,
                         LS = NULL,
                         receptor = NULL,
                         se = NULL,
                         target = NULL,
                         single.condition = TRUE,
                         hmdb_dictionary = OrganChat::OrganChatDB_hmdb_dictionary,
                         tf = NULL){

  object = .oc_se_compat(object)

  if(!is.null(tf)){
    if(is.null(se)){ se = tf }
    message("The argument 'tf' is now called 'se' (signaling effector); please use 'se'.")
  }

  # "FALSE" is designed mainly for the CAOC
  if( isTRUE(single.condition) ){
    con.layer = 1
    LS.list <- intersect( rownames(object@LSdata[[con.layer]][[1]]), rownames(object@LSdata[[con.layer]][[2]]) )
    DG.list <- intersect( rownames(object@DGdata[[con.layer]][[1]]), rownames(object@DGdata[[con.layer]][[2]]) )
  }else{
    LS.list <- intersect( rownames(object@LSdata[[1]][[1]]), rownames(object@LSdata[[1]][[2]]) )
    LS.list <- intersect( LS.list, intersect(rownames(object@LSdata[[2]][[1]]), rownames(object@LSdata[[2]][[2]])) )
    DG.list <- intersect( rownames(object@DGdata[[1]][[1]]), rownames(object@DGdata[[1]][[2]]) )
    DG.list <- intersect( DG.list, intersect(rownames(object@DGdata[[2]][[1]]), rownames(object@DGdata[[2]][[2]])) )
  }

  if( is.null(LS.list) ){
    stop("No shared long-range signal (LS) was found")
  }

  if( is.null(DG.list) ){
    stop("No down-stream gene (DG) was found")
  }

  name.list <- unique(c(LS.list, DG.list))

  # filter the database
  Role <- c("LS", "Receptor", "SE", "Target")

  DB[[1]] = DB[[1]][ (DB[[1]]$from %in% name.list)&(DB[[1]]$to %in% name.list) , c("from", "to", "category", "id")]
  colnames(DB[[1]])[1:2] <- c(Role[1], Role[2])

  for (i in 2:3) {
    DB[[i]] = DB[[i]][ (DB[[i]]$from %in% name.list)&(DB[[i]]$to %in% name.list) , 1:2]
    colnames(DB[[i]]) <- c(Role[i], Role[i+1])
  }

  SigPath <- inner_join(DB[[1]], DB[[2]], by = join_by(Receptor), multiple = "all", relationship = "many-to-many")
  SigPath <- inner_join(SigPath, DB[[3]], by = join_by(SE), multiple = "all", relationship = "many-to-many")

  if(!is.null(receptor)){
    SigPath <- SigPath[ (SigPath$Receptor %in% receptor) , ]
  }

  if(!is.null(se)){
    SigPath <- SigPath[ (SigPath$SE %in% se) , ]
  }

  if(!is.null(target)){
    SigPath <- SigPath[ (SigPath$Target %in% target) , ]
  }

  if(nrow(SigPath)==0){
    stop("No signal network inferred")
  }

  SigPath = SigPath[ , c("LS", "Receptor", "SE", "Target", "category", "id")]

  # remove pathways with duplicated genes (NA is treated as equal to NA)
  same <- function(a, b){
    a = as.character(a)
    b = as.character(b)
    return( (!is.na(a) & !is.na(b) & a == b) | (is.na(a) & is.na(b)) )
  }
  dup = same(SigPath$LS, SigPath$Receptor) | same(SigPath$LS, SigPath$SE) | same(SigPath$LS, SigPath$Target) |
    same(SigPath$Receptor, SigPath$SE) | same(SigPath$Receptor, SigPath$Target) | same(SigPath$SE, SigPath$Target)
  SigPath = SigPath[!dup, c("LS", "Receptor", "SE", "Target", "category", "id")]
  SigPath = SigPath[!duplicated(SigPath), ]

  SigPath$Path <- paste(SigPath$LS, SigPath$Receptor, SigPath$SE, SigPath$Target, sep="*")
  SigPath <- SigPath[!duplicated(SigPath$Path), ]

  if(nrow(SigPath)==0){
    stop("No signal network inferred")
  }

  # find the metabolite name (the first name of each ID in the dictionary; the LS itself if not found)
  dict.id = hmdb_dictionary[[1]]
  dict.name = hmdb_dictionary[[2]]
  first = !duplicated(dict.id)
  LS_name = dict.name[first][ match(SigPath$LS, dict.id[first]) ]
  LS_name[is.na(LS_name)] = SigPath$LS[is.na(LS_name)]
  SigPath$LS_name = LS_name
  rownames(SigPath) <- NULL

  object@net0 <- SigPath

  return(object)
}


#' @title LS-R-SE-T pathway filtering (for one direction)
#' @description
#' Filter the 'net0' by removing lowly/zero expressed LS & DG for one direction, one condition.
#' The output will be a list of data frames for cluster-cluster communications.
#'
#' @param object an OrganChat object
#' @param cutoff_value a vector of 4 cutoff values for LS, R, SE, T, respectively.
#' @param dir the direction of comunication to analyze, The input should be one of the following: 'forward', 'backward', 'self_organ1', or 'self_organ2'.
#' @param single.condition the input is TRUE by default.
#'
#' @importFrom forcats fct_drop
#'
#' @return a list
#' @export
filter_OCnet0_onedir <- function(object, cutoff_value = NULL, dir = NULL, single.condition = TRUE){
  object = .oc_se_compat(object)

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  # check input 'dir'
  if( dir!="forward" & dir!="backward" & dir!="self_organ1" & dir!="self_organ2"){
    stop("The input 'dir' should be 'forward', 'backward', 'self_organ1', or 'self_organ2'.")
  }

  # check input 'cutoff_value'
  if(is.null(cutoff_value)){ cutoff_value = c(0,0,0,0) }
  if( length(cutoff_value)!=4 ){
    stop("The input 'cutoff_value' should be a 1x4 vector.")
  }

  # save the results
  net.list <- list()

  # assign organs & cluster labels based on the direction
  if( dir=="forward" ){
    S.organ <- object@organs[1] # from organ1 (Metabolite) to organ2 (RNA)
    R.organ <- object@organs[2]
  } else if( dir=="backward" ){
    S.organ <- object@organs[2] # from organ2 (Metabolite) to organ1 (RNA)
    R.organ <- object@organs[1]
  } else if( dir=="self_organ1" ){
    S.organ <- object@organs[1]
    R.organ <- object@organs[1]
  } else if( dir=="self_organ2" ){
    S.organ <- object@organs[2]
    R.organ <- object@organs[2]
  }
  S.group <- levels(object@idents.list[[S.organ]])
  R.group <- levels(object@idents.list[[R.organ]])

  k = 1
  name = c()

  if( dir %in% c("forward", "backward") ){
    for (i in 1:length(S.group)) {
      for (j in 1:length(R.group)) {
        # sender and receiver groups
        sender = S.group[i]
        receiver = R.group[j]

        # LS data for the sender and receiver groups
        LSdata.s = data.frame(LS = rownames(object@LSdata[[con.layer]][[S.organ]]),
                              LS.value_s = object@LSdata[[con.layer]][[S.organ]][ , sender],
                              Type_s =  object@LSdata[[con.layer]][[S.organ]][ , "Type"])

        LSdata.r = data.frame(LS = rownames(object@LSdata[[con.layer]][[R.organ]]),
                              LS.value_r = object@LSdata[[con.layer]][[R.organ]][ , receiver],
                              Type_r =  object@LSdata[[con.layer]][[R.organ]][ , "Type"])

        LSdata.df <- inner_join(LSdata.s, LSdata.r, by = join_by(LS), relationship = "many-to-many")

        # for flux data, sender--release, receiver--uptake
        LSdata.flux <- LSdata.df[ LSdata.df$Type_s == "flux" & LSdata.df$Type_r == "flux" &
                                    LSdata.df$LS.value_s > 0 & LSdata.df$LS.value_r < 0 , ]
        LSdata.amount <- LSdata.df[ LSdata.df$Type_s == "amount" & LSdata.df$Type_r == "amount", ]

        if( nrow(LSdata.flux)==0 & nrow(LSdata.amount)==0 ){
          net.list[[k]] = list()
          name = c(name, paste0(sender,"_to_", receiver))
          k = k+1
          next
        }

        if( nrow(LSdata.flux)>0 & nrow(LSdata.amount)>0 ){
          LSdata.df = rbind(LSdata.flux, LSdata.amount)
        }else if( nrow(LSdata.flux)>0 ){
          LSdata.df = LSdata.flux
        }else if( nrow(LSdata.amount)>0 ){
          LSdata.df = LSdata.amount
        }

        LSdata.df$LS.value = LSdata.df$LS.value_s - LSdata.df$LS.value_r
        LSdata.df = LSdata.df[ , c("LS", "LS.value")]

        LSdata.df <- LSdata.df[ LSdata.df$LS.value >= cutoff_value[1] , ] # nrow can be 0

        if( nrow(LSdata.df)==0 ){
          net.list[[k]] = list()
          name = c(name, paste0(sender,"_to_", receiver))
          k = k+1
          next
        }

        # expression data for the R, TF, T in the receiver group
        DGdata <- data.frame(DG = rownames(object@DGdata[[con.layer]][[R.organ]]),
                             Value = object@DGdata[[con.layer]][[R.organ]][ , receiver])
        DGdata.r <- DGdata[ DGdata$Value >= cutoff_value[2] , ]
        DGdata.se <- DGdata[ DGdata$Value >= cutoff_value[3] , ]
        DGdata.t <- DGdata[ DGdata$Value >= cutoff_value[4] , ]

        if( nrow(DGdata.r)==0 | nrow(DGdata.se)==0 | nrow(DGdata.t)==0 ){
          net.list[[k]] = list()
          name = c(name, paste0(sender,"_to_", receiver))
          k = k+1
          next
        }

        colnames(DGdata.r) = c("Receptor", "Receptor.value")
        colnames(DGdata.se) = c("SE", "SE.value")
        colnames(DGdata.t) = c("Target", "Target.value")

        # filter the net0
        net.filtered <- object@net0
        net.filtered$Sender.group <- sender
        net.filtered$Receiver.group <- receiver
        net.filtered <- net.filtered[ net.filtered$LS %in% LSdata.df$LS &
                                        net.filtered$Receptor %in% DGdata.r$Receptor &
                                        net.filtered$SE %in% DGdata.se$SE &
                                        net.filtered$Target %in% DGdata.t$Target , ]
        # combine net.filtered and the data
        net.filtered <- left_join(net.filtered, LSdata.df, by = join_by(LS), relationship = "many-to-many")
        net.filtered <- left_join(net.filtered, DGdata.r, by = join_by(Receptor), relationship = "many-to-many")
        net.filtered <- left_join(net.filtered, DGdata.se, by = join_by(SE), relationship = "many-to-many")
        net.filtered <- left_join(net.filtered, DGdata.t, by = join_by(Target), relationship = "many-to-many")

        # add the data frame to the object
        net.filtered = net.filtered[!duplicated(net.filtered), ]
        net.list[[k]] = net.filtered
        name = c(name, paste0(sender,"_to_", receiver))
        k = k+1
      }
    }
  }else if( dir %in% c("self_organ1", "self_organ2") ){
    for (i in 1:length(S.group)) {
      for (j in 1:length(R.group)) {
        # sender and receiver groups
        sender = S.group[i]
        receiver = R.group[j]

        # LS data for the sender and receiver groups
        LSdata.s = data.frame(LS = rownames(object@LSdata[[con.layer]][[S.organ]]),
                              LS.value_s = object@LSdata[[con.layer]][[S.organ]][ , sender],
                              Type_s =  object@LSdata[[con.layer]][[S.organ]][ , "Type"])
        LSdata.df = LSdata.s
        # for flux data, sender--release, receiver--0
        LSdata.flux <- LSdata.df[ LSdata.df$Type_s == "flux" & LSdata.df$LS.value_s > 0, ]
        LSdata.amount <- LSdata.df[ LSdata.df$Type_s == "amount", ]

        if( nrow(LSdata.flux)==0 & nrow(LSdata.amount)==0 ){
          net.list[[k]] = list()
          name = c(name, paste0(sender,"_to_", receiver))
          k = k+1
          next
        }

        if( nrow(LSdata.flux)>0 & nrow(LSdata.amount)>0 ){
          LSdata.df = rbind(LSdata.flux, LSdata.amount)
        }else if( nrow(LSdata.flux)>0 ){
          LSdata.df = LSdata.flux
        }else if( nrow(LSdata.amount)>0 ){
          LSdata.df = LSdata.amount
        }

        LSdata.df$LS.value = LSdata.df$LS.value_s - 0
        LSdata.df = LSdata.df[ , c("LS", "LS.value")]

        LSdata.df <- LSdata.df[ LSdata.df$LS.value >= cutoff_value[1] , ] # nrow can be 0

        if( nrow(LSdata.df)==0 ){
          net.list[[k]] = list()
          name = c(name, paste0(S.organ, "_", sender,"_to_", receiver))
          k = k+1
          next
        }

        # expression data for the R, TF, T in the receiver group
        DGdata <- data.frame(DG = rownames(object@DGdata[[con.layer]][[R.organ]]),
                             Value = object@DGdata[[con.layer]][[R.organ]][ , receiver])
        DGdata.r <- DGdata[ DGdata$Value >= cutoff_value[2] , ]
        DGdata.se <- DGdata[ DGdata$Value >= cutoff_value[3] , ]
        DGdata.t <- DGdata[ DGdata$Value >= cutoff_value[4] , ]

        if( nrow(DGdata.r)==0 | nrow(DGdata.se)==0 | nrow(DGdata.t)==0 ){
          net.list[[k]] = list()
          name = c(name, paste0(S.organ, "_", sender,"_to_", receiver))
          k = k+1
          next
        }

        colnames(DGdata.r) = c("Receptor", "Receptor.value")
        colnames(DGdata.se) = c("SE", "SE.value")
        colnames(DGdata.t) = c("Target", "Target.value")

        # filter the net0
        net.filtered <- object@net0
        net.filtered$Sender.group <- sender
        net.filtered$Receiver.group <- receiver
        net.filtered <- net.filtered[ net.filtered$LS %in% LSdata.df$LS &
                                        net.filtered$Receptor %in% DGdata.r$Receptor &
                                        net.filtered$SE %in% DGdata.se$SE &
                                        net.filtered$Target %in% DGdata.t$Target , ]
        # combine net.filtered and the data
        net.filtered <- left_join(net.filtered, LSdata.df, by = join_by(LS), relationship = "many-to-many")
        net.filtered <- left_join(net.filtered, DGdata.r, by = join_by(Receptor), relationship = "many-to-many")
        net.filtered <- left_join(net.filtered, DGdata.se, by = join_by(SE), relationship = "many-to-many")
        net.filtered <- left_join(net.filtered, DGdata.t, by = join_by(Target), relationship = "many-to-many")

        # add the data frame to the object
        net.filtered = net.filtered[!duplicated(net.filtered), ]
        net.list[[k]] = net.filtered
        name = c(name, paste0(S.organ, "_", sender,"_to_", receiver))
        k = k+1
      }
    }
  }

  names(net.list) <- name
  return(net.list)
}


#' @title LS-R-SE-T pathway filtering for all directions
#' @description
#' Filter the 'net0' by removing lowly/zero expressed LS & DG for all four directions, one condition.
#' The output will be stored under "object - net".
#'
#' @param object an OrganChat object
#' @param cutoff_value a vector of 4 cutoff values for LS, R, SE, T, respectively.
#' @param single.condition the input is TRUE by default.
#'
#' @return an OrganChat object
#' @export
filter_OCnet0 <- function(object, cutoff_value = NULL, single.condition = TRUE){
  object = .oc_se_compat(object)

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  object@net[[con.layer]][[1]] = filter_OCnet0_onedir(object, cutoff_value = cutoff_value,
                                                      dir = "forward", single.condition = single.condition)
  object@net[[con.layer]][[2]] = filter_OCnet0_onedir(object, cutoff_value = cutoff_value,
                                                      dir = "backward", single.condition = single.condition)
  object@net[[con.layer]][[3]] = filter_OCnet0_onedir(object, cutoff_value = cutoff_value,
                                                      dir = "self_organ1", single.condition = single.condition)
  object@net[[con.layer]][[4]] = filter_OCnet0_onedir(object, cutoff_value = cutoff_value,
                                                      dir = "self_organ2", single.condition = single.condition)
  names(object@net[[con.layer]]) <- c("forward", "backward", "self_organ1", "self_organ2")
  return(object)
}


#' @title Remove the receptors activated by non-LS signals
#' @description
#' (Optional step) Remove the receptors (and the associated LS-T pathways) that: (1) they can be activated by the ligands outside
#' the OrganChatDB, based on other ligand-receptor sources such as CellChatDB; (2) these ligands are recorded in the data and highly expressed.
#' The additional ligand-receptor database is need (LRDB) to perform this step.
#'
#' @param object an OrganChat object
#' @param DB the OrganChatDB used in the analysis: \code{OrganChatDB_mouse} (default) or
#' \code{OrganChatDB_human}, both shipped with the package.
#' @param LRDB an additional ligand-receptor database, such as CellChatDB, should be a data frame contains ligand-receptor pairs.
#' @param mean_method it is NULL by default and a weighted mean will be calculated (which is statisticallt more robust against noise).
#' If the input is "mean", then the arithmetic mean will be calculated.
#' @param exp_cutoff a scalar used to identify highly expressed ligands. NULL by default: no receptor is removed.
#' @param single.condition the input is TRUE by default.
#'
#' @importFrom forcats fct_drop
#'
#' @return an OrganChat object
#' @export
filter_OCreceptor <- function(object,
                              DB = OrganChat::OrganChatDB_mouse,
                              LRDB = LRDB,
                              mean_method = NULL,
                              exp_cutoff = NULL,
                              single.condition = TRUE){
  object = .oc_se_compat(object)

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  # check the inputs
  if(is.null(LRDB)){
    stop("The input 'LRDB' must be a data frame of the ligand-receptor pairs.")
  }

  # for organ1
  data.select = object@data.list[[1]]
  idents.select = object@idents.list[[1]]

  celluse <- colnames(data.select)

  # get the ligand list
  geneuse <- unique(LRDB$from[LRDB$to %in% rownames(data.select)])
  geneuse <- setdiff(geneuse, unique(DB[[1]]$from))
  geneuse <- geneuse[geneuse %in% rownames(data.select)]

  # the receptors activated by the highly expressed ligands (none if there is no cutoff or no ligand)
  R.organ1 <- c()
  if( !is.null(exp_cutoff) && length(geneuse) > 0 ){
    meanExpr.organ1 = cal_meanExpr(data = data.select,
                                   celluse = celluse,
                                   geneuse = geneuse,
                                   idents = idents.select,
                                   mean_method = mean_method)
    meanExpr.organ1$Max = apply(meanExpr.organ1, 1, max)
    meanExpr.organ1$Gene = rownames(meanExpr.organ1)
    L.organ1 <- meanExpr.organ1$Gene[meanExpr.organ1$Max > exp_cutoff]
    R.organ1 <- unique(LRDB$to[ (LRDB$to %in% rownames(data.select)) & (LRDB$from %in% L.organ1) ])
  }

  # for organ 2
  data.select = object@data.list[[2]]
  idents.select = object@idents.list[[2]]

  celluse <- colnames(data.select)

  # get the ligand list
  geneuse <- unique(LRDB$from[LRDB$to %in% rownames(data.select)])
  geneuse <- setdiff(geneuse, unique(DB[[1]]$from))
  geneuse <- geneuse[geneuse %in% rownames(data.select)]

  # the receptors activated by the highly expressed ligands (none if there is no cutoff or no ligand)
  R.organ2 <- c()
  if( !is.null(exp_cutoff) && length(geneuse) > 0 ){
    meanExpr.organ2 = cal_meanExpr(data = data.select,
                                   celluse = celluse,
                                   geneuse = geneuse,
                                   idents = idents.select,
                                   mean_method = mean_method)
    meanExpr.organ2$Max = apply(meanExpr.organ2, 1, max)
    meanExpr.organ2$Gene = rownames(meanExpr.organ2)
    L.organ2 <- meanExpr.organ2$Gene[meanExpr.organ2$Max > exp_cutoff]
    R.organ2 <- unique(LRDB$to[ (LRDB$to %in% rownames(data.select)) & (LRDB$from %in% L.organ2) ])
  }

  ##############################################################################
  if(length(object@net[[con.layer]]$forward)>0){
    for (i in 1:length(object@net[[con.layer]]$forward)) {
      if( !is.null(dim(object@net[[con.layer]]$forward[[i]])) && nrow(object@net[[con.layer]]$forward[[i]])>0 ){
        object@net[[con.layer]]$forward[[i]] <- object@net[[con.layer]]$forward[[i]][!(object@net[[con.layer]]$forward[[i]]$Receptor %in% R.organ2), ]
      }
    }
  }

  if(length(object@net[[con.layer]]$backward)>0){
    for (i in 1:length(object@net[[con.layer]]$backward)) {
      if( !is.null(dim(object@net[[con.layer]]$backward[[i]])) && nrow(object@net[[con.layer]]$backward[[i]])>0 ){
        object@net[[con.layer]]$backward[[i]] <- object@net[[con.layer]]$backward[[i]][!(object@net[[con.layer]]$backward[[i]]$Receptor %in% R.organ1), ]
      }
    }
  }

  if(length(object@net[[con.layer]]$self_organ1)>0){
    for (i in 1:length(object@net[[con.layer]]$self_organ1)) {
      if( !is.null(dim(object@net[[con.layer]]$self_organ1[[i]])) && nrow(object@net[[con.layer]]$self_organ1[[i]])>0 ){
        object@net[[con.layer]]$self_organ1[[i]] <- object@net[[con.layer]]$self_organ1[[i]][!(object@net[[con.layer]]$self_organ1[[i]]$Receptor %in% R.organ1), ]
      }
    }
  }

  if(length(object@net[[con.layer]]$self_organ2)>0){
    for (i in 1:length(object@net[[con.layer]]$self_organ2)) {
      if( !is.null(dim(object@net[[con.layer]]$self_organ2[[i]])) && nrow(object@net[[con.layer]]$self_organ2[[i]])>0  ){
        object@net[[con.layer]]$self_organ2[[i]] <- object@net[[con.layer]]$self_organ2[[i]][!(object@net[[con.layer]]$self_organ2[[i]]$Receptor %in% R.organ2), ]
      }
    }
  }

  return(object)
}


#' @title Calculate the communication probability (individual LS-T pathway)
#' @description
#' Calculate the communication probability of an individual LS-T pathway, the signaling probability between two components are
#' modeled using Hill function x^N/(x^N+K^N).
#'
#' @param object an OrganChat object
#' @param df a data frame of LS-T pathways.
#' @param K half-saturation constant of the Hill function, the default value is 0.5.
#' @param N Hill coefficient, the default value is 2.
#' @param dir the direction of comunication to analyze, The input should be one of the following: 'forward', 'backward', 'self_organ1', or 'self_organ2'.
#'
#' @return a data frame
#' @export
cal_singlechat_prob <- function(object, df, K = 0.5, N = 2,
                                dir = NULL){
  object = .oc_se_compat(object)
  df = .oc_se_compat(df)

  # check input 'dir'
  if( dir!="forward" & dir!="backward" & dir!="self_organ1" & dir!="self_organ2"){
    stop("The input 'dir' should be 'forward', 'backward', 'self_organ1', or 'self_organ2'.")
  }

  # define hill function
  hill <- function(x,K,N){
    return(x^N/(x^N+K^N))
  }

  # calculate the LS-receptor signaling probability
  x = df$LS.value
  x[x<=0] = 0

  P1 <- hill(x*df$Receptor.value, K, N)
  P2 <- hill(df$Receptor.value*df$SE.value, K, N)
  P3 <- hill(df$SE.value*df$Target.value, K, N)

  df$chatP_layer1 <- P1
  df$chatP_layer2 <- P2
  df$chatP_layer3 <- P3

  df$chatP <- P1*P2*P3

  return(df)
}


#' @title Calculate the communication probability (all LS-T pathways in the object)
#' @description
#' Calculate the communication probability of all LS-T pathways in the object, the signaling probability between two components are
#' modeled using Hill function x^N/(x^N+K^N).
#'
#' @param object an OrganChat object
#' @param K half-saturation constant of the Hill function, the default value is 0.5.
#' @param N Hill coefficient, the default value is 2.
#' @param single.condition the input is TRUE by default.
#'
#' @return an OrganChat object
#' @export
cal_netchat_prob <- function(object, K = 0.5, N = 2,
                             single.condition = TRUE){
  object = .oc_se_compat(object)

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  if(length(object@net[[con.layer]]$forward)>0){
    for (i in 1:length(object@net[[con.layer]]$forward)) {
      if( !is.null(dim(object@net[[con.layer]]$forward[[i]])) && nrow(object@net[[con.layer]]$forward[[i]])>0 ){
        object@net[[con.layer]]$forward[[i]] <- cal_singlechat_prob(object, object@net[[con.layer]]$forward[[i]],K,N,dir="forward")
      }
    }
  }

  if(length(object@net[[con.layer]]$backward)>0){
    for (i in 1:length(object@net[[con.layer]]$backward)) {
      if( !is.null(dim(object@net[[con.layer]]$backward[[i]])) && nrow(object@net[[con.layer]]$backward[[i]])>0 ){
        object@net[[con.layer]]$backward[[i]] <- cal_singlechat_prob(object, object@net[[con.layer]]$backward[[i]],K,N,dir="backward")
      }
    }
  }

  if(length(object@net[[con.layer]]$self_organ1)>0){
    for (i in 1:length(object@net[[con.layer]]$self_organ1)) {
      if( !is.null(dim(object@net[[con.layer]]$self_organ1[[i]])) && nrow(object@net[[con.layer]]$self_organ1[[i]])>0 ){
        object@net[[con.layer]]$self_organ1[[i]] <- cal_singlechat_prob(object, object@net[[con.layer]]$self_organ1[[i]],K,N,dir="self_organ1")
      }
    }
  }

  if(length(object@net[[con.layer]]$self_organ2)>0){
    for (i in 1:length(object@net[[con.layer]]$self_organ2)) {
      if( !is.null(dim(object@net[[con.layer]]$self_organ2[[i]])) && nrow(object@net[[con.layer]]$self_organ2[[i]])>0 ){
        object@net[[con.layer]]$self_organ2[[i]] <- cal_singlechat_prob(object, object@net[[con.layer]]$self_organ2[[i]],K,N,dir="self_organ2")
      }
    }
  }

  return(object)
}


#' @title Bootstrap of each receiver component, per cell group (eCDF scale)
#' @description
#' For the receiver organ of the direction, the cells of each cell group are resampled R times and the mean eCDF
#' of each receptor, SE and target in object@net0 is recalculated. The draws are the same as in cal_netchat_bootstrap
#' with the same seed.
#'
#' @param object an OrganChat object
#' @param R the number of bootstrap replicates, 1000 by default.
#' @param dir the direction of comunication to analyze, The input should be one of the following: 'forward', 'backward', 'self_organ1', or 'self_organ2'.
#' @param CI the confidence level of the bootstrap interval, 0.95 by default.
#' @param seed an integer seed, NULL by default.
#' @param ties.method tie handling of the ranks, "average" by default (see argsort_expr).
#' @param ecdf.type the eCDF convention, "plain" by default (see ecdf_expr).
#'
#' @return a list of two data frames: bootstrap_sd (the bootstrap sd of each gene in each group) and bootstrap_CI
#' (1 if the lower bound of the bootstrap interval is above the mean eCDF of the gene in the whole organ, 0 otherwise).
#'
#' @importFrom forcats fct_drop
#' @importFrom stats sd quantile
#' @export
cal_singlechat_bootstrap <- function(object, R = 1000, dir = NULL, CI = 0.95, seed = NULL,
                                     ties.method = "average", ecdf.type = "plain"){

  object = .oc_se_compat(object)

  # check the inputs
  if( is.null(dir) || !(dir %in% c("forward", "backward", "self_organ1", "self_organ2")) ){
    stop("The input 'dir' should be 'forward', 'backward', 'self_organ1', or 'self_organ2'.")
  }
  if(is.null(R)){ R = 1000 }
  if(is.null(CI)){ CI = 0.95 }
  if(R < 2){
    stop("The input 'R' must be at least 2; 1000 is recommended.")
  }

  # the receiver organ
  if( dir %in% c("backward", "self_organ1") ){
    o = 1
  }else{
    o = 2
  }

  ec = ecdf_expr(data = object@data.list[[o]], ties.method = ties.method, type = ecdf.type, verbose = FALSE)
  idents.o = fct_drop(factor(object@idents.list[[o]]))
  geneuse = unique(c(object@net0$Receptor, object@net0$SE, object@net0$Target))
  geneuse = intersect(geneuse, ec$dimnames[[1]])
  Po = .oc_prep_rows(ec, geneuse, intersect(ec$dimnames[[2]], names(idents.o)))

  # mean eCDF of each gene in the whole organ
  bg = .oc_row_means(Po)
  # a gene with the same value in all the cells is never above its mean (lb and bg can differ by rounding)
  const = .oc_const_rows(Po)
  q = c((1-CI)/2, 1-(1-CI)/2)

  bootstrap_sd.df = data.frame(Gene = Po$comp, stringsAsFactors = FALSE)
  bootstrap_CI.df = data.frame(Gene = Po$comp, stringsAsFactors = FALSE)

  for (g in levels(idents.o)) {
    bt = .oc_boot_one_group(ec, Po, idents.o, g, o, n_boot = R, seed = seed)
    if(is.null(bt)){
      x.sd = rep(NA_real_, length(Po$comp))
      x.CI = rep(NA_real_, length(Po$comp))
    }else{
      x.sd = apply(bt$B, 1, sd)
      x.CI = as.numeric( apply(bt$B, 1, quantile, probs = q[1], names = FALSE) > bg )
      x.CI[const] = 0
    }
    bootstrap_sd.df[[paste0(g, "_sd")]] = unname(x.sd)
    bootstrap_CI.df[[paste0(g, "_CI")]] = unname(x.CI)
  }

  bootstrap_output = list(bootstrap_sd = bootstrap_sd.df, bootstrap_CI = bootstrap_CI.df)
  return(bootstrap_output)
}


#' @title Bootstrap test of all inferred pathways (eCDF scale, with p-values)
#' @description
#' For each LS-R-SE-T pathway in object@net, the communication probability on the eCDF scale is bootstrapped and
#' tested against random cells (cal_netchat_ecdf_pvalue), then the pathways are filtered with the selected cutoffs.
#' The columns 'bootstrap_sd' (= chatP.ecdf.sd) and 'bootstrap_CI' (= DG.CI.above, 0-3) are added to each pathway table.
#' The table of all tested pathways (before filtering) is stored in object@options$ecdf.pvalue$table.
#'
#' @param object an OrganChat object (after filter_OCnet0 and usually cal_netchat_prob).
#' @param R the number of bootstrap and permutation replicates, 1000 by default.
#' @param sd_cutoff pathways with a bootstrap sd higher than this value will be removed, 0.05 by default. Inf keeps all the pathways.
#' @param p_cutoff pathways with a communication probability (chatP) lower than this value will be removed. It is NULL (0) by default.
#' @param CI_cutoff pathways with bootstrap_CI lower than this value will be removed, should be 0, 1, 2, or 3. It is 0 by default.
#' @param single.condition the input is TRUE by default.
#' @param CI the confidence level of the bootstrap intervals, 0.95 by default.
#' @param pval_cutoff pathways with an adjusted p-value (ecdf.pval.adj) higher than this value will be removed. It is NULL by default.
#' @param K half-saturation constant of the Hill function, the default value is 0.5 (the same as in cal_netchat_prob).
#' @param N Hill coefficient, the default value is 2 (the same as in cal_netchat_prob).
#' @param null.model "both.sides" (default) or "joint", see cal_netchat_ecdf_pvalue.
#' @param p.adjust.method the method of p-value adjustment, "BH" by default.
#' @param scMeta.list an optional list of single-cell metabolite matrices, named by the organs.
#' @param use.LSdata whether to use the cluster-level LS data when an LS has no cell-level data, TRUE by default.
#' @param seed an integer seed, NULL by default.
#' @param keep.replicates whether to keep the bootstrap and null replicates in object@options$ecdf.pvalue, TRUE by default.
#' @param seed.key "position" (default) or "name", see cal_netchat_ecdf_pvalue.
#' @param verbose whether to report the progress.
#'
#' @return an OrganChat object
#' @export
cal_netchat_bootstrap <- function(object, R = 1000, sd_cutoff = 0.05, p_cutoff = NULL, CI_cutoff = 0,
                                  single.condition = TRUE, CI = 0.95,
                                  pval_cutoff = NULL, K = 0.5, N = 2,
                                  null.model = "both.sides", p.adjust.method = "BH",
                                  scMeta.list = NULL, use.LSdata = TRUE, seed = NULL,
                                  keep.replicates = TRUE, seed.key = "position", verbose = TRUE){

  object = .oc_se_compat(object)

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  # check the inputs
  if(is.null(R)){ R = 1000 }
  if(R < 100){
    warning("R = ", R, " replicates: p-values cannot go below 1/(R+1) = ", signif(1/(R+1), 2),
            " and the bootstrap statistics are rough. R = 1000 is recommended.", call. = FALSE)
  }
  if(is.null(sd_cutoff)){ sd_cutoff = 0.05 }
  if(is.null(p_cutoff)){ p_cutoff = 0 }
  if( is.null(CI_cutoff) || !(CI_cutoff %in% c(0,1,2,3)) ){
    if(!is.null(CI_cutoff)){ message("Ignore the 'CI_cutoff' (it must be 0, 1, 2 or 3).") }
    CI_cutoff = 0
  }

  ##############################################################################
  if(verbose){ message("Perform bootstrap test (1/2)") }
  object = cal_netchat_ecdf_pvalue(object, n_boot = R, K = K, N = N, CI = CI,
                                   null.model = null.model, p.adjust.method = p.adjust.method,
                                   scMeta.list = scMeta.list, use.LSdata = use.LSdata,
                                   keep.replicates = keep.replicates,
                                   single.condition = single.condition, seed = seed,
                                   seed.key = seed.key, verbose = FALSE)

  ##############################################################################
  if(verbose){ message("Integrate results (2/2)") }
  n.in = 0
  n.out = 0
  n.unscored = 0
  chatP.missing = FALSE

  for (dir in c("forward", "backward", "self_organ1", "self_organ2")) {

    net.dir = object@net[[con.layer]][[dir]]
    if( length(net.dir)==0 ){ next }

    for (k in 1:length(net.dir)) {

      df = net.dir[[k]]
      if( is.null(dim(df)) || nrow(df)==0 ){ next }

      df$bootstrap_sd = df$chatP.ecdf.sd
      df$bootstrap_CI = df$DG.CI.above

      # pathways that could not be scored (a component has no data) are removed
      scored = !is.na(df$chatP.ecdf)
      keep = scored & (!is.na(df$bootstrap_CI) & df$bootstrap_CI >= CI_cutoff)
      if(!is.infinite(sd_cutoff)){
        keep = keep & !is.na(df$bootstrap_sd) & df$bootstrap_sd < sd_cutoff
      }
      if(!is.null(pval_cutoff)){
        keep = keep & !is.na(df$ecdf.pval.adj) & df$ecdf.pval.adj <= pval_cutoff
      }
      if("chatP" %in% colnames(df)){
        keep = keep & !is.na(df$chatP) & df$chatP >= p_cutoff
      }else if( is.finite(p_cutoff) & p_cutoff > 0 ){
        chatP.missing = TRUE
      }

      n.in = n.in + nrow(df)
      n.out = n.out + sum(keep)
      n.unscored = n.unscored + sum(!scored)
      net.dir[[k]] = df[keep, , drop = FALSE]
    }

    object@net[[con.layer]][[dir]] = net.dir
  }

  if(chatP.missing){
    message("No 'chatP' column (run cal_netchat_prob() first); 'p_cutoff' was not applied.")
  }
  if(n.unscored > 0){
    message(n.unscored, " pathway row(s) could not be scored (a component has no data) and were removed.")
  }
  if(verbose){
    message("Kept ", format(n.out, big.mark = ","), " of ", format(n.in, big.mark = ","), " pathway rows.")
  }

  return(object)
}


#' @title Construct the edge and node data.frames
#' @description
#' Construct the edge and node data.frames from all data frames stored under "object - net".
#'
#' @param object an OrganChat object
#' @param category use this parameter to select the types of LS. The input should be one of the following: "All", "hormone_peptide", "cytokines", "hormone_nonpeptide", "metabolite".
#' The default value is "All", meaning all the LS will be included.
#' @param chatP_cutoff LS-T pathways with a communication probability lower than this cutoff value will be removed. The default value is NULL.
#' @param single.condition the input is TRUE by default.
#'
#' @importFrom forcats fct_drop
#'
#' @return a list
#' @export
construct_EdgeNode <- function(object,
                               category = "All",
                               chatP_cutoff = NULL,
                               single.condition = TRUE){
  object = .oc_se_compat(object)

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  # check input 'category'
  if( !(category %in% c("All", "hormone_peptide", "cytokines", "hormone_nonpeptide", "metabolite")) == TRUE ){
    message("The input 'category' is invalid, set it to 'All'.")
    category = "All"
  }

  x1f <- c()
  x2f <- c()
  x1b <- c()
  x2b <- c()
  x1s1 <- c()
  x2s1 <- c()
  x1s2 <- c()
  x2s2 <- c()

  if(length(object@net[[con.layer]]$forward)>0){
    for (i in 1:length(object@net[[con.layer]]$forward)) {
      if( !is.null(dim(object@net[[con.layer]]$forward[[i]])) && nrow(object@net[[con.layer]]$forward[[i]])>0 ){
        df = object@net[[con.layer]]$forward[[i]]
        # check category
        if( category != "All"){
          ind = which(grepl(category, df$category, fixed=TRUE))
          df = df[ind, ]
        }
        # check chatP_cutoff
        if(!is.null(chatP_cutoff)){
          df = df[df$chatP > chatP_cutoff, ]
        }

        x1f <- c(x1f, df$Path)
        x2f <- c(x2f, df$chatP)
      }
    }
  }

  if(length(object@net[[con.layer]]$backward)>0){
    for (i in 1:length(object@net[[con.layer]]$backward)) {
      if( !is.null(dim(object@net[[con.layer]]$backward[[i]])) && nrow(object@net[[con.layer]]$backward[[i]])>0 ){
        df = object@net[[con.layer]]$backward[[i]]
        # check category
        if( category != "All"){
          ind = which(grepl(category, df$category, fixed=TRUE))
          df = df[ind, ]
        }
        # check chatP_cutoff
        if(!is.null(chatP_cutoff)){
          df = df[df$chatP > chatP_cutoff, ]
        }

        x1b <- c(x1b, df$Path)
        x2b <- c(x2b, df$chatP)
      }
    }
  }

  if(length(object@net[[con.layer]]$self_organ1)>0){
    for (i in 1:length(object@net[[con.layer]]$self_organ1)) {
      if( !is.null(dim(object@net[[con.layer]]$self_organ1[[i]])) && nrow(object@net[[con.layer]]$self_organ1[[i]])>0 ){
        df = object@net[[con.layer]]$self_organ1[[i]]
        # check category
        if( category != "All"){
          ind = which(grepl(category, df$category, fixed=TRUE))
          df = df[ind, ]
        }
        # check chatP_cutoff
        if(!is.null(chatP_cutoff)){
          df = df[df$chatP > chatP_cutoff, ]
        }

        x1s1 <- c(x1s1, df$Path)
        x2s1 <- c(x2s1, df$chatP)
      }
    }
  }

  if(length(object@net[[con.layer]]$self_organ2)>0){
    for (i in 1:length(object@net[[con.layer]]$self_organ2)) {
      if( !is.null(dim(object@net[[con.layer]]$self_organ2[[i]])) && nrow(object@net[[con.layer]]$self_organ2[[i]])>0 ){
        df = object@net[[con.layer]]$self_organ2[[i]]
        # check category
        if( category != "All"){
          ind = which(grepl(category, df$category, fixed=TRUE))
          df = df[ind, ]
        }
        # check chatP_cutoff
        if(!is.null(chatP_cutoff)){
          df = df[df$chatP > chatP_cutoff, ]
        }

        x1s2 <- c(x1s2, df$Path)
        x2s2 <- c(x2s2, df$chatP)
      }
    }
  }

  # "forward"
  if( length(x1f)>0 ){
    df.aggregate_forward <- data.frame(from = object@organs[1], to = object@organs[2], Path = x1f, chatP = x2f)
    df.edge_forward <- data.frame(from = object@organs[1], to = object@organs[2],
                                  total.counts = length(df.aggregate_forward$Path),
                                  total.chatP = sum(df.aggregate_forward$chatP),
                                  ave.weight = sum(df.aggregate_forward$chatP)/length(df.aggregate_forward$Path))
  }else{
    df.edge_forward = data.frame()
  }

  # "backward"
  if( length(x1b)>0  ){
    df.aggregate_backward <- data.frame(from = object@organs[2], to = object@organs[1], Path = x1b, chatP = x2b)
    df.edge_backward <- data.frame(from = object@organs[2], to = object@organs[1],
                                   total.counts = length(df.aggregate_backward$Path),
                                   total.chatP = sum(df.aggregate_backward$chatP),
                                   ave.weight = sum(df.aggregate_backward$chatP)/length(df.aggregate_backward$Path))
  }else{
    df.edge_backward = data.frame()
  }

  # "self_organ1"
  if( length(x1s1)>0  ){
    df.aggregate_self_organ1 <- data.frame(from = object@organs[1], to = object@organs[1], Path = x1s1, chatP = x2s1)
    df.edge_self_organ1 <- data.frame(from = object@organs[1], to = object@organs[1],
                                      total.counts = length(df.aggregate_self_organ1$Path),
                                      total.chatP = sum(df.aggregate_self_organ1$chatP),
                                      ave.weight = sum(df.aggregate_self_organ1$chatP)/length(df.aggregate_self_organ1$Path))
  }else{
    df.edge_self_organ1 = data.frame()
  }

  # "self_organ2"
  if( length(x1s2)>0 ){
    df.aggregate_self_organ2 <- data.frame(from = object@organs[2], to = object@organs[2], Path = x1s2, chatP = x2s2)
    df.edge_self_organ2 <- data.frame(from = object@organs[2], to = object@organs[2],
                                      total.counts = length(df.aggregate_self_organ2$Path),
                                      total.chatP = sum(df.aggregate_self_organ2$chatP),
                                      ave.weight = sum(df.aggregate_self_organ2$chatP)/length(df.aggregate_self_organ2$Path))
  }else{
    df.edge_self_organ2 = data.frame()
  }

  # merge
  df.edge <- rbind(df.edge_forward, df.edge_backward, df.edge_self_organ1, df.edge_self_organ2)

  # the cell populations for each organ
  Population <- c(length(object@idents.list[[1]]), length(object@idents.list[[2]]))
  df.node <- data.frame(Organ = object@organs, Population = Population)

  EdgeNode <- list(edges = df.edge, nodes = df.node)
  return(EdgeNode)
}


#' @title GO enrichment analysis
#' @description
#' Perform GO enrichment analysis of a data frame of LS-T pathways using the package "gprofiler2".
#'
#' @param df a data frame of LS-T pathways
#' @param LS selected LS to be included in the GO analysis. The default value is NULL, meaning all will be used.
#' @param layer specify which of these will be included: "Receptor", "SE", or "Target". The default value is NULL, meaning all will be used.
#' @param organism the species used in the analysis. The default value is "mmusculus".
#' @param ordered_query argument of the gost function in gprofiler2, the default value is TRUE.
#' @param multi_query argument of the gost function in gprofiler2, the default value is FALSE.
#' @param significant argument of the gost function in gprofiler2, the default value is TRUE.
#' @param exclude_iea argument of the gost function in gprofiler2, the default value is FALSE.
#' @param measure_underrepresentation argument of the gost function in gprofiler2, the default value is FALSE.
#' @param evcodes argument of the gost function in gprofiler2, the default value is FALSE.
#' @param user_threshold argument of the gost function in gprofiler2, the default value is 0.05.
#' @param correction_method argument of the gost function in gprofiler2, the default value is "g_SCS".
#' @param domain_scope argument of the gost function in gprofiler2, the default value is "annotated".
#' @param custom_bg argument of the gost function in gprofiler2, the default value is NULL.
#' @param numeric_ns argument of the gost function in gprofiler2, the default value is "".
#' @param sources argument of the gost function in gprofiler2, the default value is NULL.
#' @param as_short_link argument of the gost function in gprofiler2, the default value is FALSE.
#' @param highlight argument of the gost function in gprofiler2, the default value is FALSE.
#'
#' @importFrom data.table setorder
#' @importFrom gprofiler2 gost
#'
#' @return a list
#' @export
OC_GOanalysis <- function(df,
                          LS = NULL,
                          layer = NULL,
                          organism = "mmusculus",
                          ordered_query = TRUE,
                          multi_query = FALSE, significant = TRUE, exclude_iea = FALSE,
                          measure_underrepresentation = FALSE, evcodes = FALSE,
                          user_threshold = 0.05, correction_method = "g_SCS",
                          domain_scope = "annotated", custom_bg = NULL,
                          numeric_ns = "", sources = NULL, as_short_link = FALSE, highlight = FALSE){
  df = .oc_se_compat(df)
  if(!is.null(layer)){ layer[layer %in% "TF"] = "SE" }

  # select the long-range signals
  if(!is.null(LS)){
    LS = intersect(LS, unique(df$LS))
  }else{
    LS = unique(df$LS)
  }

  # check the input 'layer'
  if( !is.null(layer) & length(setdiff(layer, c("Receptor", "SE", "Target")))>0 ){
    layer = NULL
  }

  # obtain the downstream genes and their expression values
  df = df[df$LS %in% LS, c("Receptor", "SE", "Target", "Receptor.value", "SE.value", "Target.value")]
  df.Receptor = df[, c("Receptor", "Receptor.value")]
  colnames(df.Receptor) = c("Gene", "Value")
  df.SE = df[, c("SE", "SE.value")]
  colnames(df.SE) = c("Gene", "Value")
  df.Target = df[, c("Target", "Target.value")]
  colnames(df.Target) = c("Gene", "Value")
  df.list = list(Receptor = df.Receptor, SE = df.SE, Target = df.Target)

  if( is.null(layer) ){
    df.GO <- rbind(df.Receptor, df.SE, df.Target)
  }else{
    layer.list = list()
    for (i in 1:length(layer)) {
      layer.list[[i]] = df.list[[layer[i]]]
    }
    df.GO <- rbindlist(layer.list)
  }

  # sort by the expression values
  df.GO <- df.GO[!duplicated(df.GO), ]
  df.GO <- setorder(df.GO, -Value)

  # perform GO enrichment analysis
  gostres <- gost(query = df.GO$Gene,
                  organism = organism, ordered_query = ordered_query,
                  multi_query = multi_query, significant = significant, exclude_iea = exclude_iea,
                  measure_underrepresentation = measure_underrepresentation, evcodes = evcodes,
                  user_threshold = user_threshold, correction_method = correction_method,
                  domain_scope = domain_scope, custom_bg = custom_bg,
                  numeric_ns = numeric_ns, sources = sources, as_short_link = as_short_link, highlight = highlight)

  return(gostres)
}


