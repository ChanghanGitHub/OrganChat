# Network centrality module
# The cell-level part follows CellChat (netAnalysis_computeCentrality): one weighted directed network of
# the cell groups for each signal unit, with out-/in-degree, betweenness and information centrality as
# the Sender / Receiver / Mediator / Influencer roles. It adds (A) bootstrap intervals and null p-values
# from the eCDF bootstrap of the pathways, (B) organ-level measures, (C) the molecular layer (flow and
# essentiality of each LS, receptor, SE and target) and (D) the comparison of two conditions.

# Note: The eCDF values in this file are the "rank-based expression scale" of the manuscript (Methods).

# role -> centrality measure
.oc_cent_roles <- c(Sender = "outdeg", Receiver = "indeg", Mediator = "betweenness", Influencer = "info")

# measures with a null p-value; measures with a bootstrap interval only; measures with prob.top
.oc_cent_tested <- c("outdeg", "indeg", "betweenness", "info", "out.inter", "in.inter")
.oc_cent_ci.only <- c("out.share", "in.share", "info.rel", "broadcast.index", "reception.index", "organ.out.share", "organ.in.share")
.oc_cent_top <- c("outdeg", "indeg", "betweenness", "info")

.oc_node_name <- function(organ, group) {
  return(paste(organ, group, sep = ":"))
}

# one table of all the pathways of one condition (object@net[[i]])
.oc_cent_collect <- function(net.layer, organs, em.column = "SE") {

  organ.map = list(forward = c(1, 2), backward = c(2, 1), self_organ1 = c(1, 1), self_organ2 = c(2, 2))
  out = list()
  for (dir in names(organ.map)) {
    nd = net.layer[[dir]]
    if(length(nd)==0){ next }
    for (k in 1:length(nd)) {
      d = nd[[k]]
      if( is.null(dim(d)) || nrow(d)==0 ){ next }
      s.o = organs[organ.map[[dir]][1]]
      r.o = organs[organ.map[[dir]][2]]
      out[[length(out) + 1]] = data.frame(dir = dir, k = k, i = seq_len(nrow(d)),
                                          sender.organ = s.o, receiver.organ = r.o,
                                          Sender.group = as.character(d$Sender.group),
                                          Receiver.group = as.character(d$Receiver.group),
                                          sender = .oc_node_name(s.o, as.character(d$Sender.group)),
                                          receiver = .oc_node_name(r.o, as.character(d$Receiver.group)),
                                          Path = as.character(d$Path),
                                          LS = as.character(d$LS),
                                          LS_name = as.character(.oc_col_or_na(d, "LS_name")),
                                          category = as.character(.oc_col_or_na(d, "category")),
                                          Receptor = as.character(d$Receptor),
                                          SE = as.character(d[[em.column]]),
                                          Target = as.character(d$Target),
                                          chatP = as.numeric(.oc_col_or_na(d, "chatP")),
                                          chatP.ecdf = as.numeric(.oc_col_or_na(d, "chatP.ecdf")),
                                          ecdf.pval.adj = as.numeric(.oc_col_or_na(d, "ecdf.pval.adj")),
                                          stringsAsFactors = FALSE)
    }
  }
  if(length(out)==0){
    return(NULL)
  }

  res = do.call(rbind, out)
  res$LS_name[is.na(res$LS_name)] = res$LS[is.na(res$LS_name)]
  res$category[is.na(res$category)] = "unknown"
  res$key = paste(res$dir, res$k, res$i, sep = "|")
  return(res)
}

# combine the rows of M with the same group g: "sum", "mean" or "max"
.oc_cent_agg <- function(M, g, aggregate) {

  M = as.matrix(M)
  if(aggregate=="sum"){
    return(rowsum(M, g, reorder = TRUE))
  }
  if(aggregate=="mean"){
    s = rowsum(M, g, reorder = TRUE)
    return(s/as.vector(table(g)[rownames(s)]))
  }

  ug = sort(unique(g))
  out = matrix(NA_real_, length(ug), ncol(M))
  for (i in 1:length(ug)) {
    out[i, ] = apply(M[g == ug[i], , drop = FALSE], 2, max)
  }
  if(ncol(M) > 1){
    colnames(out) = colnames(M)
  }
  rownames(out) = ug
  return(out)
}

# weighted betweenness (distance = 1/weight), without the self-loops
.oc_cent_betweenness <- function(W) {
  n = nrow(W)
  Wd = W
  diag(Wd) = 0
  if(!any(Wd > 0)){
    return(numeric(n))
  }
  g = igraph::graph_from_adjacency_matrix(Wd, mode = "directed", weighted = TRUE, diag = FALSE)
  return(as.numeric(igraph::betweenness(g, directed = TRUE, weights = 1/igraph::E(g)$weight)))
}

# information centrality (Stephenson & Zelen) of the symmetrized network, within each connected component
.oc_cent_info <- function(W) {
  n = nrow(W)
  A = W + t(W)
  diag(A) = 0
  out = numeric(n)
  if(!any(A > 0)){
    return(out)
  }
  memb = igraph::components(igraph::graph_from_adjacency_matrix((A > 0)*1, mode = "undirected"))$membership
  for (cc in unique(memb)) {
    idx = which(memb == cc)
    m = length(idx)
    if(m < 2){ next }
    Ac = A[idx, idx, drop = FALSE]
    C = solve(diag(rowSums(Ac), m) - Ac + 1)
    out[idx] = 1/(diag(C) + (sum(diag(C)) - 2*rowSums(C))/m)
  }
  return(out)
}

.oc_cent_pagerank <- function(W) {
  n = nrow(W)
  if(!any(W > 0)){
    return(rep(1/n, n))
  }
  g = igraph::graph_from_adjacency_matrix(W, mode = "directed", weighted = TRUE, diag = TRUE)
  return(as.numeric(igraph::page_rank(g, directed = TRUE, weights = igraph::E(g)$weight)$vector))
}

# the measures of each node of the network W (W[i, j]: from node i to node j)
.oc_cent_measures <- function(W, same, organ.idx, global = TRUE, pagerank = TRUE) {

  out = rowSums(W)
  inn = colSums(W)

  # inter-organ part
  We = W * (!same)
  oe = rowSums(We)
  ie = colSums(We)
  tot.oe = as.vector(tapply(oe, organ.idx, sum)[as.character(organ.idx)])
  tot.ie = as.vector(tapply(ie, organ.idx, sum)[as.character(organ.idx)])

  if(sum(out) > 0){
    out.share = out/sum(out)
  }else{
    out.share = NA_real_
  }
  if(sum(inn) > 0){
    in.share = inn/sum(inn)
  }else{
    in.share = NA_real_
  }

  M = cbind(outdeg = out, indeg = inn,
            outdeg_unweighted = rowSums(W > 0), indeg_unweighted = colSums(W > 0),
            out.share = out.share, in.share = in.share,
            betweenness = NA_real_, info = NA_real_, page_rank = NA_real_,
            out.intra = out - oe, out.inter = oe, in.intra = inn - ie, in.inter = ie,
            broadcast.index = ifelse(out > 0, oe/out, NA_real_),
            reception.index = ifelse(inn > 0, ie/inn, NA_real_),
            organ.out.share = ifelse(tot.oe > 0, oe/tot.oe, NA_real_),
            organ.in.share = ifelse(tot.ie > 0, ie/tot.ie, NA_real_))
  M = cbind(M, info.rel = NA_real_)

  if(global){
    M[, "betweenness"] = .oc_cent_betweenness(W)
    M[, "info"] = .oc_cent_info(W)
    if(sum(M[, "info"]) > 0){
      M[, "info.rel"] = M[, "info"]/sum(M[, "info"])
    }
  }
  if(pagerank){
    M[, "page_rank"] = .oc_cent_pagerank(W)
  }

  return(M)
}

# network matrix from the edges (sender s, receiver r, weight v)
.oc_cent_W <- function(s, r, v, n, nodes) {
  W = matrix(0, n, n, dimnames = list(nodes, nodes))
  W[cbind(s, r)] = v
  return(W)
}

# replicate scores of the pathways of one sender-receiver pair (object@net[[i]][[dir]][[k]]), from the
# replicates kept by cal_netchat_ecdf_pvalue: list(nr, obs, Sb (bootstrap), Ssend / Srecv / Sboth
# (sender, receiver or both replaced by random cells)), or NULL if the pair has no pathway.
# No new resampling is done.
.oc_cent_stream <- function(net.layer, pv, dir, k) {

  df = net.layer[[dir]][[k]]
  if( is.null(dim(df)) || nrow(df)==0 ){
    return(NULL)
  }

  reps = pv$replicates
  em = pv$em.column
  if(is.null(em)){ em = "SE" }
  B = pv$n_boot
  K = pv$K
  N = pv$N
  organ.map = list(forward = c(1, 2), backward = c(2, 1), self_organ1 = c(1, 1), self_organ2 = c(2, 2))
  s.o = organ.map[[dir]][1]
  r.o = organ.map[[dir]][2]
  nr = nrow(df)
  sg = as.character(df$Sender.group[1])
  rg = as.character(df$Receiver.group[1])

  # LS, from its data source
  LSobs = rep(NA_real_, nr)
  LSb = matrix(NA_real_, nr, B)
  LSn = matrix(NA_real_, nr, B)
  for (src in unique(stats::na.omit(df$LS.source))) {
    sel = which(df$LS.source == src)
    sb = reps[[paste("boot", s.o, src, sg, sep = "|")]]
    if(is.null(sb)){ next }
    sn = reps[[paste("null", s.o, src, sb$n.cell, sep = "|")]]
    h = match(df$LS[sel], names(sb$obs))
    ok = !is.na(h)
    sel = sel[ok]
    h = h[ok]
    LSobs[sel] = sb$obs[h]
    LSb[sel, ] = sb$B[h, , drop = FALSE]
    LSn[sel, ] = sn[h, , drop = FALSE]
  }

  # receptor, SE and target
  rb = reps[[paste("boot", r.o, "RNA", rg, sep = "|")]]
  rn = NULL
  if(!is.null(rb)){
    rn = reps[[paste("null", r.o, "RNA", rb$n.cell, sep = "|")]]
  }
  grab <- function(genes){
    o = list(obs = rep(NA_real_, nr), B = matrix(NA_real_, nr, B), N = matrix(NA_real_, nr, B))
    if(is.null(rb)){
      return(o)
    }
    h = match(genes, names(rb$obs))
    ok = which(!is.na(h))
    if(length(ok) > 0){
      o$obs[ok] = rb$obs[h[ok]]
      o$B[ok, ] = rb$B[h[ok], , drop = FALSE]
      o$N[ok, ] = rn[h[ok], , drop = FALSE]
    }
    return(o)
  }
  R = grab(df$Receptor)
  E = grab(df[[em]])
  Tt = grab(df$Target)

  chat <- function(ls, r, e, t){
    return(.oc_hill(ls*r, K, N) * .oc_hill(r*e, K, N) * .oc_hill(e*t, K, N))
  }
  return(list(nr = nr,
              obs = chat(LSobs, R$obs, E$obs, Tt$obs),
              Sb = chat(LSb, R$B, E$B, Tt$B),
              Ssend = chat(LSn, R$obs, E$obs, Tt$obs),
              Srecv = chat(LSobs, R$N, E$N, Tt$N),
              Sboth = chat(LSn, R$N, E$N, Tt$N)))
}

# share of the replicates where each node has the largest value (ties shared)
.oc_cent_prob_top <- function(z) {
  mx = max(z)
  top = z >= mx - 1e-12*max(1, abs(mx))
  return(top/sum(top))
}

# incidence matrix of the edges 'rowsel': node idx[j] x edge j
.oc_cent_inc <- function(idx, rowsel, n) {
  if(!any(rowsel)){
    return(Matrix::Matrix(0, n, length(idx), sparse = TRUE))
  }
  return(Matrix::sparseMatrix(i = idx[rowsel], j = which(rowsel), x = 1, dims = c(n, length(idx))))
}

# The replicate edge weights of each signal unit, from the bootstrap and null replicates kept in the object.
# The nodes are numbered 1..n, and the edge from node s (sender) to node r (receiver) has the number
# (r - 1)*n + s (column 'edge' of 'rows').
# edge.reps[[unit type]][[unit]] is a list with one element per edge (sender-receiver pair):
#   list(edge, boot, null.sender, null.receiver, null.both), the replicate weights of the edge from the bootstrap,
#   and from the null with random cells in place of the sender group, the receiver group, or both.
# molecules[[scope]] holds the bootstrap flows of each pathway, for the molecular layer.
.oc_cent_replicates <- function(net.layer, pv, rows, weight, unit.types, unit.of, aggregate,
                                molecule, molecule.by, B) {

  # row of each pathway in 'rows'
  key.idx = seq_len(nrow(rows))
  names(key.idx) = rows$key

  edge.reps = list()
  for (unit.type in unit.types) {
    edge.reps[[unit.type]] = list()
  }
  molecules = NULL
  if(isTRUE(molecule)){
    molecules = list()
  }

  max.diff = 0
  for (dir in c("forward", "backward", "self_organ1", "self_organ2")) {
    for (k in seq_along(net.layer[[dir]])) {

      sc = .oc_cent_stream(net.layer, pv, dir, k)
      if(is.null(sc)){ next }
      hit = key.idx[paste(dir, k, seq_len(sc$nr), sep = "|")]
      ok = which(!is.na(hit))
      if(length(ok)==0){ next }
      rr = rows[hit[ok], , drop = FALSE]
      if(weight=="chatP.ecdf"){
        max.diff = max(max.diff, abs(sc$obs[ok] - rr$w), na.rm = TRUE)
      }

      # replicate weights of the edge of this pair, for each unit (one pair = one edge)
      edge = rr$edge[1]
      for (unit.type in unit.types) {
        g = unit.of[[unit.type]][hit[ok]]
        boot = .oc_cent_agg(sc$Sb[ok, , drop = FALSE], g, aggregate)
        null.sender = .oc_cent_agg(sc$Ssend[ok, , drop = FALSE], g, aggregate)
        null.receiver = .oc_cent_agg(sc$Srecv[ok, , drop = FALSE], g, aggregate)
        null.both = .oc_cent_agg(sc$Sboth[ok, , drop = FALSE], g, aggregate)
        for (unit in rownames(boot)) {
          one.edge = list(edge = edge, boot = boot[unit, ], null.sender = null.sender[unit, ],
                          null.receiver = null.receiver[unit, ], null.both = null.both[unit, ])
          edge.reps[[unit.type]][[unit]] = c(edge.reps[[unit.type]][[unit]], list(one.edge))
        }
      }

      # replicate flows of each pathway, for the molecular layer
      if(isTRUE(molecule)){
        for (sc.type in molecule.by) {
          if(sc.type=="overall"){
            id = "overall|overall"
          }else{
            id = paste(sc.type, rr$receiver[1], sep = "|")
          }
          pf = rowsum(sc$Sb[ok, , drop = FALSE], rr$Path, reorder = FALSE)
          if(is.null(molecules[[id]])){
            molecules[[id]] = pf
          }else{
            cur = molecules[[id]]
            new = setdiff(rownames(pf), rownames(cur))
            if(length(new) > 0){
              cur = rbind(cur, matrix(0, length(new), B, dimnames = list(new, NULL)))
            }
            cur[rownames(pf), ] = cur[rownames(pf), , drop = FALSE] + pf
            molecules[[id]] = cur
          }
        }
      }
    }
  }
  if( weight=="chatP.ecdf" && max.diff > 1e-8 ){
    stop("The kept replicates do not reproduce the chatP.ecdf of the pathways (max difference ",
         signif(max.diff, 3), "): the pathways were re-scored after the bootstrap. Re-run the bootstrap step.")
  }

  return(list(edge.reps = edge.reps, molecules = molecules))
}


#' @title Signaling roles of the organ:cell-type nodes (network centrality)
#' @description
#' Finds the role of each cell group in organ-organ communication. For all the inferred LS-T pathways, each LS category
#' and each LS, a network is built (nodes: cell groups; edge weight: summed pathway scores), and four
#' roles are measured as in CellChat: Sender (outdeg), Receiver (indeg), Mediator (betweenness) and
#' Influencer (info). Also computed: bootstrap intervals and p-values against random cells (reusing the
#' kept replicates), organ-level flows, the flow share of each LS, receptor, SE and target, and, for two
#' conditions, the changes between them.
#'
#' @param object an OrganChat object after cal_netchat_bootstrap (single condition) or CA_net_analysis (two conditions),
#' or the output of MO_pairwise_analysis (point estimates only).
#' @param group.by the signal units: "overall", "category" and/or "LS" (all three by default).
#' @param weight the pathway score used as the edge weight, "chatP.ecdf" (default) or "chatP".
#' @param aggregate how the pathways of one unit between two nodes are combined: "sum" (default), "mean" or "max".
#' @param pval_cutoff keep only the pathways with ecdf.pval.adj <= pval_cutoff, NULL by default.
#' @param condition for two conditions, the condition(s) to analyze (names or indices), NULL by default (both).
#' @param uncertainty whether to compute the bootstrap intervals and null p-values (A), TRUE by default.
#' @param uncertainty.for the unit types with uncertainty, c("overall", "category") by default.
#' @param null.global whether to compute the null p-values of betweenness and info too (slower), TRUE by default.
#' @param CI the level of the bootstrap intervals, 0.95 by default.
#' @param molecule whether to compute the molecular layer (C), TRUE by default.
#' @param molecule.by the scopes of the molecular layer: "overall" (all the pathways) and/or "receiver" (each receiver node).
#' @param compare for two conditions, whether to compute the changes (D) with OC_centrality_compare, TRUE by default.
#' @param verbose whether to report the progress.
#'
#' @return an OrganChat object with the result in object@options$centrality (an OCcentrality object: the tables nodes,
#' organs, edges and molecules, the replicates and the settings); for the output of MO_pairwise_analysis, the result itself.
#'
#' @importFrom stats quantile sd p.adjust na.omit
#' @importFrom forcats fct_drop
#' @export
OC_net_centrality <- function(object,
                              group.by = c("overall", "category", "LS"),
                              weight = "chatP.ecdf",
                              aggregate = "sum",
                              pval_cutoff = NULL,
                              condition = NULL,
                              uncertainty = TRUE,
                              uncertainty.for = c("overall", "category"),
                              null.global = TRUE,
                              CI = 0.95,
                              molecule = TRUE,
                              molecule.by = c("overall", "receiver"),
                              compare = TRUE,
                              verbose = TRUE) {

  object = .oc_se_compat(object)

  # check the inputs
  if( length(group.by)==0 || !all(group.by %in% c("overall", "category", "LS")) ){
    stop("The input 'group.by' should be among 'overall', 'category' and 'LS'.")
  }
  if( length(uncertainty.for)==0 || !all(uncertainty.for %in% c("overall", "category", "LS")) ){
    stop("The input 'uncertainty.for' should be among 'overall', 'category' and 'LS'.")
  }
  if( length(molecule.by)==0 || !all(molecule.by %in% c("overall", "receiver")) ){
    stop("The input 'molecule.by' should be among 'overall' and 'receiver'.")
  }
  weight.given = !missing(weight)
  if( !weight %in% c("chatP.ecdf", "chatP") ){
    stop("The input 'weight' should be 'chatP.ecdf' or 'chatP'.")
  }
  if( !aggregate %in% c("sum", "mean", "max") ){
    stop("The input 'aggregate' should be 'sum', 'mean' or 'max'.")
  }
  q = c((1-CI)/2, 1-(1-CI)/2)

  ##############################################################################
  # the pathways of each condition
  is.MO = is.list(object) && !methods::is(object, "OrganChat")
  layers = list()
  if(is.MO){

    organ.combn = object[[length(object)]]
    if(!is.matrix(organ.combn)){
      stop("'object' is neither an OrganChat object nor a MO_pairwise_analysis() list.")
    }
    conds = names(object[[1]])
    if(is.null(conds)){
      conds = paste0("Condition", seq_along(object[[1]]))
    }
    if(is.null(condition)){
      sel = seq_along(conds)
    }else if(is.numeric(condition)){
      sel = condition
    }else{
      sel = match(condition, conds)
    }
    if(anyNA(sel)){
      stop("Unknown 'condition'.")
    }
    for (ci in sel) {
      rl = list()
      for (p in 1:ncol(organ.combn)) {
        r = .oc_cent_collect(object[[p]][[ci]], organs = organ.combn[, p])
        if(!is.null(r)){
          r$key = paste(p, r$key, sep = "|")
          rl[[length(rl) + 1]] = r
        }
      }
      rows = do.call(rbind, rl)
      # an intra-organ pathway is in every pair with this organ: keep it once
      rows = rows[!duplicated(paste(rows$sender, rows$receiver, rows$Path)), ]
      nodes = sort(unique(c(rows$sender, rows$receiver)))
      layers[[length(layers) + 1]] = list(label = conds[ci], rows = rows, nodes = nodes,
                                          organ = sub(":.*$", "", nodes), sc = NULL)
    }
    if(isTRUE(uncertainty)){
      if(verbose){ message("A MO_pairwise_analysis() list keeps no expression data: point estimates only (uncertainty = FALSE).") }
      uncertainty = FALSE
    }

  }else{

    if(length(object@organs) < 2){
      stop("The object must contain two organs.")
    }
    is.CA = length(object@conditions)==2 && length(object@net) >= 2 &&
      length(object@net[[2]]) > 0 && !is.null(object@net[[2]][["forward"]])
    organs = object@organs[1:2]
    nodes = c(.oc_node_name(organs[1], levels(fct_drop(factor(object@idents.list[[1]])))),
              .oc_node_name(organs[2], levels(fct_drop(factor(object@idents.list[[2]])))))
    if(is.CA){
      conds = object@conditions
      if(is.null(condition)){
        sel = 1:2
      }else if(is.numeric(condition)){
        sel = condition
      }else{
        sel = match(condition, conds)
      }
      if(anyNA(sel)){
        stop("Unknown 'condition'.")
      }
      for (ci in sel) {
        layers[[length(layers) + 1]] = list(label = conds[ci], rows = .oc_cent_collect(object@net[[ci]], organs),
                                            nodes = nodes, organ = sub(":.*$", "", nodes), ci = ci, is.CA = TRUE)
      }
    }else{
      layers[[1]] = list(label = "single", rows = .oc_cent_collect(object@net[[1]], organs),
                         nodes = nodes, organ = sub(":.*$", "", nodes), is.CA = FALSE)
    }
  }

  for (L in 1:length(layers)) {
    if(is.null(layers[[L]]$rows)){
      stop("No pathway found in condition '", layers[[L]]$label, "'.")
    }
  }

  # the edge weights
  has.ecdf = TRUE
  has.pval = TRUE
  for (L in 1:length(layers)) {
    if(!any(!is.na(layers[[L]]$rows$chatP.ecdf))){ has.ecdf = FALSE }
    if(!any(!is.na(layers[[L]]$rows$ecdf.pval.adj))){ has.pval = FALSE }
  }
  if( !has.ecdf && weight=="chatP.ecdf" ){
    if(weight.given){
      stop("The pathways have no 'chatP.ecdf'. Run cal_netchat_bootstrap() / cal_netchat_ecdf_pvalue(), or use weight = 'chatP'.")
    }
    weight = "chatP"
    if(verbose){ message("No 'chatP.ecdf' in the pathways: using weight = 'chatP'.") }
  }
  if( isTRUE(uncertainty) && weight!="chatP.ecdf" ){
    if(verbose){ message("The bootstrap replicates are on the eCDF scale: uncertainty needs weight = 'chatP.ecdf'; uncertainty = FALSE.") }
    uncertainty = FALSE
  }
  if( !is.null(pval_cutoff) && !has.pval ){
    stop("'pval_cutoff' needs the 'ecdf.pval.adj' column. Run cal_netchat_bootstrap() / CA_net_analysis() first.")
  }

  node.tabs = list()
  organ.tabs = list()
  edge.tabs = list()
  mol.tabs = list()
  rep.store = list()

  for (L in 1:length(layers)) {

    lay = layers[[L]]
    if(verbose){ message("== Condition '", lay$label, "'") }
    rows = lay$rows
    nodes = lay$nodes
    n = length(nodes)
    organ.idx = as.integer(factor(lay$organ, levels = unique(lay$organ)))
    same = outer(lay$organ, lay$organ, "==")

    ############################################################################
    # the pathways in the networks
    rows$w = rows[[weight]]
    keep = !is.na(rows$w)
    if(!is.null(pval_cutoff)){
      keep = keep & !is.na(rows$ecdf.pval.adj) & rows$ecdf.pval.adj <= pval_cutoff
    }
    rows = rows[keep, , drop = FALSE]
    if(nrow(rows)==0){
      warning("No pathway left in condition '", lay$label, "'.")
      next
    }
    rows$s = match(rows$sender, nodes)
    rows$r = match(rows$receiver, nodes)
    rows$edge = (rows$r - 1L)*n + rows$s
    if(verbose){ message(format(nrow(rows), big.mark = ","), " pathway rows enter the networks.") }

    # the signal units
    unit.of = list(overall = rep("overall", nrow(rows)), category = rows$category, LS = rows$LS)
    units = list()
    for (t in group.by) {
      units[[length(units) + 1]] = data.frame(unit.type = t, unit = sort(unique(unit.of[[t]])), stringsAsFactors = FALSE)
    }
    units = do.call(rbind, units)
    units$id = paste(units$unit.type, units$unit, sep = "|")
    ls.name = tapply(rows$LS_name, rows$LS, function(z) z[1])

    ############################################################################
    # (A) replicate edge weights, from the replicates kept in the object
    unc = isTRUE(uncertainty)
    edge.reps = NULL
    B = NA_integer_
    mol.acc = NULL
    if(unc){

      if(isTRUE(lay$is.CA)){
        pv = object@options$ecdf.pvalue.conditions[[lay$label]]
        net.layer = object@net[[lay$ci]]
        how = "CA_net_analysis(keep.replicates = TRUE)"
      }else{
        pv = object@options$ecdf.pvalue
        net.layer = object@net[[1]]
        how = "cal_netchat_bootstrap(keep.replicates = TRUE)"
      }
      if(is.null(pv$replicates)){
        stop("Condition '", lay$label, "': the object does not keep the bootstrap replicates, and this ",
             "function does not run the bootstrap again. Re-run ", how, " (the default), ",
             "or use uncertainty = FALSE for point estimates.")
      }
      B = pv$n_boot
      if(verbose){ message("Using the ", B, " bootstrap / null replicates kept in the object.") }

      reps = .oc_cent_replicates(net.layer, pv, rows, weight, intersect(uncertainty.for, group.by), unit.of,
                                 aggregate, molecule, molecule.by, B)
      edge.reps = reps$edge.reps
      mol.acc = reps$molecules
    }

    ############################################################################
    # the network of each unit
    nt = list()
    ot = list()
    et = list()
    rep.nodes = list()
    rep.org = list()
    rep.mol = list()
    for (ui in 1:nrow(units)) {

      t = units$unit.type[ui]
      u = units$unit[ui]
      sel = which(unit.of[[t]] == u)

      # edges and measures
      ew = .oc_cent_agg(rows$w[sel], rows$edge[sel], aggregate)
      eid = as.integer(rownames(ew))
      es = (eid - 1L) %% n + 1L
      er = (eid - 1L) %/% n + 1L
      W = .oc_cent_W(es, er, ew[, 1], n, nodes)
      M = .oc_cent_measures(W, same, organ.idx)

      if(t=="LS"){
        unit.name = unname(ls.name[u])
      }else{
        unit.name = u
      }
      tab = data.frame(condition = lay$label, unit.type = t, unit = u, unit.name = unit.name,
                       node = nodes, organ = lay$organ, cell.group = sub("^[^:]*:", "", nodes),
                       M, stringsAsFactors = FALSE, check.names = FALSE)

      npath = as.vector(table(factor(rows$edge[sel], levels = eid)))
      et[[ui]] = data.frame(condition = lay$label, unit.type = t, unit = u, sender = nodes[es],
                            receiver = nodes[er], weight = ew[, 1], n.paths = npath, stringsAsFactors = FALSE)

      # organ-to-organ flows
      oflow = tapply(as.vector(W), list(rep(lay$organ, n), rep(lay$organ, each = n)), sum)
      og = expand.grid(from.organ = rownames(oflow), to.organ = colnames(oflow), stringsAsFactors = FALSE)
      og$flow = oflow[cbind(og$from.organ, og$to.organ)]
      og = data.frame(condition = lay$label, unit.type = t, unit = u, og, stringsAsFactors = FALSE)

      if( unc && t %in% names(edge.reps) && !is.null(edge.reps[[t]][[u]]) ){

        # the edges of this unit and their replicate weights (edge x replicate)
        A = edge.reps[[t]][[u]]
        E = c()
        for (a in A) {
          E = c(E, a$edge)
        }
        Eb = do.call(rbind, lapply(A, function(a) a$boot))
        Es = do.call(rbind, lapply(A, function(a) a$null.sender))
        Er = do.call(rbind, lapply(A, function(a) a$null.receiver))
        Ex = do.call(rbind, lapply(A, function(a) a$null.both))
        s.e = (E - 1L) %% n + 1L
        r.e = (E - 1L) %/% n + 1L
        Wobs = W

        # bootstrap: the measures of each replicate network
        meas = c(.oc_cent_tested, .oc_cent_ci.only)
        Bt = array(NA_real_, c(n, length(meas), B), dimnames = list(NULL, meas, NULL))
        OF = array(NA_real_, c(nrow(og), B))
        for (b in 1:B) {
          Wb = .oc_cent_W(s.e, r.e, Eb[, b], n, nodes)
          Bt[, , b] = .oc_cent_measures(Wb, same, organ.idx, global = TRUE, pagerank = FALSE)[, meas]
          ofb = tapply(as.vector(Wb), list(rep(lay$organ, n), rep(lay$organ, each = n)), sum)
          OF[, b] = ofb[cbind(og$from.organ, og$to.organ)]
        }
        for (m in meas) {
          X = Bt[, m, , drop = TRUE]
          if(n==1){ X = matrix(X, nrow = 1) }
          tab[[paste0(m, ".sd")]] = apply(X, 1, function(z) if(all(is.na(z))) NA_real_ else sd(z, na.rm = TRUE))
          ci = apply(X, 1, function(z) if(all(is.na(z))) c(NA_real_, NA_real_) else quantile(z, q, names = FALSE, na.rm = TRUE))
          tab[[paste0(m, ".CI.low")]] = ci[1, ]
          tab[[paste0(m, ".CI.high")]] = ci[2, ]
        }
        for (m in .oc_cent_top) {
          X = Bt[, m, , drop = TRUE]
          if(n==1){ X = matrix(X, nrow = 1) }
          top = apply(X, 2, .oc_cent_prob_top)
          if(is.matrix(top)){
            tab[[paste0(m, ".prob.top")]] = rowMeans(top)
          }else{
            tab[[paste0(m, ".prob.top")]] = mean(top)
          }
        }
        dimnames(Bt)[[1]] = nodes
        rownames(OF) = paste(og$from.organ, og$to.organ, sep = "|")
        rep.nodes[[units$id[ui]]] = Bt
        rep.org[[units$id[ui]]] = OF
        ci = apply(OF, 1, quantile, q, names = FALSE)
        og$flow.CI.low = ci[1, ]
        og$flow.CI.high = ci[2, ]

        # null: the cell group of the node replaced by random cells of the same size from its organ
        selfe = s.e == r.e
        inter = !same[cbind(s.e, r.e)]
        nul = list(outdeg = as.matrix(.oc_cent_inc(s.e, !selfe, n) %*% Es + .oc_cent_inc(s.e, selfe, n) %*% Ex),
                   indeg = as.matrix(.oc_cent_inc(r.e, !selfe, n) %*% Er + .oc_cent_inc(r.e, selfe, n) %*% Ex),
                   out.inter = as.matrix(.oc_cent_inc(s.e, inter, n) %*% Es),
                   in.inter = as.matrix(.oc_cent_inc(r.e, inter, n) %*% Er))
        if(isTRUE(null.global)){
          nb = matrix(NA_real_, n, B)
          ni = matrix(NA_real_, n, B)
          for (v in 1:n) {
            out.e = which(s.e == v & !selfe)
            in.e = which(r.e == v & !selfe)
            sl.e = which(selfe & s.e == v)
            if(length(out.e) + length(in.e) + length(sl.e) == 0){ next }
            for (b in 1:B) {
              W2 = Wobs
              W2[v, ] = 0
              W2[, v] = 0
              if(length(out.e) > 0){ W2[cbind(v, r.e[out.e])] = Es[out.e, b] }
              if(length(in.e) > 0){ W2[cbind(s.e[in.e], v)] = Er[in.e, b] }
              if(length(sl.e) > 0){ W2[v, v] = Ex[sl.e, b] }
              nb[v, b] = .oc_cent_betweenness(W2)[v]
              ni[v, b] = .oc_cent_info(W2)[v]
            }
          }
          nul$betweenness = nb
          nul$info = ni
        }
        for (m in names(nul)) {
          obs = tab[[m]]
          tol = 1e-10*pmax(1, abs(obs))
          p = (1 + rowSums(nul[[m]] >= obs - tol, na.rm = TRUE))/(B + 1)
          p[is.na(rowSums(nul[[m]]))] = NA_real_
          tab[[paste0(m, ".pval")]] = p
          tab[[paste0(m, ".pval.adj")]] = p.adjust(p, method = "BH")
        }
      }

      nt[[ui]] = tab
      ot[[ui]] = og
      if( verbose && (ui %% 25 == 0 || ui == nrow(units)) ){
        message("  networks done: ", ui, " / ", nrow(units))
      }
    }
    node.tabs[[L]] = .oc_rbind_fill(nt)
    organ.tabs[[L]] = .oc_rbind_fill(ot)
    edge.tabs[[L]] = do.call(rbind, et)

    ############################################################################
    # (C) molecular layer
    if(isTRUE(molecule)){
      scopes = list()
      if("overall" %in% molecule.by){
        scopes[["overall|overall"]] = seq_len(nrow(rows))
      }
      if("receiver" %in% molecule.by){
        for (rcv in unique(rows$receiver)) {
          scopes[[paste("receiver", rcv, sep = "|")]] = which(rows$receiver == rcv)
        }
      }
      mt = list()
      for (id in names(scopes)) {
        rs = rows[scopes[[id]], , drop = FALSE]
        pf.boot = NULL
        if(unc){ pf.boot = mol.acc[[id]] }
        m = .oc_molecule_layer(rs, pf.boot = pf.boot, q = q, ls.name = ls.name)
        if(!is.null(attr(m, "boot"))){
          rep.mol[[id]] = attr(m, "boot")
        }
        mt[[id]] = data.frame(condition = lay$label, scope.type = sub("\\|.*$", "", id),
                              scope = sub("^[^|]*\\|", "", id), m, stringsAsFactors = FALSE)
      }
      mol.tabs[[L]] = .oc_rbind_fill(mt)
    }
    rep.store[[lay$label]] = list(nodes = rep.nodes, organs = rep.org, molecules = rep.mol)
  }

  if(length(node.tabs)==0){
    stop("No pathway is left in any condition (check 'pval_cutoff').")
  }

  if(isTRUE(molecule)){
    mol.res = .oc_rbind_fill(mol.tabs)
  }else{
    mol.res = NULL
  }
  res = list(nodes = .oc_rbind_fill(node.tabs), organs = .oc_rbind_fill(organ.tabs),
             edges = do.call(rbind, edge.tabs),
             molecules = mol.res,
             roles = .oc_cent_roles,
             replicates = rep.store,
             settings = list(group.by = group.by, weight = weight, aggregate = aggregate,
                             pval_cutoff = pval_cutoff, uncertainty = isTRUE(uncertainty),
                             uncertainty.for = uncertainty.for, null.global = null.global,
                             n_boot = B, CI = CI, molecule.by = molecule.by))
  rownames(res$nodes) = NULL
  class(res) = c("OCcentrality", "list")

  # (D) comparison of the two conditions
  conds.done = unique(res$nodes$condition)
  if( isTRUE(compare) && length(layers)==2 && length(conds.done) < 2 ){
    warning("The two conditions are not compared: condition '",
            setdiff(c(layers[[1]]$label, layers[[2]]$label), conds.done), "' has no pathway left.")
  }
  if( isTRUE(compare) && length(conds.done)==2 ){
    if(verbose){ message("== Comparing '", conds.done[2], "' with '", conds.done[1], "'") }
    res = OC_centrality_compare(res, conditions = conds.done)
  }

  if(is.MO){
    return(res)
  }
  object@options$centrality = res
  return(object)
}

# rbind a list of data frames with different columns (the missing columns are NA)
.oc_rbind_fill <- function(lst) {
  keep = c()
  for (k in seq_along(lst)) {
    keep[k] = !is.null(lst[[k]])
  }
  lst = lst[keep]
  if(length(lst)==0){
    return(NULL)
  }
  cols = c()
  for (d in lst) {
    cols = c(cols, colnames(d))
  }
  cols = unique(cols)
  for (k in 1:length(lst)) {
    for (cc in setdiff(cols, colnames(lst[[k]]))) {
      lst[[k]][[cc]] = NA
    }
    lst[[k]] = lst[[k]][, cols, drop = FALSE]
  }
  return(do.call(rbind, lst))
}

# value of each pathway column within each LS-target pair, if the pair has only one value (NA otherwise)
.oc_mol_only <- function(P, col) {
  v = tapply(P[[col]], P$pair, function(z) if(length(unique(z))==1) z[1] else NA_character_)
  return(v[!is.na(v)])
}

# molecular layer of one scope: flow and flow share of each LS, receptor, SE and target, and the
# essentiality (share of the flow of the LS-target pairs whose pathways all go through one receptor / SE)
.oc_molecule_layer <- function(rs, pf.boot = NULL, q = c(0.025, 0.975), ls.name = NULL) {

  # the pathways (rows with the same Path from several cell pairs are summed)
  pf = tapply(rs$w, rs$Path, sum)
  P = rs[!duplicated(rs$Path), c("Path", "LS", "Receptor", "SE", "Target")]
  P = P[match(names(pf), P$Path), ]
  P$flow = as.vector(pf)
  total = sum(P$flow)
  P$pair = paste(P$LS, P$Target, sep = "|")

  # the LS-target pairs whose pathways all use one receptor (one SE)
  pair.flow = tapply(P$flow, P$pair, sum)
  ess = list(Receptor = .oc_mol_only(P, "Receptor"), SE = .oc_mol_only(P, "SE"))

  out = list()
  boot = list()
  for (ly in c("LS", "Receptor", "SE", "Target")) {

    mol = sort(unique(P[[ly]]))
    idx = match(P[[ly]], mol)
    fidx = factor(idx, levels = seq_along(mol))
    flow = as.vector(tapply(P$flow, fidx, sum))
    flow[is.na(flow)] = 0
    n.LS = as.vector(tapply(P$LS, fidx, function(z) length(unique(z))))
    n.target = as.vector(tapply(P$Target, fidx, function(z) length(unique(z))))
    n.pair = as.vector(tapply(P$pair, fidx, function(z) length(unique(z))))

    if( ly=="LS" && !is.null(ls.name) ){
      molecule.name = unname(ls.name[mol])
    }else{
      molecule.name = mol
    }
    if(ly=="LS"){ n.LS = NA_integer_ }
    if(ly=="Target"){ n.target = NA_integer_ }
    if(total > 0){
      flow.share = flow/total
    }else{
      flow.share = NA_real_
    }
    d = data.frame(layer = ly, molecule = mol, molecule.name = molecule.name,
                   n.paths = as.vector(table(fidx)),
                   n.LS.up = n.LS, n.target.down = n.target, n.LS.target.pairs = n.pair,
                   flow = flow, flow.share = flow.share,
                   essential.pairs = NA_integer_, essentiality = NA_real_,
                   stringsAsFactors = FALSE)

    if(ly %in% names(ess)){
      e = ess[[ly]]
      d$essential.pairs = as.vector(table(factor(e, levels = mol)))
      ef = tapply(pair.flow[names(e)], factor(e, levels = mol), sum)
      ef[is.na(ef)] = 0
      if(total > 0){
        d$essentiality = as.vector(ef)/total
      }else{
        d$essentiality = NA_real_
      }
    }

    # bootstrap intervals of the flow share and the essentiality
    if(!is.null(pf.boot)){
      pb = pf.boot[P$Path, , drop = FALSE]
      tot.b = colSums(pb)
      Inc = Matrix::sparseMatrix(i = idx, j = seq_len(nrow(P)), x = 1, dims = c(length(mol), nrow(P)))
      share.b = as.matrix(Inc %*% pb)/rep(tot.b, each = length(mol))
      ci = apply(share.b, 1, quantile, q, names = FALSE, na.rm = TRUE)
      d$flow.share.sd = apply(share.b, 1, sd, na.rm = TRUE)
      d$flow.share.CI.low = ci[1, ]
      d$flow.share.CI.high = ci[2, ]
      rownames(share.b) = mol
      boot[[ly]] = list(flow.share = share.b)
      if(ly %in% names(ess)){
        e = ess[[ly]]
        pr = match(P$pair, names(e))
        has = !is.na(pr)
        if(any(has)){
          Ie = Matrix::sparseMatrix(i = match(e[pr[has]], mol), j = which(has), x = 1,
                                    dims = c(length(mol), nrow(P)))
          ess.b = as.matrix(Ie %*% pb)/rep(tot.b, each = length(mol))
        }else{
          ess.b = matrix(0, length(mol), ncol(pb))
        }
        ci = apply(ess.b, 1, quantile, q, names = FALSE, na.rm = TRUE)
        d$essentiality.CI.low = ci[1, ]
        d$essentiality.CI.high = ci[2, ]
        rownames(ess.b) = mol
        boot[[ly]]$essentiality = ess.b
      }
    }
    out[[ly]] = d
  }

  res = .oc_rbind_fill(out)
  if(length(boot) > 0){
    attr(res, "boot") = boot
  }
  return(res)
}

# the centrality result of x (an OrganChat object or the result itself)
.oc_cent_get <- function(x) {
  if(inherits(x, "OCcentrality")){
    return(x)
  }
  if( methods::is(x, "OrganChat") && !is.null(x@options$centrality) ){
    return(x@options$centrality)
  }
  stop("No centrality result found. Run OC_net_centrality() first.")
}


#' @title Print an OCcentrality object
#'
#' @param x an OCcentrality object
#' @param ... not used
#'
#' @return x, invisibly
#' @method print OCcentrality
#' @export
print.OCcentrality <- function(x, ...) {
  cat("OrganChat centrality result\n")
  cat("  conditions:", paste(unique(x$nodes$condition), collapse = ", "), "\n")
  cat("  tables:", paste(setdiff(names(x), c("roles", "replicates", "settings")), collapse = ", "), "\n")
  invisible(x)
}


#' @title Tables of the centrality analysis
#'
#' @param x an OrganChat object after OC_net_centrality, or its result.
#' @param table "nodes", "organs", "edges", "molecules", or for two conditions "compare.nodes", "compare.organs", "compare.molecules".
#' @param condition select the condition(s), NULL by default.
#' @param unit.type select the unit type(s), NULL by default.
#' @param unit select the unit(s), NULL by default.
#'
#' @return a data frame
#' @export
Export_centrality_table <- function(x, table = "nodes", condition = NULL, unit.type = NULL, unit = NULL) {

  x = .oc_se_compat(x)

  if( !table %in% c("nodes", "organs", "edges", "molecules", "compare.nodes", "compare.organs", "compare.molecules") ){
    stop("The input 'table' should be one of 'nodes', 'organs', 'edges', 'molecules', 'compare.nodes', ",
         "'compare.organs' or 'compare.molecules'.")
  }
  res = .oc_cent_get(x)
  if(grepl("^compare[.]", table)){
    d = res$compare[[sub("^compare[.]", "", table)]]
  }else{
    d = res[[table]]
  }
  if(is.null(d)){
    stop("The '", table, "' table was not computed.")
  }

  if( !is.null(condition) && "condition" %in% colnames(d) ){
    d = d[d$condition %in% condition, , drop = FALSE]
  }
  if( !is.null(unit.type) && "unit.type" %in% colnames(d) ){
    d = d[d$unit.type %in% unit.type, , drop = FALSE]
  }
  if( !is.null(unit) && "unit" %in% colnames(d) ){
    d = d[d$unit %in% unit, , drop = FALSE]
  }
  rownames(d) = NULL

  return(d)
}

# the node table of one network
.oc_cent_pick <- function(res, condition, unit.type, unit) {
  d = res$nodes
  if(is.null(condition)){
    condition = d$condition[1]
  }
  d = d[d$condition == condition & d$unit.type == unit.type & d$unit == unit, , drop = FALSE]
  if(nrow(d)==0){
    stop("No network for condition '", condition, "', ", unit.type, " '", unit, "'.")
  }
  return(d)
}

.oc_stars <- function(p) {
  return(ifelse(is.na(p), "",
                ifelse(p <= 0.001, "***",
                       ifelse(p <= 0.01, "**",
                              ifelse(p <= 0.05, "*", "")))))
}

# title of the plots of one network
.oc_cent_title <- function(d, unit.type, unit) {
  if(unit.type=="overall"){
    unit.lab = "all LS"
  }else if(unit.type=="LS"){
    unit.lab = d$unit.name[1]
  }else{
    unit.lab = unit
  }
  cond = d$condition[1]
  if(identical(cond, "single")){
    cond = "single condition"
  }
  return(paste0(unit.lab, " (", cond, ")"))
}

#' @title Signaling-role heatmap
#' @description
#' Nodes by roles (Sender, Receiver, Mediator, Influencer), each role scaled to its maximum within the network
#' (as netAnalysis_signalingRole_network in CellChat). The stars mark the BH-adjusted null p-values (* <= 0.05, ** <= 0.01, *** <= 0.001).
#'
#' @param x an OrganChat object after OC_net_centrality, or its result.
#' @param unit.type the unit type of the network, "overall" by default.
#' @param unit the unit of the network, "overall" by default.
#' @param condition the condition (for two conditions), NULL by default (the first one).
#' @param show.pval whether to add the stars, TRUE by default.
#'
#' @return a ggplot object
#' @import ggplot2
#' @export
OC_centrality_roles <- function(x, unit.type = "overall", unit = "overall", condition = NULL, show.pval = TRUE) {

  x = .oc_se_compat(x)
  res = .oc_cent_get(x)
  d = .oc_cent_pick(res, condition, unit.type, unit)
  roles = res$roles

  long = list()
  for (r in names(roles)) {
    m = roles[[r]]
    v = d[[m]]
    mx = max(v, na.rm = TRUE)
    if(paste0(m, ".pval.adj") %in% colnames(d)){
      p = d[[paste0(m, ".pval.adj")]]
    }else{
      p = rep(NA_real_, nrow(d))
    }
    if( is.finite(mx) && mx > 0 ){
      scaled = v/mx
    }else{
      scaled = 0
    }
    long[[length(long) + 1]] = data.frame(node = d$cell.group, organ = d$organ, role = r, value = v,
                                          scaled = scaled, star = .oc_stars(p), stringsAsFactors = FALSE)
  }
  long = do.call(rbind, long)
  long$role = factor(long$role, levels = names(roles))

  sub = NULL
  if( isTRUE(show.pval) && any(long$star != "") ){
    sub = paste0("Stars: BH-adjusted p-value of the role against random cells of the same organ ",
                 "(* <= 0.05, ** <= 0.01, *** <= 0.001)")
  }

  g = ggplot(long, aes(x = .data$role, y = .data$node, fill = .data$scaled)) +
    geom_tile(color = "white") +
    scale_fill_gradient(low = "#F2F2F2", high = "#08519C", limits = c(0, 1), name = "Importance") +
    facet_grid(organ ~ ., scales = "free_y", space = "free_y") +
    labs(x = NULL, y = NULL, title = .oc_cent_title(d, unit.type, unit), subtitle = sub) +
    theme_minimal() +
    theme(panel.grid = element_blank(), strip.text.y = element_text(angle = 0),
          plot.subtitle = element_text(size = 9))
  if(isTRUE(show.pval)){
    g = g + geom_text(aes(label = .data$star, color = .data$scaled > 0.5), size = 4, vjust = 0.75, show.legend = FALSE) +
      scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "black"))
  }

  return(g)
}

#' @title Outgoing vs incoming signaling strength of each node
#' @description
#' By default the axes are the share of the total outgoing / incoming strength of the network.
#' The point size is the inter-organ share of the node.
#'
#' @param x an OrganChat object after OC_net_centrality, or its result.
#' @param unit.type the unit type of the network, "overall" by default.
#' @param unit the unit of the network, "overall" by default.
#' @param condition the condition (for two conditions), NULL by default (the first one).
#' @param label whether to label the nodes, TRUE by default.
#' @param scale "share" (default) or "strength".
#'
#' @return a ggplot object
#' @import ggplot2
#' @export
OC_centrality_scatter <- function(x, unit.type = "overall", unit = "overall", condition = NULL, label = TRUE,
                                  scale = "share") {

  x = .oc_se_compat(x)
  res = .oc_cent_get(x)
  if( !scale %in% c("share", "strength") ){
    stop("The input 'scale' should be 'share' or 'strength'.")
  }
  d = .oc_cent_pick(res, condition, unit.type, unit)
  d$inter.share = ifelse(d$outdeg + d$indeg > 0, (d$out.inter + d$in.inter)/(d$outdeg + d$indeg), 0)

  # shares of the total strength, or the strengths
  if(scale=="share"){
    mo = "out.share"
    mi = "in.share"
    if(!all(c("out.share", "in.share") %in% colnames(d))){
      d$out.share = d$outdeg/sum(d$outdeg)
      d$in.share = d$indeg/sum(d$indeg)
    }
    x.lab = "Proportion of total outgoing strength (Sender)"
    y.lab = "Proportion of total incoming strength (Receiver)"
  }else{
    mo = "outdeg"
    mi = "indeg"
    x.lab = "Outgoing strength (Sender)"
    y.lab = "Incoming strength (Receiver)"
  }
  d$X = d[[mo]]
  d$Y = d[[mi]]
  has.ci = all(paste0(c(mo, mi), ".CI.low") %in% colnames(d))
  if(has.ci){
    d$X.lo = d[[paste0(mo, ".CI.low")]]
    d$X.hi = d[[paste0(mo, ".CI.high")]]
    d$Y.lo = d[[paste0(mi, ".CI.low")]]
    d$Y.hi = d[[paste0(mi, ".CI.high")]]
  }
  d$sig = "not tested"
  if("outdeg.pval.adj" %in% colnames(d)){
    s = d$outdeg.pval.adj <= 0.05
    r = d$indeg.pval.adj <= 0.05
    d$sig = ifelse(s & r, "sender & receiver", ifelse(s, "sender", ifelse(r, "receiver", "neither")))
  }

  g = ggplot(d, aes(x = .data$X, y = .data$Y, color = .data$organ))
  if(has.ci){
    g = g + geom_errorbarh(aes(xmin = .data$X.lo, xmax = .data$X.hi), height = 0, alpha = 0.5) +
      geom_errorbar(aes(ymin = .data$Y.lo, ymax = .data$Y.hi), width = 0, alpha = 0.5)
  }
  g = g + geom_point(aes(size = .data$inter.share, shape = .data$sig), stroke = 1) +
    scale_shape_manual(values = c("sender & receiver" = 16, sender = 17, receiver = 15, neither = 1,
                                  "not tested" = 16), name = "Significant") +
    scale_size_continuous(range = c(2, 7), limits = c(0, 1), name = "Inter-organ share") +
    labs(x = x.lab, y = y.lab, title = .oc_cent_title(d, unit.type, unit), color = "Organ") +
    theme_classic()
  if(isTRUE(label)){
    if(requireNamespace("ggrepel", quietly = TRUE)){
      g = g + ggrepel::geom_text_repel(aes(label = .data$cell.group), size = 3, show.legend = FALSE)
    }else{
      g = g + geom_text(aes(label = .data$cell.group), size = 3, vjust = -1, show.legend = FALSE)
    }
  }

  return(g)
}

#' @title Intra- vs inter-organ signaling of each node
#' @description
#' The outgoing (right) and incoming (left) strength of each node, split into the part within its organ and the part
#' from/to the other organ(s).
#'
#' @param x an OrganChat object after OC_net_centrality, or its result.
#' @param unit.type the unit type of the network, "overall" by default.
#' @param unit the unit of the network, "overall" by default.
#' @param condition the condition (for two conditions), NULL by default (the first one).
#' @param scale "share" (default, divided by the total strength of the network) or "strength".
#'
#' @return a ggplot object
#' @import ggplot2
#' @export
OC_centrality_organbar <- function(x, unit.type = "overall", unit = "overall", condition = NULL,
                                   scale = "share") {

  x = .oc_se_compat(x)
  res = .oc_cent_get(x)
  if( !scale %in% c("share", "strength") ){
    stop("The input 'scale' should be 'share' or 'strength'.")
  }
  d = .oc_cent_pick(res, condition, unit.type, unit)
  if(scale=="share"){
    # total strength of the network
    tot = sum(d$outdeg, na.rm = TRUE)
    if(tot > 0){
      for (m in c("out.intra", "out.inter", "in.intra", "in.inter", "outdeg", "indeg")) {
        d[[m]] = d[[m]]/tot
      }
    }
  }

  long = rbind(data.frame(node = d$cell.group, organ = d$organ, side = "Outgoing", part = "intra-organ", value = d$out.intra),
               data.frame(node = d$cell.group, organ = d$organ, side = "Outgoing", part = "inter-organ", value = d$out.inter),
               data.frame(node = d$cell.group, organ = d$organ, side = "Incoming", part = "intra-organ", value = -d$in.intra),
               data.frame(node = d$cell.group, organ = d$organ, side = "Incoming", part = "inter-organ", value = -d$in.inter))
  long$part = factor(long$part, levels = c("intra-organ", "inter-organ"))

  # the organs, for the subtitle
  orgs = unique(as.character(d$organ))
  if(length(orgs) <= 1){
    org.lab = orgs
  }else{
    org.lab = paste(paste(orgs[-length(orgs)], collapse = ", "), "and", orgs[length(orgs)])
  }

  # labels of the top axis
  left = max(c(d$indeg, 0), na.rm = TRUE)
  right = max(c(d$outdeg, 0), na.rm = TRUE)
  top.br = c()
  top.lab = c()
  if(left > 0){
    top.br = c(top.br, -left/2)
    top.lab = c(top.lab, "Total incoming strength")
  }
  if(right > 0){
    top.br = c(top.br, right/2)
    top.lab = c(top.lab, "Total outgoing strength")
  }
  if(scale=="share"){
    x.lab = "Incoming  |  Outgoing (proportion of total network strength)"
  }else{
    x.lab = "Incoming  |  Outgoing strength"
  }

  g = ggplot(long, aes(x = .data$value, y = .data$node, fill = .data$part)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, color = "grey40") +
    scale_fill_manual(values = c("intra-organ" = "#9ECAE1", "inter-organ" = "#E6550D"), name = NULL) +
    scale_x_continuous(labels = abs, expand = expansion(mult = 0.15),
                       sec.axis = sec_axis(~ ., breaks = top.br, labels = top.lab)) +
    facet_grid(organ ~ ., scales = "free_y", space = "free_y") +
    labs(x = x.lab, y = NULL,
         title = .oc_cent_title(d, unit.type, unit),
         subtitle = paste0("Comparison of intra- and inter-organ communication between ", org.lab)) +
    theme_minimal() +
    theme(strip.text.y = element_text(angle = 0), axis.ticks.x.top = element_blank(),
          axis.text.x.top = element_text(size = 10, colour = "black"))

  return(g)
}

#' @title Which signals drive a role of each node
#' @description
#' Heatmap of one role measure (outdeg by default) for each signal (rows: LS or LS categories) and each
#' cell group (columns). Each row is divided by its maximum, so that it shows which cell groups a signal
#' mainly comes from (or goes to).
#'
#' @param x an OrganChat object after OC_net_centrality, or its result.
#' @param unit.type the units shown as rows, "LS" (default) or "category".
#' @param measure the measure, "outdeg" by default (e.g. "indeg", "betweenness", "info", "out.inter").
#' @param condition the condition (for two conditions), NULL by default (the first one).
#' @param top the number of units shown (with the largest total), 30 by default.
#' @param scale "unit" (default, each row scaled to its maximum) or "none".
#'
#' @return a ggplot object
#' @import ggplot2
#' @export
OC_centrality_unitheatmap <- function(x, unit.type = "LS", measure = "outdeg", condition = NULL,
                                      top = 30, scale = "unit") {

  x = .oc_se_compat(x)
  if( !scale %in% c("unit", "none") ){
    stop("The input 'scale' should be 'unit' or 'none'.")
  }
  res = .oc_cent_get(x)
  d = res$nodes
  if(is.null(condition)){
    condition = d$condition[1]
  }
  d = d[d$condition == condition & d$unit.type == unit.type, , drop = FALSE]
  if(nrow(d)==0){
    stop("No '", unit.type, "' networks for condition '", condition, "'.")
  }

  # the units with the largest total
  tot = sort(tapply(d[[measure]], d$unit.name, sum, na.rm = TRUE), decreasing = TRUE)
  tot = tot[tot > 0]
  if(length(tot)==0){
    stop("'", measure, "' is 0 in every ", unit.type, " network.")
  }
  keep = names(tot)[seq_len(min(top, length(tot)))]
  d = d[d$unit.name %in% keep, , drop = FALSE]
  d$value = d[[measure]]
  if(scale=="unit"){
    mx = tapply(d$value, d$unit.name, max, na.rm = TRUE)
    d$value = ifelse(mx[d$unit.name] > 0, d$value/mx[d$unit.name], 0)
    fill.name = "Scaled"
  }else{
    fill.name = measure
  }
  d$unit.name = factor(d$unit.name, levels = rev(keep))
  d$node = factor(d$node, levels = unique(d$node))

  g = ggplot(d, aes(x = .data$node, y = .data$unit.name, fill = .data$value)) +
    geom_tile(color = "white") +
    scale_fill_gradient(low = "#F2F2F2", high = "#A50F15", name = fill.name) +
    labs(x = NULL, y = NULL, title = paste0(measure, " by ", unit.type, " (", condition, ")")) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 60, hjust = 1), panel.grid = element_blank())

  return(g)
}

# "organ (cell types)" of a set of nodes, for the subtitle of OC_molecule_hubplot
.oc_hub_nodes_label <- function(nodes, all.nodes) {
  org = sub(":.*$", "", nodes)
  ct = sub("^[^:]*:", "", nodes)
  all.org = sub(":.*$", "", all.nodes)
  parts = c()
  for (o in unique(org)) {
    n.all = length(unique(all.nodes[all.org == o]))
    tt = sort(unique(ct[org == o]))
    if( length(tt)==n.all && n.all > 1 ){
      parts = c(parts, paste0(o, " (all ", n.all, " cell types)"))
    }else{
      parts = c(parts, paste0(o, " (", paste(tt, collapse = ", "), ")"))
    }
  }
  return(paste(parts, collapse = "; "))
}

# the sender and receiver nodes of the pathways of one scope
.oc_hub_who <- function(res, condition, scope) {
  e = res$edges
  e = e[e$condition == condition & e$unit.type == "overall" & e$weight > 0, , drop = FALSE]
  if(scope!="overall"){
    e = e[e$receiver == scope, , drop = FALSE]
  }
  if(nrow(e)==0){
    return(NULL)
  }
  nd = res$nodes
  all.nodes = unique(nd$node[nd$condition == condition])
  if(length(all.nodes)==0){
    all.nodes = unique(c(e$sender, e$receiver))
  }
  return(list(sender = .oc_hub_nodes_label(e$sender, all.nodes), receiver = .oc_hub_nodes_label(e$receiver, all.nodes)))
}

#' @title Bottleneck receptors and SEs
#' @description
#' Flow share (x, the share of the total signal flow through the molecule) against essentiality (y, the share of the total
#' signal flow through the molecule with no alternative route) of the receptors or SEs of one scope. The molecules near the
#' diagonal are bottlenecks; the molecules far below it are redundant hubs.
#'
#' @param x an OrganChat object after OC_net_centrality analysis.
#' @param layer "Receptor" (default) or "SE".
#' @param scope "overall" (default) or a receiver node ("organ:cell type").
#' @param condition the condition (for two conditions), NULL by default (the first one).
#' @param top the number of molecules labelled (by flow share), 15 by default.
#'
#' @return a ggplot object
#' @import ggplot2
#' @export
OC_molecule_hubplot <- function(x, layer = c("Receptor", "SE"), scope = "overall", condition = NULL, top = 15) {

  x = .oc_se_compat(x)
  if(!is.null(layer)){ layer[layer %in% "TF"] = "SE" }
  layer = layer[1]
  if( !layer %in% c("Receptor", "SE") ){
    stop("The input 'layer' should be 'Receptor' or 'SE'.")
  }
  res = .oc_cent_get(x)
  d = res$molecules
  if(is.null(d)){
    stop("The molecular layer was not computed (molecule = FALSE).")
  }
  if(is.null(condition)){
    condition = d$condition[1]
  }
  d = d[d$condition == condition & d$scope == scope & d$layer == layer, , drop = FALSE]
  if(nrow(d)==0){
    stop("No molecules for scope '", scope, "' in condition '", condition, "'.")
  }
  d = d[order(-d$flow.share), ]
  d$lab = ifelse(seq_len(nrow(d)) <= top, d$molecule.name, "")

  # title and subtitle
  if(identical(condition, "single")){
    title = paste0(layer, "s")
  }else{
    title = paste0(layer, "s", " (", condition, ")")
  }
  who = .oc_hub_who(res, condition, scope)
  sub = NULL
  if(!is.null(who)){
    sub = paste(c(strwrap(paste("Sender:", who$sender), width = 95, exdent = 8),
                  strwrap(paste("Receiver:", who$receiver), width = 95, exdent = 10)), collapse = "\n")
  }

  g = ggplot(d, aes(x = .data$flow.share, y = .data$essentiality)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60")
  if("flow.share.CI.low" %in% colnames(d)){
    g = g + geom_errorbarh(aes(xmin = .data$flow.share.CI.low, xmax = .data$flow.share.CI.high), height = 0, alpha = 0.4) +
      geom_errorbar(aes(ymin = .data$essentiality.CI.low, ymax = .data$essentiality.CI.high), width = 0, alpha = 0.4)
  }
  g = g + geom_point(aes(size = .data$n.LS.target.pairs), color = "#3182BD", alpha = 0.8) +
    scale_size_continuous(name = "LS-target pairs") +
    labs(x = "Proportion of total signal flow", y = "Proportion of total flow with no alternative route",
         title = title, subtitle = sub) +
    theme_classic() +
    theme(plot.subtitle = element_text(size = 9))
  if(requireNamespace("ggrepel", quietly = TRUE)){
    g = g + ggrepel::geom_text_repel(aes(label = .data$lab), size = 3, max.overlaps = Inf)
  }else{
    g = g + geom_text(aes(label = .data$lab), size = 3, vjust = -1)
  }

  return(g)
}


################################################################################
# comparison of two conditions


# all the measures of the node table
.oc_cent_all <- c("outdeg", "indeg", "out.share", "in.share", "outdeg_unweighted", "indeg_unweighted", "betweenness", "info", "info.rel",
                  "page_rank", "out.intra", "out.inter", "in.intra", "in.inter",
                  "broadcast.index", "reception.index", "organ.out.share", "organ.in.share")

# sd, interval and two-sided p-value (no change) of the replicate changes D (one row per item)
.oc_delta_stats <- function(D, q) {

  if(is.null(dim(D))){
    D = matrix(D, nrow = 1)
  }
  ok = rowSums(!is.na(D)) > 0
  out = matrix(NA_real_, nrow(D), 4, dimnames = list(NULL, c("sd", "CI.low", "CI.high", "pval")))
  if(!any(ok)){
    return(out)
  }

  Dk = D[ok, , drop = FALSE]
  nb = rowSums(!is.na(Dk))
  out[ok, "sd"] = apply(Dk, 1, sd, na.rm = TRUE)
  ci = apply(Dk, 1, quantile, q, names = FALSE, na.rm = TRUE)
  out[ok, "CI.low"] = ci[1, ]
  out[ok, "CI.high"] = ci[2, ]
  lo = (1 + rowSums(Dk <= 0, na.rm = TRUE))/(nb + 1)
  hi = (1 + rowSums(Dk >= 0, na.rm = TRUE))/(nb + 1)
  out[ok, "pval"] = pmin(1, 2*pmin(lo, hi))

  return(out)
}

# replicates of the molecules mol (0 for a molecule absent in X)
.oc_mol_reps <- function(X, mol, nb) {
  Y = matrix(0, length(mol), nb)
  h = match(mol, rownames(X))
  Y[!is.na(h), ] = X[h[!is.na(h)], seq_len(nb)]
  return(Y)
}

#' @title Compare the signaling roles of two conditions
#' @description
#' For every cell group, organ-to-organ flow and molecule, gives each measure in the two conditions and
#' its change (columns *.delta = second condition minus first). If the bootstrap replicates were kept
#' (uncertainty = TRUE in OC_net_centrality), each change also gets a confidence interval and a
#' p-value for being different from 0 (BH-adjusted). A cell group missing in one condition is treated
#' as having no edges there. OC_net_centrality runs this automatically for two conditions.
#'
#' @param x the result of OC_net_centrality analysis with two conditions.
#' @param conditions the two conditions, the reference first. NULL by default (the order of the result).
#' @param CI the level of the intervals, NULL by default (the one of OC_net_centrality).
#'
#' @return the result (or the OrganChat object) with the comparison tables in $compare (nodes, organs, molecules, conditions).
#' @export
OC_centrality_compare <- function(x, conditions = NULL, CI = NULL) {

  x = .oc_se_compat(x)

  is.obj = methods::is(x, "OrganChat")
  res = .oc_cent_get(x)
  if(is.null(conditions)){
    conds = unique(res$nodes$condition)
  }else{
    conds = conditions
  }
  if( length(conds)!=2 || !all(conds %in% res$nodes$condition) ){
    stop("The result must hold two conditions; give 'conditions' as two of: ",
         paste(unique(res$nodes$condition), collapse = ", "))
  }
  c1 = conds[1]
  c2 = conds[2]
  if(is.null(CI)){ CI = res$settings$CI }
  if(is.null(CI)){ CI = 0.95 }
  q = c((1-CI)/2, 1-(1-CI)/2)
  rp = res$replicates

  # measures set to 0 for a node absent in one condition
  fill0 = setdiff(.oc_cent_all, c("page_rank", setdiff(.oc_cent_ci.only, c("out.share", "in.share", "info.rel"))))

  ##############################################################################
  # nodes
  Nd = res$nodes
  A1 = Nd[Nd$condition == c1, , drop = FALSE]
  A2 = Nd[Nd$condition == c2, , drop = FALSE]
  key1 = paste(A1$unit.type, A1$unit, A1$node, sep = "||")
  key2 = paste(A2$unit.type, A2$unit, A2$node, sep = "||")
  id.cols = c("unit.type", "unit", "unit.name", "node", "organ", "cell.group")
  base = rbind(A1[, id.cols], A2[, id.cols])
  kb = paste(base$unit.type, base$unit, base$node, sep = "||")
  base = base[!duplicated(kb), , drop = FALSE]
  kb = kb[!duplicated(kb)]
  i1 = match(kb, key1)
  i2 = match(kb, key2)
  out = base
  for (m in .oc_cent_all) {
    v1 = A1[[m]][i1]
    v2 = A2[[m]][i2]
    if(m %in% fill0){
      v1[is.na(i1)] = 0
      v2[is.na(i2)] = 0
    }
    out[[paste0(m, ".", c1)]] = v1
    out[[paste0(m, ".", c2)]] = v2
    out[[paste0(m, ".delta")]] = v2 - v1
  }
  if( !is.null(rp[[c1]]) && !is.null(rp[[c2]]) ){
    uid = intersect(names(rp[[c1]]$nodes), names(rp[[c2]]$nodes))
    meas = c(.oc_cent_tested, .oc_cent_ci.only)
    for (m in meas) {
      for (st in c("sd", "CI.low", "CI.high", "pval", "pval.adj")) {
        out[[paste0(m, ".delta.", st)]] = NA_real_
      }
    }
    for (u in uid) {
      B1 = rp[[c1]]$nodes[[u]]
      B2 = rp[[c2]]$nodes[[u]]
      nb = min(dim(B1)[3], dim(B2)[3])
      sel = which(paste(out$unit.type, out$unit, sep = "|") == u)
      nn = out$node[sel]
      h1 = match(nn, dimnames(B1)[[1]])
      h2 = match(nn, dimnames(B2)[[1]])
      okn = !is.na(h1) & !is.na(h2)
      if(!any(okn)){ next }
      for (m in meas) {
        D = B2[h2[okn], m, seq_len(nb), drop = FALSE] - B1[h1[okn], m, seq_len(nb), drop = FALSE]
        D = matrix(D, nrow = sum(okn))
        st = .oc_delta_stats(D, q)
        rows = sel[okn]
        out[[paste0(m, ".delta.sd")]][rows] = st[, "sd"]
        out[[paste0(m, ".delta.CI.low")]][rows] = st[, "CI.low"]
        out[[paste0(m, ".delta.CI.high")]][rows] = st[, "CI.high"]
        out[[paste0(m, ".delta.pval")]][rows] = st[, "pval"]
        out[[paste0(m, ".delta.pval.adj")]][rows] = p.adjust(st[, "pval"], method = "BH")
      }
    }
  }
  rownames(out) = NULL

  ##############################################################################
  # organ flows
  Og = res$organs
  O1 = Og[Og$condition == c1, , drop = FALSE]
  O2 = Og[Og$condition == c2, , drop = FALSE]
  ob = rbind(O1[, c("unit.type", "unit", "from.organ", "to.organ")], O2[, c("unit.type", "unit", "from.organ", "to.organ")])
  ko = paste(ob$unit.type, ob$unit, ob$from.organ, ob$to.organ, sep = "||")
  ob = ob[!duplicated(ko), , drop = FALSE]
  ko = ko[!duplicated(ko)]
  f1 = O1$flow[match(ko, paste(O1$unit.type, O1$unit, O1$from.organ, O1$to.organ, sep = "||"))]
  f1[is.na(f1)] = 0
  f2 = O2$flow[match(ko, paste(O2$unit.type, O2$unit, O2$from.organ, O2$to.organ, sep = "||"))]
  f2[is.na(f2)] = 0
  ob[[paste0("flow.", c1)]] = f1
  ob[[paste0("flow.", c2)]] = f2
  ob$flow.delta = f2 - f1
  ob$flow.log2FC = log2((f2 + 1e-6)/(f1 + 1e-6))
  for (st in c("sd", "CI.low", "CI.high", "pval", "pval.adj")) {
    ob[[paste0("flow.delta.", st)]] = NA_real_
  }
  if( !is.null(rp[[c1]]) && !is.null(rp[[c2]]) ){
    for (u in intersect(names(rp[[c1]]$organs), names(rp[[c2]]$organs))) {
      F1 = rp[[c1]]$organs[[u]]
      F2 = rp[[c2]]$organs[[u]]
      nb = min(ncol(F1), ncol(F2))
      sel = which(paste(ob$unit.type, ob$unit, sep = "|") == u)
      kk = paste(ob$from.organ[sel], ob$to.organ[sel], sep = "|")
      okk = kk %in% rownames(F1) & kk %in% rownames(F2)
      if(!any(okk)){ next }
      st = .oc_delta_stats(F2[kk[okk], seq_len(nb), drop = FALSE] - F1[kk[okk], seq_len(nb), drop = FALSE], q)
      rows = sel[okk]
      ob$flow.delta.sd[rows] = st[, "sd"]
      ob$flow.delta.CI.low[rows] = st[, "CI.low"]
      ob$flow.delta.CI.high[rows] = st[, "CI.high"]
      ob$flow.delta.pval[rows] = st[, "pval"]
      ob$flow.delta.pval.adj[rows] = p.adjust(st[, "pval"], method = "BH")
    }
  }
  rownames(ob) = NULL

  ##############################################################################
  # molecules
  mc = NULL
  if(!is.null(res$molecules)){
    Mo = res$molecules
    M1 = Mo[Mo$condition == c1, , drop = FALSE]
    M2 = Mo[Mo$condition == c2, , drop = FALSE]
    idc = c("scope.type", "scope", "layer", "molecule", "molecule.name")
    mc = rbind(M1[, idc], M2[, idc])
    km = paste(mc$scope.type, mc$scope, mc$layer, mc$molecule, sep = "||")
    mc = mc[!duplicated(km), , drop = FALSE]
    km = km[!duplicated(km)]
    j1 = match(km, paste(M1$scope.type, M1$scope, M1$layer, M1$molecule, sep = "||"))
    j2 = match(km, paste(M2$scope.type, M2$scope, M2$layer, M2$molecule, sep = "||"))
    ess.layer = mc$layer %in% c("Receptor", "SE")
    for (m in c("flow", "flow.share", "essentiality")) {
      v1 = M1[[m]][j1]
      v2 = M2[[m]][j2]
      if(m!="essentiality"){
        v1[is.na(j1)] = 0
        v2[is.na(j2)] = 0
      }else{
        v1[is.na(j1) & ess.layer] = 0
        v2[is.na(j2) & ess.layer] = 0
      }
      mc[[paste0(m, ".", c1)]] = v1
      mc[[paste0(m, ".", c2)]] = v2
      mc[[paste0(m, ".delta")]] = v2 - v1
    }
    for (m in c("flow.share", "essentiality")) {
      for (st in c("CI.low", "CI.high", "pval", "pval.adj")) {
        mc[[paste0(m, ".delta.", st)]] = NA_real_
      }
    }
    if( !is.null(rp[[c1]]) && !is.null(rp[[c2]]) ){
      for (sid in intersect(names(rp[[c1]]$molecules), names(rp[[c2]]$molecules))) {
        for (ly in intersect(names(rp[[c1]]$molecules[[sid]]), names(rp[[c2]]$molecules[[sid]]))) {
          for (m in c("flow.share", "essentiality")) {
            X1 = rp[[c1]]$molecules[[sid]][[ly]][[m]]
            X2 = rp[[c2]]$molecules[[sid]][[ly]][[m]]
            if( is.null(X1) || is.null(X2) ){ next }
            sel = which(paste(mc$scope.type, mc$scope, sep = "|") == sid & mc$layer == ly)
            mol = mc$molecule[sel]
            nb = min(ncol(X1), ncol(X2))
            # a molecule absent in one condition has share 0 in all its replicates there
            st = .oc_delta_stats(.oc_mol_reps(X2, mol, nb) - .oc_mol_reps(X1, mol, nb), q)
            mc[[paste0(m, ".delta.CI.low")]][sel] = st[, "CI.low"]
            mc[[paste0(m, ".delta.CI.high")]][sel] = st[, "CI.high"]
            mc[[paste0(m, ".delta.pval")]][sel] = st[, "pval"]
            mc[[paste0(m, ".delta.pval.adj")]][sel] = p.adjust(st[, "pval"], method = "BH")
          }
        }
      }
    }
    rownames(mc) = NULL
  }

  res$compare = list(nodes = out, organs = ob, molecules = mc, conditions = c(c1, c2))
  if(is.obj){
    x@options$centrality = res
    return(x)
  }
  return(res)
}

# the comparison table of one network
.oc_cmp_pick <- function(res, unit.type, unit) {
  if(is.null(res$compare)){
    stop("No comparison found: run OC_net_centrality() on two conditions, or OC_centrality_compare().")
  }
  d = res$compare$nodes
  d = d[d$unit.type == unit.type & d$unit == unit, , drop = FALSE]
  if(nrow(d)==0){
    stop("No network for ", unit.type, " '", unit, "'.")
  }
  return(d)
}

#' @title Change of outgoing vs incoming strength between two conditions
#' @description
#' As netAnalysis_signalingChanges_scatter in CellChat: the change (second condition minus first) of the outgoing (x) and
#' incoming (y) signaling of each node, with the bootstrap intervals of the changes. By default the shares of the total
#' outgoing / incoming strength are compared.
#'
#' @param x an OrganChat object (or the result) after OC_net_centrality on two conditions.
#' @param unit.type the unit type of the network, "overall" by default.
#' @param unit the unit of the network, "overall" by default.
#' @param scale "share" (default) or "strength".
#' @param label whether to label the nodes, TRUE by default.
#'
#' @return a ggplot object
#' @import ggplot2
#' @export
OC_centrality_change <- function(x, unit.type = "overall", unit = "overall", scale = "share",
                                 label = TRUE) {

  x = .oc_se_compat(x)
  if( !scale %in% c("share", "strength") ){
    stop("The input 'scale' should be 'share' or 'strength'.")
  }
  res = .oc_cent_get(x)
  d = .oc_cmp_pick(res, unit.type, unit)
  cc = res$compare$conditions
  if(scale=="share"){
    mo = "out.share"
    mi = "in.share"
  }else{
    mo = "outdeg"
    mi = "indeg"
  }
  for (st in c("", ".CI.low", ".CI.high", ".pval.adj")) {
    vx = d[[paste0(mo, ".delta", st)]]
    if(is.null(vx)){ vx = NA_real_ }
    vy = d[[paste0(mi, ".delta", st)]]
    if(is.null(vy)){ vy = NA_real_ }
    d[[paste0("X", st)]] = vx
    d[[paste0("Y", st)]] = vy
  }
  d$sig = "not tested"
  if(any(!is.na(d$X.pval.adj))){
    so = !is.na(d$X.pval.adj) & d$X.pval.adj <= 0.05
    si = !is.na(d$Y.pval.adj) & d$Y.pval.adj <= 0.05
    d$sig = ifelse(so & si, "outgoing & incoming", ifelse(so, "outgoing", ifelse(si, "incoming", "neither")))
  }

  # labels
  if(scale=="share"){
    x.lab = "proportion of total outgoing strength"
    y.lab = "proportion of total incoming strength"
  }else{
    x.lab = "outgoing strength"
    y.lab = "incoming strength"
  }
  if(unit.type=="overall"){
    unit.lab = "all LS"
  }else if(unit.type=="LS"){
    unit.lab = d$unit.name[1]
  }else{
    unit.lab = unit
  }

  g = ggplot(d, aes(x = .data$X, y = .data$Y, color = .data$organ)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
    geom_vline(xintercept = 0, linetype = 2, color = "grey60")
  if(any(!is.na(d$X.CI.low))){
    g = g + geom_errorbarh(aes(xmin = .data$X.CI.low, xmax = .data$X.CI.high), height = 0, alpha = 0.5) +
      geom_errorbar(aes(ymin = .data$Y.CI.low, ymax = .data$Y.CI.high), width = 0, alpha = 0.5)
  }
  g = g + geom_point(aes(shape = .data$sig), size = 3, stroke = 1) +
    scale_shape_manual(values = c("outgoing & incoming" = 16, outgoing = 17, incoming = 15, neither = 1,
                                  "not tested" = 16), name = "Significant change") +
    labs(x = paste0("Change of ", x.lab, " (", cc[2], " - ", cc[1], ")"),
         y = paste0("Change of ", y.lab, " (", cc[2], " - ", cc[1], ")"),
         title = paste0(unit.lab, " (", cc[2], " vs ", cc[1], ")"), color = "Organ") +
    theme_classic()
  if(isTRUE(label)){
    if(requireNamespace("ggrepel", quietly = TRUE)){
      g = g + ggrepel::geom_text_repel(aes(label = .data$cell.group), size = 3, show.legend = FALSE)
    }else{
      g = g + geom_text(aes(label = .data$cell.group), size = 3, vjust = -1, show.legend = FALSE)
    }
  }

  return(g)
}

#' @title Change of each signaling role between two conditions
#' @description
#' Nodes by roles; the color is the change (second condition minus first) scaled by the largest absolute change of each role.
#' The stars mark the adjusted bootstrap p-values of the changes. With scale = "share" (default), Sender, Receiver and
#' Influencer are the shares of the outgoing, incoming and information centrality of the network.
#'
#' @param x an OrganChat object (or the result) after OC_net_centrality on two conditions.
#' @param unit.type the unit type of the network, "overall" by default.
#' @param unit the unit of the network, "overall" by default.
#' @param scale "share" (default) or "strength".
#' @param show.pval whether to add the stars, TRUE by default.
#'
#' @return a ggplot object
#' @import ggplot2
#' @export
OC_centrality_rolechange <- function(x, unit.type = "overall", unit = "overall", scale = "share",
                                     show.pval = TRUE) {

  x = .oc_se_compat(x)
  if( !scale %in% c("share", "strength") ){
    stop("The input 'scale' should be 'share' or 'strength'.")
  }
  res = .oc_cent_get(x)
  d = .oc_cmp_pick(res, unit.type, unit)
  cc = res$compare$conditions
  roles = res$roles
  if(scale=="share"){
    roles[c("Sender", "Receiver", "Influencer")] = c("out.share", "in.share", "info.rel")
  }

  long = list()
  for (r in names(roles)) {
    m = roles[[r]]
    v = d[[paste0(m, ".delta")]]
    mx = max(abs(v), na.rm = TRUE)
    p = d[[paste0(m, ".delta.pval.adj")]]
    if(is.null(p)){ p = rep(NA_real_, nrow(d)) }
    if( is.finite(mx) && mx > 0 ){
      scaled = v/mx
    }else{
      scaled = 0
    }
    long[[length(long) + 1]] = data.frame(node = d$cell.group, organ = d$organ, role = r,
                                          scaled = scaled, star = .oc_stars(p), stringsAsFactors = FALSE)
  }
  long = do.call(rbind, long)
  long$role = factor(long$role, levels = names(roles))

  if(unit.type=="LS"){
    title = d$unit.name[1]
  }else{
    title = unit
  }
  g = ggplot(long, aes(x = .data$role, y = .data$node, fill = .data$scaled)) +
    geom_tile(color = "white") +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0, limits = c(-1, 1),
                         name = paste0("Change\n(", cc[2], " - ", cc[1], ")")) +
    facet_grid(organ ~ ., scales = "free_y", space = "free_y") +
    labs(x = NULL, y = NULL, title = title) +
    theme_minimal() +
    theme(panel.grid = element_blank(), strip.text.y = element_text(angle = 0))
  if(isTRUE(show.pval)){
    g = g + geom_text(aes(label = .data$star), size = 4, vjust = 0.75)
  }

  return(g)
}

# the first 'top' rows of d (all of them if top is NULL)
.oc_cut_top <- function(d, top) {
  if(is.null(top)){
    return(d)
  }
  return(utils::head(d, top))
}

# column m + sfx of d, or NA
.oc_col_sfx <- function(d, m, sfx) {
  if(paste0(m, sfx) %in% colnames(d)){
    return(d[[paste0(m, sfx)]])
  }
  return(NA_real_)
}

#' @title Summary tables of the centrality analysis
#' @description
#' Sorted tables of one network: "roles" (each node and role: value, interval, prob.top, adjusted p-value and rank),
#' "organ" (intra- and inter-organ strength, broadcast / reception indices), "organflow" (organ-to-organ flows),
#' "molecule" (receptors and/or SEs: flow share, essentiality and essentiality.ratio), and for two conditions "change",
#' "change.organflow" and "change.molecule".
#'
#' @param x an OrganChat object after OC_net_centrality, or its result.
#' @param what the table, "roles" by default.
#' @param unit.type the unit type of the network, "overall" by default.
#' @param unit the unit of the network, "overall" by default.
#' @param condition the condition (for two conditions), NULL by default (the first one).
#' @param top keep the top rows (per role for "roles" and "change"), NULL by default (all).
#' @param layer for the molecule tables, c("Receptor", "SE") by default.
#' @param scope for the molecule tables, "overall" (default) or a receiver node.
#' @param scale for the "change" table, "share" (default) or "strength".
#'
#' @return a data frame
#' @export
Summary_centrality <- function(x, what = "roles",
                               unit.type = "overall", unit = "overall", condition = NULL, top = NULL,
                               layer = c("Receptor", "SE"), scope = "overall",
                               scale = "share") {

  x = .oc_se_compat(x)
  if(!is.null(layer)){ layer[layer %in% "TF"] = "SE" }
  if( !what %in% c("roles", "organ", "organflow", "molecule", "change", "change.organflow", "change.molecule") ){
    stop("The input 'what' should be one of 'roles', 'organ', 'organflow', 'molecule', 'change', ",
         "'change.organflow' or 'change.molecule'.")
  }
  if( !scale %in% c("share", "strength") ){
    stop("The input 'scale' should be 'share' or 'strength'.")
  }
  res = .oc_cent_get(x)
  out = NULL

  if(what=="roles"){
    d = .oc_cent_pick(res, condition, unit.type, unit)
    out = list()
    for (r in names(res$roles)) {
      m = res$roles[[r]]
      z = data.frame(role = r, measure = m, node = d$node, value = d[[m]], CI.low = .oc_col_sfx(d, m, ".CI.low"),
                     CI.high = .oc_col_sfx(d, m, ".CI.high"), prob.top = .oc_col_sfx(d, m, ".prob.top"),
                     pval.adj = .oc_col_sfx(d, m, ".pval.adj"), stringsAsFactors = FALSE)
      z = z[order(-z$value), ]
      z$rank = seq_len(nrow(z))
      out[[length(out) + 1]] = .oc_cut_top(z, top)
    }
    out = do.call(rbind, out)
  }

  if(what=="organ"){
    d = .oc_cent_pick(res, condition, unit.type, unit)
    cols = c("node", "out.intra", "out.inter", "broadcast.index", "broadcast.index.CI.low",
             "broadcast.index.CI.high", "organ.out.share", "out.inter.pval.adj",
             "in.intra", "in.inter", "reception.index", "reception.index.CI.low",
             "reception.index.CI.high", "organ.in.share", "in.inter.pval.adj")
    out = .oc_cut_top(d[order(-d$out.inter), intersect(cols, colnames(d))], top)
  }

  if(what=="organflow"){
    d = res$organs
    if(is.null(condition)){
      condition = d$condition[1]
    }
    d = d[d$condition == condition & d$unit.type == unit.type & d$unit == unit, , drop = FALSE]
    d$share = d$flow/sum(d$flow)
    cols = c("from.organ", "to.organ", "flow", "flow.CI.low", "flow.CI.high", "share")
    out = .oc_cut_top(d[order(-d$flow), intersect(cols, colnames(d))], top)
  }

  if(what=="molecule"){
    d = res$molecules
    if(is.null(d)){
      stop("The molecular layer was not computed (molecule = FALSE).")
    }
    if(is.null(condition)){
      condition = d$condition[1]
    }
    d = d[d$condition == condition & d$scope == scope & d$layer %in% layer, , drop = FALSE]
    d$essentiality.ratio = ifelse(d$flow.share > 0, d$essentiality/d$flow.share, NA_real_)
    cols = c("layer", "molecule.name", "n.paths", "n.LS.up", "n.target.down", "flow.share",
             "flow.share.CI.low", "flow.share.CI.high", "essentiality", "essentiality.CI.low",
             "essentiality.CI.high", "essentiality.ratio")
    out = .oc_cut_top(d[order(-d$flow.share), intersect(cols, colnames(d))], top)
  }

  if(grepl("^change", what)){

    if(is.null(res$compare)){
      stop("No comparison found: run OC_net_centrality() on two conditions.")
    }
    cc = res$compare$conditions

    if(what=="change"){
      d = .oc_cmp_pick(res, unit.type, unit)
      roles = res$roles
      if(scale=="share"){
        roles[c("Sender", "Receiver", "Influencer")] = c("out.share", "in.share", "info.rel")
      }
      out = list()
      for (r in names(roles)) {
        m = roles[[r]]
        z = data.frame(role = r, measure = m, node = d$node,
                       v1 = .oc_col_sfx(d, m, paste0(".", cc[1])), v2 = .oc_col_sfx(d, m, paste0(".", cc[2])),
                       delta = .oc_col_sfx(d, m, ".delta"), CI.low = .oc_col_sfx(d, m, ".delta.CI.low"),
                       CI.high = .oc_col_sfx(d, m, ".delta.CI.high"), pval.adj = .oc_col_sfx(d, m, ".delta.pval.adj"),
                       stringsAsFactors = FALSE)
        colnames(z)[4:5] = cc
        out[[length(out) + 1]] = .oc_cut_top(z[order(z$pval.adj, -abs(z$delta)), ], top)
      }
      out = do.call(rbind, out)
    }

    if(what=="change.organflow"){
      d = res$compare$organs
      d = d[d$unit.type == unit.type & d$unit == unit, , drop = FALSE]
      cols = c("from.organ", "to.organ", paste0("flow.", cc), "flow.delta", "flow.log2FC",
               "flow.delta.CI.low", "flow.delta.CI.high", "flow.delta.pval.adj")
      out = .oc_cut_top(d[order(-abs(d$flow.delta)), intersect(cols, colnames(d))], top)
    }

    if(what=="change.molecule"){
      d = res$compare$molecules
      d = d[d$scope == scope & d$layer %in% layer, , drop = FALSE]
      cols = c("layer", "molecule.name", paste0("flow.share.", cc), "flow.share.delta", "flow.share.delta.CI.low",
               "flow.share.delta.CI.high", "flow.share.delta.pval.adj", paste0("essentiality.", cc),
               "essentiality.delta", "essentiality.delta.pval.adj")
      out = .oc_cut_top(d[order(d$flow.share.delta.pval.adj, -abs(d$flow.share.delta)), intersect(cols, colnames(d))], top)
    }
  }

  rownames(out) = NULL
  return(out)
}

#' @title Consistency checks of a centrality result
#' @description
#' Checks the result of OC_net_centrality: each network has each node; the shares sum to 1; intra + inter = total strength;
#' total outgoing = total incoming; the organ flows add up to the network total; the edge weights add up to the pathway scores
#' (for an OrganChat object); the p-values are in their range; prob.top sums to 1; most observed values are inside their bootstrap
#' intervals; the molecular flow shares sum to 1 and essentiality <= flow share; for two conditions, the changes are the
#' differences of the node tables.
#'
#' @param x an OrganChat object after OC_net_centrality, or its result.
#' @param ci.coverage the lowest share of nodes whose outdeg must be inside its bootstrap interval, 0.9 by default.
#'
#' @return a data frame with one row per check.
#' @export
Check_centrality <- function(x, ci.coverage = 0.9) {

  x = .oc_se_compat(x)

  res = .oc_cent_get(x)
  check = c()
  result = c()
  detail = c()
  add <- function(label, ok, det = ""){
    if(is.na(ok)){
      r = "skipped"
    }else if(isTRUE(ok)){
      r = "PASS"
    }else{
      r = "FAIL"
    }
    return(c(label, r, det))
  }
  checks = list()

  nd = res$nodes
  net.id = paste(nd$condition, nd$unit.type, nd$unit)
  tol = 1e-9

  checks[[length(checks) + 1]] = add("every network has every node", all(table(net.id) == length(unique(nd$node))),
                                     paste(length(unique(net.id)), "networks"))
  s = tapply(nd$out.share, net.id, sum)
  checks[[length(checks) + 1]] = add("out.share and in.share sum to 1 in every network",
                                     all(abs(s[!is.na(s)] - 1) < tol) && all(abs(stats::na.omit(tapply(nd$in.share, net.id, sum)) - 1) < tol))
  checks[[length(checks) + 1]] = add("out.intra + out.inter = outdeg and in.intra + in.inter = indeg",
                                     isTRUE(all.equal(nd$out.intra + nd$out.inter, nd$outdeg)) && isTRUE(all.equal(nd$in.intra + nd$in.inter, nd$indeg)))
  checks[[length(checks) + 1]] = add("total outgoing = total incoming in every network",
                                     isTRUE(all.equal(tapply(nd$outdeg, net.id, sum), tapply(nd$indeg, net.id, sum))))
  og = res$organs
  tot = tapply(nd$outdeg, net.id, sum)
  checks[[length(checks) + 1]] = add("organ-to-organ flows add up to the network total",
                                     isTRUE(all.equal(unname(tapply(og$flow, paste(og$condition, og$unit.type, og$unit), sum)[names(tot)]), unname(tot))))

  # the edge weights against the pathway scores in object@net
  if( methods::is(x, "OrganChat") && !is.null(res$settings$weight) ){
    ed = res$edges[res$edges$unit.type == "overall", ]
    w = res$settings$weight
    ok = TRUE
    for (cond in unique(ed$condition)) {
      if(cond=="single"){
        layer = x@net[[1]]
      }else{
        layer = x@net[[cond]]
      }
      v = c()
      for (l in layer) {
        for (d in l) {
          if( !is.null(dim(d)) && nrow(d) > 0 && w %in% colnames(d) ){
            keep = !is.na(d[[w]])
            if(!is.null(res$settings$pval_cutoff)){
              keep = keep & !is.na(d$ecdf.pval.adj) & d$ecdf.pval.adj <= res$settings$pval_cutoff
            }
            v = c(v, d[[w]][keep])
          }
        }
      }
      if(identical(res$settings$aggregate, "sum")){
        ok = ok && isTRUE(all.equal(sum(ed$weight[ed$condition == cond]), sum(v)))
      }
    }
    if(identical(res$settings$aggregate, "sum")){
      checks[[length(checks) + 1]] = add("overall edge weights add up to the pathway scores in object@net", ok, paste("weight =", w))
    }else{
      checks[[length(checks) + 1]] = add("overall edge weights add up to the pathway scores in object@net", NA, paste("weight =", w))
    }
  }else{
    checks[[length(checks) + 1]] = add("overall edge weights add up to the pathway scores in object@net", NA, "needs the OrganChat object")
  }

  # uncertainty
  pcols = grep("\\.pval$", colnames(nd), value = TRUE)
  if(length(pcols) > 0){
    B = res$settings$n_boot
    p = unlist(nd[, pcols])
    p = p[!is.na(p)]
    checks[[length(checks) + 1]] = add("null p-values lie in [1/(R+1), 1]", all(p >= 1/(B + 1) - 1e-12 & p <= 1),
                                       paste(length(p), "p-values, R =", B))
    pt = nd[!is.na(nd$outdeg.prob.top), ]
    pt.id = paste(pt$condition, pt$unit.type, pt$unit)
    checks[[length(checks) + 1]] = add("prob.top sums to 1 per network",
                                       all(abs(tapply(pt$outdeg.prob.top, pt.id, sum) - 1) < tol) &&
                                         all(abs(tapply(pt$info.prob.top, pt.id, sum) - 1) < tol))
    ci = nd[!is.na(nd$outdeg.CI.low), ]
    cov = mean(ci$outdeg >= ci$outdeg.CI.low - tol & ci$outdeg <= ci$outdeg.CI.high + tol)
    checks[[length(checks) + 1]] = add("observed outdeg inside its bootstrap interval", cov >= ci.coverage,
                                       sprintf("%.1f%% of nodes", 100*cov))
    b0 = !is.na(nd$betweenness.pval) & nd$betweenness == 0
    if(any(b0)){
      checks[[length(checks) + 1]] = add("betweenness 0 has null p-value 1", all(nd$betweenness.pval[b0] == 1))
    }else{
      checks[[length(checks) + 1]] = add("betweenness 0 has null p-value 1", NA)
    }
  }else{
    checks[[length(checks) + 1]] = add("uncertainty checks", NA, "uncertainty = FALSE")
  }

  # molecular layer
  mo = res$molecules
  if(!is.null(mo)){
    checks[[length(checks) + 1]] = add("molecular flow shares sum to 1 per scope and layer",
                                       all(abs(tapply(mo$flow.share, paste(mo$condition, mo$scope, mo$layer), sum) - 1) < tol))
    rt = mo[mo$layer %in% c("Receptor", "SE"), ]
    checks[[length(checks) + 1]] = add("essentiality <= flow share for every receptor and SE",
                                       all(rt$essentiality <= rt$flow.share + 1e-12))
  }

  # comparison
  if(!is.null(res$compare)){
    cn = res$compare$nodes
    cc = res$compare$conditions
    a = nd[nd$condition == cc[1], ]
    b = nd[nd$condition == cc[2], ]
    k.cn = paste(cn$unit.type, cn$unit, cn$node)
    k.a = paste(a$unit.type, a$unit, a$node)
    k.b = paste(b$unit.type, b$unit, b$node)
    both = k.cn %in% k.a & k.cn %in% k.b
    checks[[length(checks) + 1]] = add("change = second condition - first, from the node tables",
                                       isTRUE(all.equal(cn$outdeg.delta[both], b$outdeg[match(k.cn[both], k.b)] - a$outdeg[match(k.cn[both], k.a)])))
    dp = stats::na.omit(unlist(cn[, grep("\\.delta\\.pval$", colnames(cn))]))
    if(length(dp) > 0){
      checks[[length(checks) + 1]] = add("change p-values lie in (0, 1]", all(dp > 0 & dp <= 1))
    }else{
      checks[[length(checks) + 1]] = add("change p-values lie in (0, 1]", NA)
    }
  }

  for (k in 1:length(checks)) {
    check[k] = checks[[k]][1]
    result[k] = checks[[k]][2]
    detail[k] = checks[[k]][3]
  }
  out = data.frame(check = check, result = result, detail = detail, stringsAsFactors = FALSE)
  return(out)
}


