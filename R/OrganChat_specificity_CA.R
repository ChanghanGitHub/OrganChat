
# the single-condition OrganChat object of condition i of a CAOC object (as in CA_net_analysis)
.oc_CA_single <- function(object, i) {

  if( length(object@conditions)!=2 || length(object@organs)!=2 ){
    stop("'object' must be a comparison (CAOC) object with two organs and two conditions.")
  }
  if( length(object@net) < i || is.null(object@net[[i]][["forward"]]) ){
    stop("'object@net' holds no pathways for condition '", object@conditions[i], "'. Run CA_net_analysis() first.")
  }

  # in condition i, select the cells for each organ
  cell.organ1 = names(object@conditions.list[[1]])[ object@conditions.list[[1]] == object@conditions[i] ]
  cell.organ2 = names(object@conditions.list[[2]])[ object@conditions.list[[2]] == object@conditions[i] ]

  oc = suppressMessages( create_OrganChat(object = list(organ1 = object@data.list[[1]][, cell.organ1, drop = FALSE],
                                                        organ2 = object@data.list[[2]][, cell.organ2, drop = FALSE]),
                                          organs = object@organs,
                                          idents.list = list(organ1 = object@idents.list[[1]][cell.organ1],
                                                             organ2 = object@idents.list[[2]][cell.organ2]),
                                          ComparisonAnalysis = FALSE, assay = NULL, do.sparse = TRUE) )
  oc@LSdata[[1]] = object@LSdata[[i]]
  oc@DGdata[[1]] = object@DGdata[[i]]
  oc@net0 = object@net0
  oc@net[[1]] = object@net[[i]]

  return(oc)
}


#' @title Cell-type-specific pathways of one organ pair, in both conditions of a comparison analysis
#' @description
#' OC_celltype_specificity is applied to each condition, with the bootstrap replicates kept by CA_net_analysis.
#'
#' @param object a CAOC object after CA_net_analysis (keep.replicates = TRUE).
#' @param alpha the significance level of the calls, 0.05 by default.
#' @param p.adjust.method the method of p-value adjustment, "BH" by default.
#' @param ls.tol the lowest LS level of the sender kept, 1e-6 by default (see filter_sender_LS).
#' @param dirs the directions to analyze, all four by default.
#' @param verbose whether to report the progress.
#'
#' @return a CAOC object; the results of each condition are stored in object@options$celltype.specificity.conditions.
#' @export
CAOC_celltype_specificity <- function(object, alpha = 0.05, p.adjust.method = "BH", ls.tol = 1e-6,
                                      dirs = c("forward", "backward", "self_organ1", "self_organ2"),
                                      verbose = TRUE) {

  object = .oc_se_compat(object)

  if(!all(dirs %in% .oc_spec_dirs)){
    stop("The input 'dirs' should be among 'forward', 'backward', 'self_organ1' and 'self_organ2'.")
  }

  res = list()
  for (i in 1:2) {
    cond = object@conditions[i]
    pv = object@options$ecdf.pvalue.conditions[[cond]]
    if( is.null(pv) || is.null(pv$replicates) ){
      stop("No bootstrap replicates kept for condition '", cond, "'. Run CA_net_analysis(keep.replicates = TRUE).")
    }
    if(verbose){ message("== Condition '", cond, "'") }

    oc = .oc_CA_single(object, i)
    oc@options$ecdf.pvalue = pv
    oc = OC_celltype_specificity(oc, alpha = alpha, p.adjust.method = p.adjust.method, ls.tol = ls.tol,
                                 dirs = dirs, reuse.replicates = TRUE, verbose = verbose)
    cs = oc@options$celltype.specificity
    cs$ecdf.bootstrap = oc@options$ecdf.bootstrap
    res[[cond]] = cs
  }

  object@options$celltype.specificity.conditions = res
  return(object)
}

# organ specificity of one condition, from the bootstrap replicates kept by several organ pairs that share
# the receiver organ (src: one element per sender organ)
.oc_organspec_reuse <- function(src, receiver, ls.tol = 1e-6, verbose = TRUE) {

  labs = names(src)

  # the replicates of each organ pair, with the same settings and seed
  pvs = list()
  for (lb in labs) {
    pv = src[[lb]]$pv
    if( is.null(pv) || is.null(pv$replicates) ){
      stop("No bootstrap replicates kept for sender organ '", lb, "'. Run the analysis with keep.replicates = TRUE.")
    }
    if( is.null(pv$seed) || !identical(pv$seed.key, "name") ){
      stop("The bootstrap of the organ pair of sender organ '", lb, "' was run without a seed. Run ",
           "CA_net_analysis(seed = ...) / MO_pairwise_analysis(seed = ...) with the same seed for every organ pair, ",
           "so that the receiver organ is resampled identically in all of them.")
    }
    pvs[[lb]] = pv
  }
  ref = pvs[[1]]
  for (lb in labs[-1]) {
    for (k in c("seed", "n_boot", "K", "N", "em.column", "ecdf.type", "ties.method", "use.LSdata")) {
      if(!identical(pvs[[lb]][[k]], ref[[k]])){
        stop("The organ pairs were analyzed with different '", k, "' (", labs[1], ": ", format(ref[[k]]),
             "; ", lb, ": ", format(pvs[[lb]][[k]]), "). Use the same settings and seed for every pair.")
      }
    }
  }
  em = ref$em.column
  K = ref$K
  N = ref$N
  B = ref$n_boot
  q = c((1-ref$CI)/2, 1-(1-ref$CI)/2)

  ##############################################################################
  # remove the pathways whose sender does not produce the LS; the sender -> receiver tables of each sender organ
  tabs = list()
  filt = list()
  dirs = character(0)
  for (lb in labs) {

    s = src[[lb]]
    if(s$r.pos==2){
      dir = "forward"
    }else{
      dir = "backward"
    }
    dirs[lb] = dir
    L = s$LSdata
    before = 0L
    gene0 = 0L
    met0 = 0L
    out = list()

    for (d in s$net[[dir]]) {
      if( is.null(dim(d)) || nrow(d)==0 ){ next }
      before = before + nrow(d)
      if(!is.null(ls.tol)){
        g = as.character(d$Sender.group[1])
        if( !is.null(L) && g %in% colnames(L) ){
          lv = suppressWarnings(as.numeric(L[[g]][match(d$LS, rownames(L))]))
        }else{
          lv = rep(NA_real_, nrow(d))
        }
        keep = !is.na(lv) & lv > ls.tol
        if("category" %in% colnames(d)){
          cat.d = d$category
        }else{
          cat.d = rep(NA_character_, nrow(d))
        }
        met0 = met0 + sum(!keep & cat.d %in% "metabolite")
        gene0 = gene0 + sum(!keep & !cat.d %in% "metabolite")
        d = d[keep, , drop = FALSE]
      }
      if(nrow(d) > 0){
        out[[length(out) + 1]] = d
      }
    }

    tabs[[lb]] = out
    filt[[lb]] = data.frame(object = lb, dir = dir, sender.organ = lb, rows.before = before,
                            removed.gene.LS = gene0, removed.metabolite.LS = met0, kept = before - gene0 - met0,
                            stringsAsFactors = FALSE)
  }
  if(is.null(ls.tol)){
    filt = NULL
  }else{
    filt = do.call(rbind, filt)
    rownames(filt) = NULL
  }

  # the cell types shared by all the sender organs
  type.sets = list()
  for (lb in labs) {
    type.sets[[lb]] = src[[lb]]$types
  }
  shared = type.sets[[1]]
  for (lb in labs[-1]) {
    shared = intersect(shared, type.sets[[lb]])
  }
  dropped = list()
  for (lb in labs) {
    dropped[[lb]] = setdiff(type.sets[[lb]], shared)
  }
  if(length(shared)==0){
    stop("The sender organs share no cell type.")
  }
  if(verbose){ message("Shared sender cell types: ", paste(shared, collapse = ", ")) }

  # the receiver cell types
  r.groups = character(0)
  for (lb in labs) {
    for (d in tabs[[lb]]) {
      r.groups = c(r.groups, as.character(d$Receiver.group[1]))
    }
  }
  r.groups = sort(unique(r.groups))

  ##############################################################################
  # pool the sender organs, for each pathway, shared sender cell type and receiver cell type
  rows = list()
  r.store = list()
  s.store = list()

  for (rg in r.groups) {
    for (sg in shared) {

      per = list()
      for (lb in labs) {

        # the table of this sender-receiver pair
        d = NULL
        for (dd in tabs[[lb]]) {
          if( as.character(dd$Sender.group[1]) == sg && as.character(dd$Receiver.group[1]) == rg ){
            d = dd
            break
          }
        }
        if(is.null(d)){ next }

        s = src[[lb]]
        rb = pvs[[lb]]$replicates[[paste("boot", s$r.pos, "RNA", rg, sep = "|")]]
        if(is.null(rb)){ next }

        # the receiver resamples must be the same in all the organ pairs
        if(is.null(r.store[[rg]])){
          r.store[[rg]] = list(obs = rb$obs, B = rb$B)
        }else{
          common = intersect(names(rb$obs), names(r.store[[rg]]$obs))
          if( length(common) > 0 && !isTRUE(all.equal(unname(rb$B[common, , drop = FALSE]),
                                                      unname(r.store[[rg]]$B[common, , drop = FALSE]))) ){
            stop("The resamples of receiver cell type '", rg, "' (", receiver, ") differ between the organ pairs. ",
                 "The pairs must be analyzed with the same seed and R, and the same receiver cells.")
          }
          new = setdiff(names(rb$obs), names(r.store[[rg]]$obs))
          if(length(new) > 0){
            r.store[[rg]]$obs = c(r.store[[rg]]$obs, rb$obs[new])
            r.store[[rg]]$B = rbind(r.store[[rg]]$B, rb$B[new, , drop = FALSE])
          }
        }

        # LS replicates, from the data source of each pathway (LS.source)
        nr = nrow(d)
        LSb = matrix(NA_real_, nr, B)
        for (ss in c("RNA", "scMeta", "LSdata")) {
          sb = pvs[[lb]]$replicates[[paste("boot", s$s.pos, ss, sg, sep = "|")]]
          if(is.null(sb)){ next }
          s.store[[lb]][[sg]][[ss]] = list(obs = sb$obs, B = sb$B)
          rr = which(d$LS.source %in% ss)
          if(length(rr)==0){ next }
          h = match(d$LS[rr], names(sb$obs))
          ok = !is.na(h)
          if(any(ok)){
            LSb[rr[ok], ] = sb$B[h[ok], , drop = FALSE]
          }
        }

        # replicates of the genes in the receiver group
        grab <- function(genes){
          M = matrix(NA_real_, length(genes), B)
          h = match(genes, names(rb$obs))
          ok = !is.na(h)
          if(any(ok)){
            M[ok, ] = rb$B[h[ok], , drop = FALSE]
          }
          return(M)
        }
        Rb = grab(d$Receptor)
        Eb = grab(d[[em]])
        Tb = grab(d$Target)
        Sc = .oc_hill(LSb*Rb, K, N) * .oc_hill(Rb*Eb, K, N) * .oc_hill(Eb*Tb, K, N)
        per[[lb]] = list(d = d, LSb = LSb, Sc = Sc)
      }
      if(length(per)==0){ next }

      all.paths = c()
      for (x in per) {
        all.paths = c(all.paths, as.character(x$d$Path))
      }

      for (pth in unique(all.paths)) {

        # the sender organs that have this pathway
        have = c()
        for (lb in names(per)) {
          if(pth %in% per[[lb]]$d$Path){
            have = c(have, lb)
          }
        }
        idx = c()
        obs = c()
        M.rows = list()
        for (lb in have) {
          idx[lb] = match(pth, per[[lb]]$d$Path)
          obs[lb] = per[[lb]]$d$chatP.ecdf[idx[lb]]
          M.rows[[lb]] = per[[lb]]$Sc[idx[lb], ]
        }
        M = do.call(rbind, M.rows)
        rownames(M) = have

        pr = .oc_pool_probability(M)
        rk = rank(-obs, na.last = "keep", ties.method = "min")

        for (j in 1:length(have)) {

          lb = have[j]
          i = idx[lb]
          d = per[[lb]]$d
          Sc = M[j, ]

          if(all(is.na(Sc))){
            ci = c(NA_real_, NA_real_)
            Sc.mean = NA_real_
            Sc.sd = NA_real_
          }else{
            ci = stats::quantile(Sc, probs = q, names = FALSE, na.rm = TRUE)
            Sc.mean = mean(Sc)
            Sc.sd = stats::sd(Sc)
          }
          if("LS_name" %in% colnames(d)){
            LS_name = d$LS_name[i]
          }else{
            LS_name = d$LS[i]
          }
          if("category" %in% colnames(d)){
            category = d$category[i]
          }else{
            category = NA_character_
          }

          rows[[length(rows) + 1]] = data.frame(Path = pth,
                                                LS = d$LS[i],
                                                LS_name = LS_name,
                                                category = category,
                                                Receptor = d$Receptor[i],
                                                EM = d[[em]][i],
                                                Target = d$Target[i],
                                                Sender.group = sg,
                                                Receiver.group = rg,
                                                Sender.organ = lb,
                                                LS.source = d$LS.source[i],
                                                LS.ecdf = d$LS.ecdf[i],
                                                LS.ecdf.sd = .oc_row_sd(per[[lb]]$LSb[i, , drop = FALSE]),
                                                chatP.ecdf = obs[[lb]],
                                                chatP.ecdf.mean = Sc.mean,
                                                chatP.ecdf.sd = Sc.sd,
                                                chatP.ecdf.CI.low = ci[1],
                                                chatP.ecdf.CI.high = ci[2],
                                                boot.prob = mean(pr$P[j, ], na.rm = TRUE),
                                                boot.p = unname(pr$p[j]),
                                                n.organ = length(have),
                                                organ.rank = as.integer(rk[j]),
                                                stringsAsFactors = FALSE)
        }
      }
    }
  }

  if(length(rows) > 0){
    results = do.call(rbind, rows)
  }else{
    results = data.frame()
  }
  if(nrow(results) > 0){
    colnames(results)[colnames(results) == "EM"] = em
    results$organ.best = !is.na(results$organ.rank) & results$organ.rank == 1L
    rownames(results) = NULL
  }

  out = list(results = results, receiver = receiver, senders = labs, sender.organs = labs,
             directions = unname(dirs), shared.types = shared, dropped.types = dropped,
             components = list(receiver = r.store, senders = s.store),
             params = list(n_boot = B, K = K, N = N, CI = ref$CI, em.column = em, ecdf.type = ref$ecdf.type,
                           ties.method = ref$ties.method, use.LSdata = ref$use.LSdata, seed = ref$seed,
                           replicates = "reused from the comparison workflow"))
  class(out) = "OCmultisender"

  return(list(res = out, filt = filt))
}


#' @title Organ-specific pathways from several comparison analyses, in both conditions
#' @description
#' Several comparison analyses (one per sender organ) sharing the receiver organ are compared condition by condition,
#' with the bootstrap replicates kept by CA_net_analysis (see OC_organ_specificity). All the comparison analyses must be
#' run with the same seed and R, so that the receiver organ is resampled in the same way.
#'
#' @param object.list a named list of CAOC objects after CA_net_analysis(seed = ...), one per sender organ.
#' @param receiver the receiver organ.
#' @param alpha the significance level of the calls, 0.05 by default.
#' @param p.adjust.method the method of p-value adjustment, "BH" by default.
#' @param ls.tol the lowest LS level of the sender kept, 1e-6 by default. NULL: no filtering.
#' @param verbose whether to report the progress.
#'
#' @return an OCmultisenderCA object: a list with the results of each condition (OCmultisender), the conditions and the receiver organ.
#' @export
CAOC_organ_specificity <- function(object.list, receiver, alpha = 0.05, p.adjust.method = "BH",
                                   ls.tol = 1e-6, verbose = TRUE) {

  object.list = .oc_se_compat(object.list)

  if( !is.list(object.list) || length(object.list) < 2 ){
    stop("'object.list' must be a list of at least two CAOC objects.")
  }
  for (o in object.list) {
    if(!receiver %in% o@organs){
      stop("Every object must contain the receiver organ '", receiver, "'.")
    }
  }
  if(is.null(names(object.list))){
    lab = c()
    for (k in 1:length(object.list)) {
      lab[k] = setdiff(object.list[[k]]@organs, receiver)[1]
    }
    names(object.list) = lab
  }
  conds = object.list[[1]]@conditions
  for (o in object.list) {
    if(!identical(o@conditions, conds)){
      stop("All objects must have the same conditions, in the same order.")
    }
  }

  # the receiver must be the same cells in all the objects
  r1 = object.list[[1]]
  rp1 = match(receiver, r1@organs)
  for (lb in names(object.list)[-1]) {
    o = object.list[[lb]]
    rp = match(receiver, o@organs)
    if( !identical(colnames(o@data.list[[rp]]), colnames(r1@data.list[[rp1]])) ||
        !identical(as.character(o@idents.list[[rp]]), as.character(r1@idents.list[[rp1]])) ){
      stop("The receiver organ '", receiver, "' is not the same cells in '", lb, "' as in '", names(object.list)[1], "'.")
    }
  }

  res = list()
  for (i in 1:2) {

    cond = conds[i]
    if(verbose){ message("== Condition '", cond, "'") }

    src = list()
    for (lb in names(object.list)) {
      o = object.list[[lb]]
      rp = match(receiver, o@organs)
      sp = 3L - rp
      s.org = o@organs[sp]
      cells = names(o@conditions.list[[sp]])[o@conditions.list[[sp]] == cond]
      src[[lb]] = list(net = o@net[[i]], pv = o@options$ecdf.pvalue.conditions[[cond]], s.pos = sp, r.pos = rp,
                       LSdata = o@LSdata[[i]][[s.org]],
                       types = levels(fct_drop(factor(o@idents.list[[sp]][cells]))))
    }

    x = .oc_organspec_reuse(src, receiver = receiver, ls.tol = ls.tol, verbose = verbose)
    res[[cond]] = .oc_organ_finish(x$res, alpha = alpha, p.adjust.method = p.adjust.method, ls.tol = ls.tol,
                                   em.column = x$res$params$em.column, filt = x$filt)
  }

  out = list(results = res, conditions = conds, receiver = receiver)
  class(out) = "OCmultisenderCA"
  return(out)
}


#' @title Organ-specific pathways in a multi-organ analysis, in both conditions
#' @description
#' The organ pairs of MO_pairwise_analysis that contain the receiver organ are compared condition by condition, with
#' the bootstrap replicates kept by MO_pairwise_analysis (see OC_organ_specificity).
#'
#' @param object the multi-organ OrganChat object given to MO_pairwise_analysis.
#' @param MO.net.list the output of MO_pairwise_analysis(object, seed = ...).
#' @param receiver the receiver organ.
#' @param senders the sender organs to compare, NULL by default (all the other organs).
#' @param alpha the significance level of the calls, 0.05 by default.
#' @param p.adjust.method the method of p-value adjustment, "BH" by default.
#' @param ls.tol the lowest LS level of the sender kept, 1e-6 by default. NULL: no filtering.
#' @param verbose whether to report the progress.
#'
#' @return an OCmultisenderCA object: a list with the results of each condition (OCmultisender), the conditions and the receiver organ.
#' @export
MOOC_organ_specificity <- function(object, MO.net.list, receiver, senders = NULL, alpha = 0.05,
                                   p.adjust.method = "BH", ls.tol = 1e-6, verbose = TRUE) {

  object = .oc_se_compat(object)
  MO.net.list = .oc_se_compat(MO.net.list)

  pairs = MO.net.list[[length(MO.net.list)]]
  if(!is.matrix(pairs)){
    stop("'MO.net.list' must be the result of MO_pairwise_analysis().")
  }
  if(!receiver %in% object@organs){
    stop("'", receiver, "' is not an organ of the object.")
  }
  conds = object@conditions

  # the organ pairs with the receiver organ
  use = which(apply(pairs, 2, function(p) receiver %in% p))
  s.orgs = c()
  for (j in seq_along(use)) {
    s.orgs[j] = setdiff(pairs[, use[j]], receiver)
  }
  if(!is.null(senders)){
    keep = s.orgs %in% senders
    use = use[keep]
    s.orgs = s.orgs[keep]
  }
  if(length(use) < 2){
    stop("At least two sender organs are needed; found: ", paste(s.orgs, collapse = ", "))
  }
  for (k in use) {
    if(is.null(attr(MO.net.list[[k]], "ecdf.pvalue"))){
      stop("The organ pair ", paste(pairs[, k], collapse = "-"), " keeps no bootstrap replicates. ",
           "Run MO_pairwise_analysis(seed = ..., keep.replicates = TRUE).")
    }
  }

  res = list()
  for (i in seq_along(conds)) {

    cond = conds[i]
    if(verbose){ message("== Condition '", cond, "'") }

    src = list()
    for (j in 1:length(use)) {
      k = use[j]
      s.org = s.orgs[j]
      rp = match(receiver, pairs[, k])
      sp = 3L - rp
      cells = names(object@conditions.list[[s.org]])[object@conditions.list[[s.org]] == cond]
      src[[j]] = list(net = MO.net.list[[k]][[i]], pv = attr(MO.net.list[[k]], "ecdf.pvalue")[[cond]],
                      s.pos = sp, r.pos = rp,
                      LSdata = object@LSdata[[i]][[s.org]],
                      types = levels(fct_drop(factor(object@idents.list[[s.org]][cells]))))
    }
    names(src) = s.orgs

    x = .oc_organspec_reuse(src, receiver = receiver, ls.tol = ls.tol, verbose = verbose)
    res[[cond]] = .oc_organ_finish(x$res, alpha = alpha, p.adjust.method = p.adjust.method, ls.tol = ls.tol,
                                   em.column = x$res$params$em.column, filt = x$filt)
  }

  out = list(results = res, conditions = conds, receiver = receiver)
  class(out) = "OCmultisenderCA"
  return(out)
}


#' @title Print an OCmultisenderCA object
#'
#' @param x the result of CAOC_organ_specificity or MOOC_organ_specificity.
#' @param ... not used
#'
#' @return x, invisibly
#' @method print OCmultisenderCA
#' @export
print.OCmultisenderCA <- function(x, ...) {
  cat("An OCmultisenderCA: organ specificity in ", length(x$conditions), " conditions (",
      paste(x$conditions, collapse = ", "), "), receiver organ ", x$receiver, "\n", sep = "")
  for (cc in names(x$results)) {
    cat("\n-- ", cc, "\n", sep = "")
    print(x$results[[cc]])
  }
  invisible(x)
}

# format the p-values of the plots
.oc_fmt_num <- function(p) {
  return(ifelse(is.na(p), "",
                ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3))))
}

.oc_fmt_p <- function(p) {
  return(ifelse(is.na(p), "",
                ifelse(p < 0.001, "p < 0.001", paste0("p = ", formatC(p, format = "f", digits = 3)))))
}


#' @title Which sender cell type, or which sender organ, dominates one pathway
#' @description
#' "violin": the bootstrap scores of each competing sender of the pathway into one receiver cell type (the observed
#' value as a diamond, the leader in dark); "heatmap": the mean pooled probability of each sender into each receiver cell type.
#'
#' @param x the result of OC_celltype_specificity (an OrganChat object), OC_organ_specificity, CAOC_celltype_specificity,
#' CAOC_organ_specificity or MOOC_organ_specificity.
#' @param path the pathway, as in the column 'Path' ("LS*R*SE*T").
#' @param receiver.group the receiver cell type (needed for type = "violin" if the pathway reaches several receiver cell types).
#' @param sender.group for organ specificity, the shared sender cell type (needed if the pathway is carried by several sender cell types).
#' @param dir for cell-type specificity, the direction, "forward" by default.
#' @param type "violin" (default) or "heatmap".
#' @param condition for a comparison analysis, the condition(s) to show; NULL by default (all of them).
#' @param p.label the numbers shown: "none", "p", "p.adj" or "both". NULL by default ("p" for the violin plot, "none" for the heatmap).
#'
#' @return a ggplot object
#' @import ggplot2
#' @export
OC_pathway_specificity_plot <- function(x, path, receiver.group = NULL, sender.group = NULL, dir = "forward",
                                        type = "violin", condition = NULL, p.label = NULL) {

  x = .oc_se_compat(x)

  # check the inputs
  if( !type %in% c("violin", "heatmap") ){
    stop("The input 'type' should be 'violin' or 'heatmap'.")
  }
  if(is.null(p.label)){
    if(type=="violin"){
      p.label = "p"
    }else{
      p.label = "none"
    }
  }else if( !p.label %in% c("none", "p", "p.adj", "both") ){
    stop("The input 'p.label' should be one of 'none', 'p', 'p.adj' or 'both'.")
  }

  sps = .oc_spec_list(x, condition)
  kind = sps[[1]]$kind
  is.CA = !identical(names(sps), "single")
  if( kind=="celltype" && !dir %in% .oc_spec_dirs ){
    stop("The input 'dir' should be 'forward', 'backward', 'self_organ1', or 'self_organ2'.")
  }

  # the rows of this pathway in each condition
  R = list()
  n.rows = 0
  for (cc in names(sps)) {
    t = sps[[cc]]$table
    t = t[t$Path == path, , drop = FALSE]
    if(kind=="celltype"){
      t = t[t$dir == dir, , drop = FALSE]
    }
    if( kind=="organ" && !is.null(sender.group) ){
      t = t[t$Sender.group == sender.group, , drop = FALSE]
    }
    R[[cc]] = t
    n.rows = n.rows + nrow(t)
  }
  if(n.rows==0){
    msg = paste0("Pathway '", path, "' was not found")
    if(kind=="celltype"){
      msg = paste0(msg, " in direction '", dir, "'")
    }
    if(!is.null(sender.group)){
      msg = paste0(msg, " for sender cell type '", sender.group, "'")
    }
    stop(msg, ".")
  }

  # the labels
  r1 = do.call(rbind, R)[1, ]
  pw = paste(r1$LS_name, r1$Receptor, r1$SE, r1$Target, sep = " -> ")
  if(kind=="celltype"){
    s.organ = r1$sender.organ
    r.organ = r1$receiver.organ
    y.lab = "sender cell type"
    if(!is.na(s.organ)){ y.lab = paste0(y.lab, " (", s.organ, ")") }
  }else{
    s.organ = NA
    r.organ = sps[[1]]$ms$receiver
    y.lab = "sender organ"
  }

  ##############################################################################
  # heatmap
  if(type=="heatmap"){

    hm = list()
    for (cc in names(sps)) {
      t = R[[cc]]
      if(nrow(t)==0){ next }
      t$condition = cc
      if(kind=="celltype"){
        t$sender = t$Sender.group
        t$panel = paste(t$sender.organ, "->", t$receiver.organ)
        t$n.pool = t$n.sender
      }else{
        t$sender = t$Sender.organ
        t$panel = t$Sender.group
        t$n.pool = t$n.organ
      }
      hm[[length(hm) + 1]] = t[, c("condition", "panel", "sender", "Receiver.group", "boot.prob", "boot.p", "boot.p.adj", "n.pool")]
    }
    hm = do.call(rbind, hm)

    # all the sender x receiver combinations of each panel (in any condition); the missing ones are grey
    grid = unique(hm[, c("panel", "sender")])
    grid = merge(grid, data.frame(Receiver.group = sort(unique(hm$Receiver.group))), by = NULL)
    grid = merge(grid, data.frame(condition = names(sps)), by = NULL)
    hm = merge(grid, hm, all.x = TRUE)

    if(p.label=="none"){
      pv = ""
    }else if(p.label=="p"){
      pv = .oc_fmt_num(hm$boot.p)
    }else if(p.label=="p.adj"){
      pv = .oc_fmt_num(hm$boot.p.adj)
    }else{
      pv = paste0(.oc_fmt_num(hm$boot.p), "\n(", .oc_fmt_num(hm$boot.p.adj), ")")
    }
    hm$label = ifelse(is.na(hm$boot.p), "", ifelse(hm$n.pool == 1, "only", pv))
    hm$condition = factor(hm$condition, levels = names(sps))
    ord = tapply(hm$boot.prob, hm$sender, mean, na.rm = TRUE)
    hm$sender = factor(hm$sender, levels = names(sort(ord, na.last = TRUE)))

    # one panel (e.g. "joint -> muscle"): shown as the subtitle
    panels = unique(hm$panel)
    one.panel = length(panels)==1
    sub = NULL
    if(one.panel){
      if(kind=="celltype"){
        sub = panels
      }else{
        sub = paste0(panels, " of each sender organ -> ", sps[[1]]$ms$receiver)
      }
    }
    x.lab = "receiver cell type"
    if(!is.na(r.organ)){ x.lab = paste0(x.lab, " (", r.organ, ")") }

    p = ggplot(hm, aes(x = .data$Receiver.group, y = .data$sender, fill = .data$boot.prob)) +
      geom_tile(colour = "white", linewidth = 1) +
      geom_text(aes(label = .data$label, colour = !is.na(.data$boot.prob) & .data$boot.prob > 0.6), size = 3.2) +
      scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
      scale_fill_gradientn(colours = c("#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#104281"),
                           limits = c(0, 1), na.value = "#F0F0F0", name = "mean pooled\nprobability")
    if(one.panel){
      if(is.CA){
        p = p + facet_grid(. ~ condition)
      }
    }else if(is.CA){
      p = p + facet_grid(panel ~ condition, scales = "free_y", space = "free_y")
    }else{
      p = p + facet_grid(panel ~ ., scales = "free_y", space = "free_y")
    }
    p = p + labs(title = pw, subtitle = sub, x = x.lab, y = y.lab) +
      theme_minimal() +
      theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1),
            strip.text.y = element_text(angle = 0))
    return(p)
  }

  ##############################################################################
  # violin plot of one receiver cell type
  if(is.null(receiver.group)){
    rg = c()
    for (t in R) {
      rg = c(rg, t$Receiver.group)
    }
    rg = unique(rg)
    if(length(rg)==1){
      receiver.group = rg
    }else{
      stop("Give 'receiver.group'; the pathway reaches: ", paste(sort(rg), collapse = ", "))
    }
  }
  n.rows = 0
  for (cc in names(R)) {
    R[[cc]] = R[[cc]][R[[cc]]$Receiver.group == receiver.group, , drop = FALSE]
    n.rows = n.rows + nrow(R[[cc]])
  }
  if(n.rows==0){
    stop("Pathway '", path, "' does not reach receiver cell type '", receiver.group, "'.")
  }
  if( kind=="organ" && is.null(sender.group) ){
    sg = c()
    for (t in R) {
      sg = c(sg, t$Sender.group)
    }
    sg = unique(sg)
    if(length(sg)==1){
      sender.group = sg
    }else{
      stop("Give 'sender.group' (the shared sender cell type); the pathway is carried by: ", paste(sort(sg), collapse = ", "))
    }
    for (cc in names(R)) {
      R[[cc]] = R[[cc]][R[[cc]]$Sender.group == sender.group, , drop = FALSE]
    }
  }

  # bootstrap scores, observed values and labels of each sender, in each condition
  long = list()
  obs = list()
  lab = list()
  strip = c()
  for (cc in names(sps)) {

    t = R[[cc]]
    if(nrow(t)==0){
      if(is.CA){
        strip[cc] = paste0(cc, ": pathway not carried")
      }else{
        strip[cc] = "pathway not carried"
      }
      next
    }

    if(kind=="celltype"){
      M = .oc_bs_replicates(sps[[cc]]$bs, path = path, receiver.group = receiver.group, dir = dir)
    }else{
      M = Export_multisender_replicates(sps[[cc]]$ms, path = path, sender.group = sender.group, receiver.group = receiver.group)
    }
    snd = rownames(M)
    if(kind=="celltype"){
      m = match(snd, t$Sender.group)
      rank = t$sender.rank[m]
    }else{
      m = match(snd, t$Sender.organ)
      rank = t$organ.rank[m]
    }

    long[[cc]] = data.frame(condition = cc, sender = rep(snd, times = ncol(M)), value = as.vector(M),
                            leader = rep(!is.na(rank) & rank == 1, times = ncol(M)), stringsAsFactors = FALSE)
    obs[[cc]] = data.frame(condition = cc, sender = snd, value = unname(attr(M, "observed")), stringsAsFactors = FALSE)

    p = t$boot.p[m]
    pa = t$boot.p.adj[m]
    if(p.label=="none"){
      txt = rep("", length(p))
    }else if(p.label=="p"){
      txt = .oc_fmt_p(p)
    }else if(p.label=="p.adj"){
      txt = ifelse(is.na(pa), "", paste0("adj. ", .oc_fmt_num(pa)))
    }else{
      txt = ifelse(!is.na(pa), paste0(.oc_fmt_p(p), "\nadj. ", .oc_fmt_num(pa)), .oc_fmt_p(p))
    }
    if(length(snd)==1){ txt = "only sender" }
    lab[[cc]] = data.frame(condition = cc, sender = snd, value = apply(M, 1, max, na.rm = TRUE), label = txt,
                           stringsAsFactors = FALSE)

    if(length(snd) > 1){
      n.snd = paste0(length(snd), " senders")
    }else{
      n.snd = paste0(length(snd), " sender")
    }
    if(is.CA){
      strip[cc] = paste0(cc, " (", n.snd, ")")
    }else{
      strip[cc] = n.snd
    }
  }
  long = do.call(rbind, long)
  obs = do.call(rbind, obs)
  lab = do.call(rbind, lab)

  # the senders are ordered by their mean in the first condition shown
  mm = stats::aggregate(value ~ condition + sender, data = long, FUN = mean)
  mm = mm[order(match(mm$condition, names(sps)), -mm$value), ]
  lev = unique(mm$sender)
  strip.levels = unname(strip[names(sps)])
  long$sender = factor(long$sender, levels = lev)
  long$facet = factor(strip[long$condition], levels = strip.levels)
  obs$sender = factor(obs$sender, levels = lev)
  obs$facet = factor(strip[obs$condition], levels = strip.levels)
  lab$sender = factor(lab$sender, levels = lev)
  lab$facet = factor(strip[lab$condition], levels = strip.levels)

  rng = range(long$value, na.rm = TRUE)
  pad = diff(rng)*0.12 + 1e-6
  lab$value = lab$value + pad*0.25

  if(!is.na(r.organ)){
    title = paste0(pw, "  Receiver: ", r.organ, " (", receiver.group, ")")
  }else{
    title = paste0(pw, "  Receiver: ", receiver.group)
  }
  if(kind=="celltype"){
    x.lab = y.lab
  }else{
    x.lab = paste0("sender organ (", sender.group, " of each organ)")
  }

  p = ggplot(long, aes(x = .data$sender, y = .data$value)) +
    geom_violin(aes(fill = .data$leader), colour = NA, alpha = 0.55, scale = "width", width = 0.8) +
    geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", colour = "#52514e", linewidth = 0.3) +
    geom_point(data = obs, colour = "#0b0b0b", size = 2.2, shape = 18) +
    geom_text(data = lab, aes(label = .data$label), size = 3, vjust = 0, lineheight = 0.9, colour = "#0b0b0b") +
    scale_fill_manual(values = c(`TRUE` = "#1c5cab", `FALSE` = "#86b6ef"), guide = "none") +
    scale_y_continuous(limits = c(rng[1] - pad*0.2, rng[2] + pad*1.6)) +
    facet_wrap(~ facet, nrow = 1, drop = FALSE) +
    labs(title = title,
         subtitle = "Bootstrap signaling probability of every competing sender. Diamond = observed value; dark = leader",
         x = x.lab,
         y = "Percentile-based communication score") +
    theme_minimal() +
    theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1),
          strip.text = element_text(face = "bold"), plot.subtitle = element_text(size = 9))

  return(p)
}
