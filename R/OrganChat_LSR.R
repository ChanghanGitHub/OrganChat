# LS-R module: the long-range signal (LS) - receptor pairs, without the receptor - SE - target
# part of the pathways. The results are stored in object@options$LSR only.


# Hill term of the LS-R layer (as in cal_singlechat_prob)
.oc_lsr_hill <- function(LS.value, Receptor.value, K, N) {
  x = LS.value
  x[x <= 0] = 0
  y = x * Receptor.value
  return(y^N/(y^N + K^N))
}

# candidate LS-R pairs of the first layer of the DB
.oc_lsr_candidates <- function(LSdata, DGdata, DB, LS = NULL, receptor = NULL,
                               hmdb_dictionary = OrganChat::OrganChatDB_hmdb_dictionary) {

  LS.list = intersect(rownames(LSdata[[1]]), rownames(LSdata[[2]]))
  DG.list = intersect(rownames(DGdata[[1]]), rownames(DGdata[[2]]))
  name.list = unique(c(LS.list, DG.list))

  db = as.data.frame(DB[[1]])
  db = db[(db$from %in% name.list) & (db$to %in% name.list), c("from", "to", "category", "id")]
  colnames(db)[1:2] = c("LS", "Receptor")
  if(!is.null(LS)){
    db = db[db$LS %in% LS, ]
  }
  if(!is.null(receptor)){
    db = db[db$Receptor %in% receptor, ]
  }

  # an LS cannot be its own receptor (as in OCnet0_infer)
  db = db[!(!is.na(db$LS) & !is.na(db$Receptor) & db$LS == db$Receptor), ]
  db$Path = paste(db$LS, db$Receptor, sep = "*")
  db = db[!duplicated(db$Path), ]

  # find the metabolite name (the first name of each ID in the dictionary; the LS itself if not found)
  if(nrow(db) > 0){
    dict.id = hmdb_dictionary[[1]]
    dict.name = hmdb_dictionary[[2]]
    first = !duplicated(dict.id)
    LS_name = dict.name[first][match(db$LS, dict.id[first])]
    LS_name[is.na(LS_name)] = db$LS[is.na(LS_name)]
    db$LS_name = LS_name
  }else{
    db$LS_name = character(0)
  }
  rownames(db) = NULL

  return(db)
}

# an empty table of LS-R pairs
.oc_lsr_empty <- function(cand) {
  df = cand[0, c("LS", "Receptor", "category", "id", "Path", "LS_name")]
  df$Sender.group = character(0)
  df$Receiver.group = character(0)
  df$LS.value = numeric(0)
  df$Receptor.value = numeric(0)
  df$chatP_LSR = numeric(0)
  return(df)
}

# LS-R pairs of one direction, for each sender-receiver group pair
.oc_lsr_onedir <- function(LSdata, DGdata, organs, idents.list, cand, dir, cutoff_value, K, N) {

  # sender and receiver organs
  if(dir=="forward"){
    S.organ = organs[1]
    R.organ = organs[2]
  }else if(dir=="backward"){
    S.organ = organs[2]
    R.organ = organs[1]
  }else if(dir=="self_organ1"){
    S.organ = organs[1]
    R.organ = organs[1]
  }else{
    S.organ = organs[2]
    R.organ = organs[2]
  }
  self = dir %in% c("self_organ1", "self_organ2")
  S.group = levels(idents.list[[S.organ]])
  R.group = levels(idents.list[[R.organ]])

  cols = c("LS", "Receptor", "category", "id", "Path", "LS_name", "Sender.group", "Receiver.group",
           "LS.value", "Receptor.value", "chatP_LSR")

  LSs = LSdata[[S.organ]]
  LSr = LSdata[[R.organ]]
  DGr = DGdata[[R.organ]]

  out = list()
  nm = character(0)
  for (sender in S.group) {
    for (receiver in R.group) {

      if(self){
        nm = c(nm, paste0(S.organ, "_", sender, "_to_", receiver))
      }else{
        nm = c(nm, paste0(sender, "_to_", receiver))
      }
      k = length(nm)

      if( !sender %in% colnames(LSs) || (!self && !receiver %in% colnames(LSr)) || !receiver %in% colnames(DGr) ){
        out[[k]] = .oc_lsr_empty(cand)[, cols]
        next
      }

      # LS values: sender - receiver (between organs), sender (within an organ)
      s = data.frame(LS = rownames(LSs), LS.value_s = LSs[, sender], Type_s = LSs[, "Type"])
      if(self){
        d = s
        keep = (d$Type_s == "flux" & d$LS.value_s > 0) | d$Type_s == "amount"
        d = d[keep, ]
        d$LS.value = d$LS.value_s - 0
      }else{
        r = data.frame(LS = rownames(LSr), LS.value_r = LSr[, receiver], Type_r = LSr[, "Type"])
        d = inner_join(s, r, by = join_by(LS), relationship = "many-to-many")
        keep = (d$Type_s == "flux" & d$Type_r == "flux" & d$LS.value_s > 0 & d$LS.value_r < 0) |
          (d$Type_s == "amount" & d$Type_r == "amount")
        d = d[keep, ]
        d$LS.value = d$LS.value_s - d$LS.value_r
      }
      d = d[d$LS.value >= cutoff_value[1], c("LS", "LS.value")]

      # receptor expression in the receiver group
      g = data.frame(Receptor = rownames(DGr), Receptor.value = DGr[, receiver])
      g = g[g$Receptor.value >= cutoff_value[2], ]

      if( nrow(d)==0 || nrow(g)==0 ){
        out[[k]] = .oc_lsr_empty(cand)[, cols]
        next
      }

      df = cand[cand$LS %in% d$LS & cand$Receptor %in% g$Receptor, c("LS", "Receptor", "category", "id", "Path", "LS_name")]
      df$Sender.group = rep(sender, nrow(df))
      df$Receiver.group = rep(receiver, nrow(df))
      df = left_join(df, d, by = join_by(LS), relationship = "many-to-many")
      df = left_join(df, g, by = join_by(Receptor), relationship = "many-to-many")
      df = df[!duplicated(df), ]
      df$chatP_LSR = .oc_lsr_hill(df$LS.value, df$Receptor.value, K, N)
      rownames(df) = NULL
      out[[k]] = df[, cols]
    }
  }
  names(out) = nm

  return(out)
}

# the LS-R part of the pathways in object@net[[i]] (NULL if there is none)
.oc_lsr_netrows <- function(object, i) {

  if( length(object@net) < i || length(object@net[[i]])==0 ){
    return(NULL)
  }
  need = c("Sender.group", "Receiver.group", "LS", "Receptor", "LS.value", "Receptor.value", "chatP_layer1")

  out = list()
  for (d in intersect(c("forward", "backward", "self_organ1", "self_organ2"), names(object@net[[i]]))) {
    x = list()
    for (z in object@net[[i]][[d]]) {
      if( is.data.frame(z) && nrow(z) > 0 && all(need %in% names(z)) ){
        x[[length(x) + 1]] = as.data.frame(z)[, need]
      }
    }
    if(length(x)==0){ next }
    x = do.call(rbind, x)
    x$dir = d
    out[[length(out) + 1]] = x
  }
  out = do.call(rbind, out)

  if( is.null(out) || nrow(out)==0 ){
    return(NULL)
  }
  return(out)
}

# K and N of the pathway analysis in the object: those stored by the bootstrap, or those inferred
# from chatP_layer1 of the pathways; NULL if the object has no pathway analysis
.oc_lsr_pathway_KN <- function(object, comparison) {

  if(comparison){
    st = object@options$ecdf.pvalue.conditions
  }else{
    st = list(object@options$ecdf.pvalue)
  }
  KN = list()
  for (x in st) {
    if( is.list(x) && is.numeric(x$K) && is.numeric(x$N) ){
      KN[[length(KN) + 1]] = c(K = x$K, N = x$N)
    }
  }
  if(length(KN) > 0){
    if( length(KN) > 1 && !isTRUE(all.equal(KN[[1]], KN[[2]])) ){
      warning("The two conditions were analyzed with different K/N; the values of the first condition are used.")
    }
    return(list(K = unname(KN[[1]]["K"]), N = unname(KN[[1]]["N"]), source = "pathway analysis settings"))
  }

  # inferred from the pathways: logit(chatP_layer1) = N*log(LS.value*Receptor.value) - N*log(K)
  if(comparison){ n.layer = 2 }else{ n.layer = 1 }
  rows = list()
  for (i in 1:n.layer) {
    rows[[i]] = .oc_lsr_netrows(object, i)
  }
  rows = do.call(rbind, rows)
  if(is.null(rows)){
    return(NULL)
  }
  x = pmax(rows$LS.value, 0) * rows$Receptor.value
  p = rows$chatP_layer1
  ok = is.finite(x) & x > 0 & is.finite(p) & p > 1e-12 & p < 1 - 1e-12
  if( sum(ok) < 2 || length(unique(x[ok])) < 2 ){
    return(NULL)
  }
  fit = stats::lm(log(p[ok]) - log1p(-p[ok]) ~ log(x[ok]))
  N = signif(unname(stats::coef(fit)[2]), 8)
  K = signif(exp(-unname(stats::coef(fit)[1])/N), 8)
  if( !is.finite(K) || !is.finite(N) || N <= 0 || K <= 0 ){
    return(NULL)
  }
  return(list(K = K, N = N, source = "inferred from chatP_layer1 of the pathways in object@net"))
}

# stack the LS-R tables of the directions 'dir'
.oc_lsr_stack <- function(net, dir) {
  out = list()
  for (d in dir) {
    x = do.call(rbind, net[[d]])
    if( is.null(x) || nrow(x)==0 ){ next }
    x$dir = d
    out[[length(out) + 1]] = x
  }
  return(do.call(rbind, out))
}

#' @title Signaling probability of the LS-receptor pairs
#' @description
#' Infer the long-range signal (LS) - receptor pairs between and within the two organs, without the receptor - signaling
#' effector - target part of the pathways. All the LS-receptor pairs of the first layer of OrganChatDB are candidates
#' (also the receptors without a downstream SE). The pairs are filtered with the same rules as filter_OCnet0, and the signaling
#' probability is the first Hill term of the OrganChat model, chatP_LSR = (LS*R)^N/((LS*R)^N + K^N), the same as chatP_layer1
#' of cal_netchat_prob. The LS-R pairs and the pathways must use the same K and N: if the object already has a pathway analysis,
#' its K and N are used. The results are stored in object@options$LSR (net, candidates, settings and layer1.check).
#'
#' @param object an OrganChat object of two organs, after cal_scRNA.bygroup (single condition) or CA_cal_scRNA.bygroup
#' (comparison of two conditions), and the metabolite functions.
#' @param DB the OrganChatDB used in the analysis, OrganChatDB_mouse (default) or OrganChatDB_human. Only its first layer is used.
#' @param LS the list of LS to use, NULL by default (all of them).
#' @param receptor the list of receptors to use, NULL by default (all of them).
#' @param cutoff_value a vector of 2 cutoff values: the minimum LS value (sender - receiver) and the minimum receptor expression,
#' c(0, 0) by default.
#' @param K half-saturation constant of the Hill function. NULL by default: the K of the pathway analysis in the object, or 0.5.
#' @param N Hill coefficient. NULL by default: the N of the pathway analysis in the object, or 2.
#' @param hmdb_dictionary OrganChat-provided database matching "metabolite name" and the HMDB ID.
#' @param verbose whether to report the number of LS-R pairs.
#'
#' @importFrom dplyr inner_join left_join join_by
#'
#' @return an OrganChat object
#' @export
OC_LSR_prob <- function(object,
                        DB = OrganChat::OrganChatDB_mouse,
                        LS = NULL,
                        receptor = NULL,
                        cutoff_value = c(0, 0),
                        K = NULL,
                        N = NULL,
                        hmdb_dictionary = OrganChat::OrganChatDB_hmdb_dictionary,
                        verbose = TRUE) {

  object = .oc_se_compat(object)

  # check the inputs
  if(length(object@organs)!=2){
    stop("OC_LSR_prob() takes an object of two organs. For a multi-organ object, run it on the ",
         "comparison object of each organ pair.")
  }
  if(is.null(cutoff_value)){ cutoff_value = c(0, 0) }
  if( !is.numeric(cutoff_value) || length(cutoff_value)!=2 ){
    stop("The input 'cutoff_value' should be a numeric vector of 2 values (LS, receptor).")
  }
  comparison = length(object@conditions)==2
  if(comparison){
    conds = object@conditions
    n.layer = 2
  }else{
    conds = NULL
    n.layer = 1
  }

  for (i in 1:n.layer) {
    no.data = length(object@LSdata) < i || length(object@DGdata) < i ||
      length(object@LSdata[[i]]) < 2 || length(object@DGdata[[i]]) < 2
    if(!no.data){
      for (x in c(object@LSdata[[i]], object@DGdata[[i]])) {
        if(NROW(x)==0){ no.data = TRUE }
      }
    }
    if(no.data){
      if(comparison){
        stop("No LS or expression data for condition '", conds[i], "'. Run CA_cal_scRNA.bygroup()",
             " (and the metabolite functions) first.")
      }else{
        stop("No LS or expression data. Run cal_scRNA.bygroup() (and the metabolite functions) first.")
      }
    }
  }

  # K and N: those of the pathway analysis in the object, or those given, or the defaults of cal_netchat_prob
  if( (!is.null(K) && (!is.numeric(K) || length(K)!=1)) || (!is.null(N) && (!is.numeric(N) || length(N)!=1)) ){
    stop("'K' and 'N' must be single numbers.")
  }
  pk = .oc_lsr_pathway_KN(object, comparison)
  if(!is.null(pk)){
    if( (!is.null(K) && !isTRUE(all.equal(K, pk$K))) || (!is.null(N) && !isTRUE(all.equal(N, pk$N))) ){
      if(is.null(K)){ K = pk$K }
      if(is.null(N)){ N = pk$N }
      stop("K = ", K, ", N = ", N,
           " differ from the pathway analysis in the object (K = ", pk$K, ", N = ", pk$N, "; ", pk$source,
           "). The LS-R pairs and the full pathways must use the same K and N: leave K and N NULL, ",
           "or rerun the pathway analysis with the new values first.")
    }
    K = pk$K
    N = pk$N
    KN.source = pk$source
  }else if( !is.null(K) && !is.null(N) ){
    KN.source = "argument (no pathway analysis in the object yet: use the same K and N for it)"
  }else{
    if( is.null(K) && is.null(N) ){
      KN.source = "default of cal_netchat_prob() (no pathway analysis in the object yet)"
    }else{
      KN.source = "argument and default of cal_netchat_prob() (no pathway analysis in the object yet)"
    }
    if(is.null(K)){ K = 0.5 }
    if(is.null(N)){ N = 2 }
  }

  # candidate LS-R pairs (for a comparison: those in both conditions, as in CA_net0_infer)
  cand.list = list()
  for (i in 1:n.layer) {
    cand.list[[i]] = .oc_lsr_candidates(object@LSdata[[i]], object@DGdata[[i]], DB, LS = LS, receptor = receptor,
                                        hmdb_dictionary = hmdb_dictionary)
  }
  cand = cand.list[[1]]
  if(n.layer==2){
    cand = cand[cand$Path %in% intersect(cand$Path, cand.list[[2]]$Path), ]
  }
  rownames(cand) = NULL
  if(nrow(cand)==0){
    stop("No LS-receptor pair of the DB was found in the data.")
  }

  # LS-R pairs of each direction (and each condition)
  dirs = c("forward", "backward", "self_organ1", "self_organ2")
  net = list()
  for (i in 1:n.layer) {
    res = list()
    for (d in dirs) {
      res[[d]] = .oc_lsr_onedir(object@LSdata[[i]], object@DGdata[[i]], object@organs, object@idents.list,
                                cand, d, cutoff_value, K, N)
    }
    net[[i]] = res
  }
  if(comparison){
    names(net) = conds
  }else{
    net = net[[1]]
  }

  # check: chatP_LSR must be equal to chatP_layer1 of the pathways in object@net
  key <- function(x){
    return(paste(x$dir, x$Sender.group, x$Receiver.group, x$LS, x$Receptor, sep = "\r"))
  }
  check = list()
  for (i in 1:n.layer) {
    rows = .oc_lsr_netrows(object, i)
    if(is.null(rows)){ next }
    if(comparison){
      lsr = net[[i]]
    }else{
      lsr = net
    }
    tab = .oc_lsr_stack(lsr, names(lsr))
    if(is.null(tab)){
      m = rep(NA_integer_, nrow(rows))
    }else{
      m = match(key(rows), key(tab))
    }
    d = abs(tab$chatP_LSR[m] - rows$chatP_layer1)
    if(all(is.na(d))){
      max.diff = NA_real_
    }else{
      max.diff = max(d, na.rm = TRUE)
    }
    if(comparison){
      cond = conds[i]
    }else{
      cond = NA_character_
    }
    check[[length(check) + 1]] = data.frame(condition = cond, n.pathway = nrow(rows),
                                            n.found = sum(!is.na(m)), max.diff = max.diff)
  }
  check = do.call(rbind, check)
  if(!is.null(check)){
    if(any(check$n.found < check$n.pathway)){
      warning("Some pathways in object@net have no matching LS-R pair (different 'LS', 'receptor' or ",
              "'cutoff_value' than the pathway analysis?).")
    }
    if(any(check$max.diff > 1e-10, na.rm = TRUE)){
      # same K and N: the LS or receptor values changed after the pathway analysis
      warning("chatP_LSR differs from chatP_layer1 of the pathways in object@net (largest difference ",
              signif(max(check$max.diff, na.rm = TRUE), 3), ") although K and N are the same: the LS or ",
              "expression data of the object changed after the pathway analysis.")
    }
  }

  object@options$LSR = list(net = net, candidates = cand,
                            settings = list(K = K, N = N, KN.source = KN.source, cutoff_value = cutoff_value,
                                            LS = LS, receptor = receptor, conditions = conds),
                            layer1.check = check)

  if(verbose){
    message("K = ", K, ", N = ", N, " (", KN.source, ")")
    if(!is.null(check)){
      if(all(check$max.diff <= 1e-10, na.rm = TRUE)){
        diff.text = "identical"
      }else{
        diff.text = paste0("largest difference ", signif(max(check$max.diff, na.rm = TRUE), 3))
      }
      message("chatP_LSR vs chatP_layer1 of the ", sum(check$n.pathway), " pathways in object@net: ", diff.text)
    }
    # number of LS-R pairs
    count <- function(x){
      n = 0L
      for (d in x) {
        for (z in d) { n = n + NROW(z) }
      }
      return(n)
    }
    if(comparison){
      n.pairs = c(count(net[[1]]), count(net[[2]]))
      message("LS-R pairs (sender-receiver cell-group pairs, all directions): ",
              paste0(conds, ": ", n.pairs, collapse = "; "),
              " (", nrow(cand), " candidate LS-R pairs)")
    }else{
      message("LS-R pairs (sender-receiver cell-group pairs, all directions): ", count(net),
              " (", nrow(cand), " candidate LS-R pairs)")
    }
  }

  return(object)
}

#' @title Table of the LS-receptor pairs and their signaling probability
#' @description
#' Export the LS-R pairs of OC_LSR_prob as one table, sorted by chatP_LSR.
#'
#' @param object an OrganChat object after OC_LSR_prob.
#' @param dir the directions to include ("forward", "backward", "self_organ1", "self_organ2"), NULL by default (all of them).
#' @param condition for a comparison analysis, the conditions to include, NULL by default (both).
#' @param chatP_cutoff keep the pairs with chatP_LSR >= chatP_cutoff, NULL by default.
#'
#' @return a data frame
#' @export
Export_LSR_table <- function(object, dir = NULL, condition = NULL, chatP_cutoff = NULL) {

  object = .oc_se_compat(object)

  lsr = object@options$LSR
  if(is.null(lsr)){
    stop("No LS-R results in the object. Run OC_LSR_prob() first.")
  }

  # the LS-R pairs and the pathways must use the same K and N (the pathway analysis may be run after OC_LSR_prob)
  pk = .oc_lsr_pathway_KN(object, !is.null(lsr$settings$conditions))
  if( !is.null(pk) && (!isTRUE(all.equal(lsr$settings$K, pk$K)) || !isTRUE(all.equal(lsr$settings$N, pk$N))) ){
    stop("The LS-R pairs were computed with K = ", lsr$settings$K, ", N = ", lsr$settings$N,
         ", but the pathway analysis in the object uses K = ", pk$K, ", N = ", pk$N,
         ". Rerun OC_LSR_prob() (with K and N left NULL) so that both use the same values.")
  }

  dirs = c("forward", "backward", "self_organ1", "self_organ2")
  if(is.null(dir)){ dir = dirs }
  if(!all(dir %in% dirs)){
    stop("'dir' must be among: ", paste(dirs, collapse = ", "))
  }

  conds = lsr$settings$conditions
  if(is.null(conds)){
    if(!is.null(condition)){
      warning("'condition' is ignored for a single-condition object.")
    }
    tab = .oc_lsr_stack(lsr$net, dir)
  }else{
    if(is.null(condition)){ condition = conds }
    if(!all(condition %in% conds)){
      stop("'condition' must be among: ", paste(conds, collapse = ", "))
    }
    tab = list()
    for (cn in condition) {
      x = .oc_lsr_stack(lsr$net[[cn]], dir)
      if(!is.null(x)){
        x$condition = cn
        tab[[length(tab) + 1]] = x
      }
    }
    tab = do.call(rbind, tab)
  }

  # no pair: an empty table with the same columns
  if(is.null(tab)){
    tab = .oc_lsr_empty(lsr$candidates)
    tab$dir = character(0)
    if(!is.null(conds)){
      tab$condition = character(0)
    }
    return(tab)
  }

  if(!is.null(chatP_cutoff)){
    tab = tab[tab$chatP_LSR >= chatP_cutoff, ]
  }
  tab = tab[order(-tab$chatP_LSR), ]
  rownames(tab) = NULL

  return(tab)
}
