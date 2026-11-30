
# sd of each row of a matrix (NA if the row has no value)
.oc_row_sd <- function(M) {
  return(apply(M, 1, function(z) if(all(is.na(z))) NA_real_ else sd(z)))
}

# resample the cells of one group n_boot times: list(obs, B, n.cell), with B the mean eCDF of each
# component in each replicate [component x n_boot]
.oc_boot_group <- function(ec, idents, group, components, n_boot, seed = NULL, block = NULL) {

  comp = intersect(components, ec$dimnames[[1]])
  cells = intersect(names(idents)[idents == group], ec$dimnames[[2]])
  n.g = length(cells)

  if( length(comp)==0 || n.g < 1 ){
    return(list(obs = numeric(0), B = matrix(numeric(0), nrow = 0, ncol = n_boot), n.cell = n.g))
  }

  if(isTRUE(ec$sparse)){
    if(is.na(ec$zero.value)){
      base = 0
    }else{
      base = ec$zero.value
    }
    S = ec$values[comp, cells, drop = FALSE]
    S@x = S@x - base
  }else{
    base = 0
    S = ec$values[comp, cells, drop = FALSE]
  }

  obs = base + as.numeric(Matrix::rowSums(S))/n.g
  names(obs) = comp

  # the components that are constant in this group get exactly their value (and sd = 0)
  if(isTRUE(ec$sparse)){
    nnz.row = tabulate(S@i + 1L, nbins = length(comp))
    const = nnz.row == 0
    const.val = rep(base, length(comp))
  }else{
    rmin = apply(S, 1, min)
    rmax = apply(S, 1, max)
    const = rmin == rmax
    const.val = base + rmin
  }
  obs[const] = const.val[const]

  # a group of one cell cannot be resampled
  if(n.g < 2){
    B = matrix(rep(obs, n_boot), nrow = length(comp), ncol = n_boot, dimnames = list(comp, NULL))
    return(list(obs = obs, B = B, n.cell = n.g))
  }

  if(!is.null(seed)){ set.seed(seed) }

  if(is.null(block)){
    blk = max(1, min(n_boot, floor(2e7/n.g)))
  }else{
    blk = block
  }
  B = matrix(NA_real_, nrow = length(comp), ncol = n_boot, dimnames = list(comp, NULL))
  done = 0
  while (done < n_boot) {
    nb = min(blk, n_boot - done)
    idx = matrix(sample.int(n.g, n.g*nb, replace = TRUE), nrow = n.g, ncol = nb)
    # W[i, b]: the number of times cell i is drawn in replicate b
    W = matrix(0, nrow = n.g, ncol = nb)
    for (b in 1:nb) {
      W[, b] = tabulate(idx[, b], nbins = n.g)
    }
    B[, (done + 1):(done + nb)] = base + as.matrix(S %*% W)/n.g
    done = done + nb
  }

  if(any(const)){
    B[const, ] = obs[const]
  }

  return(list(obs = obs, B = B, n.cell = n.g))
}

# observed and bootstrap scores of the pathways of one sender-receiver pair
.oc_score_pair <- function(df, s.boots, r.boot, em.column, K, N, n_boot) {

  nr = nrow(df)

  # LS: from the first data source that has it
  LS.obs = rep(NA_real_, nr)
  LS.src = rep(NA_character_, nr)
  LSb = matrix(NA_real_, nrow = nr, ncol = n_boot)
  for (label in c("RNA", "scMeta", "LSdata")) {
    src.boot = s.boots[[label]]
    if( is.null(src.boot) || length(src.boot$obs)==0 ){ next }
    need = which(is.na(LS.obs))
    if(length(need)==0){ break }
    hit = match(df$LS[need], names(src.boot$obs))
    got = which(!is.na(hit))
    if(length(got)==0){ next }
    rows = need[got]
    LS.obs[rows] = src.boot$obs[hit[got]]
    LSb[rows, ] = src.boot$B[hit[got], , drop = FALSE]
    LS.src[rows] = label
  }

  # receptor, SE and target: from the receiver group
  grab <- function(genes){
    if( is.null(r.boot) || length(r.boot$obs)==0 ){
      return(list(obs = rep(NA_real_, length(genes)), B = matrix(NA_real_, nrow = length(genes), ncol = n_boot)))
    }
    hit = match(genes, names(r.boot$obs))
    B = matrix(NA_real_, nrow = length(genes), ncol = n_boot)
    ok = which(!is.na(hit))
    if(length(ok) > 0){
      B[ok, ] = r.boot$B[hit[ok], , drop = FALSE]
    }
    return(list(obs = unname(r.boot$obs[hit]), B = B))
  }
  R = grab(df$Receptor)
  EM = grab(df[[em.column]])
  TT = grab(df$Target)

  obs.score = .oc_hill(LS.obs*R$obs, K, N) * .oc_hill(R$obs*EM$obs, K, N) * .oc_hill(EM$obs*TT$obs, K, N)
  Sc = .oc_hill(LSb*R$B, K, N) * .oc_hill(R$B*EM$B, K, N) * .oc_hill(EM$B*TT$B, K, N)

  return(list(LS.obs = LS.obs, LS.src = LS.src, LSb = LSb, R = R, EM = EM, TT = TT,
              obs.score = obs.score, Sc = Sc))
}


#' @title Bootstrap the mean eCDF of each component in each cell group of one organ
#' @description
#' The cells of each cell group are resampled with replacement n_boot times, and the mean eCDF of each component
#' (gene or metabolite) is calculated in each replicate.
#'
#' @param ecdf.mat an OCecdfMatrix of one organ (ecdf_expr).
#' @param idents a factor of cluster labels named with the cell barcodes.
#' @param geneuse the components to resample. NULL by default, meaning all the rows.
#' @param n_boot the number of bootstrap replicates, 1000 by default.
#' @param seed an integer seed, NULL by default. The seed of group k is seed + k.
#' @param block the number of replicates computed at once. NULL by default (chosen from the group size).
#' @param verbose whether to report the progress.
#'
#' @return a list with one element per cell group: obs (the observed means), B (component-by-replicate matrix) and n.cell.
#'
#' @import Matrix
#' @importFrom forcats fct_drop
#' @export
cal_ecdf_bootstrap <- function(ecdf.mat,
                               idents,
                               geneuse = NULL,
                               n_boot = 1000,
                               seed = NULL,
                               block = NULL,
                               verbose = TRUE) {

  if(!inherits(x = ecdf.mat, what = "OCecdfMatrix")){
    stop("The input 'ecdf.mat' must be an OCecdfMatrix returned by ecdf_expr().")
  }
  if( is.null(n_boot) || n_boot < 2 ){
    stop("The input 'n_boot' must be at least 2; 1000 is the default.")
  }

  if(is.null(geneuse)){ geneuse = ecdf.mat$dimnames[[1]] }

  idents = fct_drop(factor(idents))
  groups = levels(idents)

  res = vector("list", length(groups))
  names(res) = groups

  for (gi in seq_along(groups)) {
    if(verbose){
      message("  resampling group '", groups[gi], "' (", n_boot, " replicates)")
    }
    if(is.null(seed)){
      seed.g = NULL
    }else{
      seed.g = seed + gi
    }
    res[[gi]] = .oc_boot_group(ec = ecdf.mat, idents = idents, group = groups[gi],
                               components = geneuse, n_boot = n_boot, seed = seed.g, block = block)
  }

  return(res)
}


#' @title Bootstrap of each LS-R-SE-T pathway for each sender-receiver pair
#' @description
#' The mean eCDF of each component is bootstrapped in each cell group (each group is resampled once, and all the
#' senders of one receiver group share the draws of this group), and the communication probability on the eCDF scale
#' is recalculated in each replicate. The senders of the same pathway into the same receiver group can then be compared
#' on the same draws (cal_boot_probability). The results are stored in object@options$ecdf.bootstrap; object@net is not changed.
#'
#' @param object an OrganChat object after filter_OCnet0.
#' @param n_boot the number of bootstrap replicates of each cell group, 1000 by default.
#' @param K half-saturation constant of the Hill function, the default value is 0.5.
#' @param N Hill coefficient, the default value is 2.
#' @param CI the confidence level of the bootstrap interval, 0.95 by default.
#' @param scMeta.list an optional list of single-cell metabolite matrices, named by the organs.
#' @param use.LSdata whether to use the cluster-level LS data when an LS has no cell-level data, TRUE by default.
#' @param em.column the column of the SE, "SE" by default.
#' @param sender.comparison whether to compare each pair of senders of the same pathway into the same receiver group, TRUE by default.
#' @param ecdf.type the eCDF convention, "plain" by default (see ecdf_expr).
#' @param ties.method tie handling of the ranks, "average" by default (see argsort_expr).
#' @param single.condition the input is TRUE by default.
#' @param seed an integer seed, NULL by default. Each organ and cell group has its own seed derived from it.
#' @param verbose whether to report the progress.
#'
#' @return an OrganChat object
#'
#' @importFrom forcats fct_drop
#' @importFrom stats sd quantile
#' @export
cal_netchat_ecdf_bootstrap <- function(object,
                                       n_boot = 1000,
                                       K = 0.5,
                                       N = 2,
                                       CI = 0.95,
                                       scMeta.list = NULL,
                                       use.LSdata = TRUE,
                                       em.column = "SE",
                                       sender.comparison = TRUE,
                                       ecdf.type = "plain",
                                       ties.method = "average",
                                       single.condition = TRUE,
                                       seed = NULL,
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
  if( !ecdf.type %in% c("plain", "midpoint", "plus.one") ){
    stop("The input 'ecdf.type' must be one of 'plain', 'midpoint' or 'plus.one'.")
  }
  if(length(object@organs) < 2){
    stop("This function expects the two-organ OrganChat object used by filter_OCnet0().")
  }
  if(nrow(object@net0)==0){
    stop("'object@net0' is empty. Run OCnet0_infer() and filter_OCnet0() first.")
  }
  if(!em.column %in% colnames(object@net0)){
    stop("The column '", em.column, "' was not found in 'object@net0'. ",
         "Set 'em.column' to the column holding the effector molecule (usually 'SE').")
  }
  if( is.null(n_boot) || n_boot < 2 ){
    stop("The input 'n_boot' must be at least 2; 1000 is the default.")
  }
  if(!is.null(scMeta.list)){
    if( !is.list(scMeta.list) || is.null(names(scMeta.list)) ){
      stop("The input 'scMeta.list' must be a list of metabolite-by-cell matrices named with the organ names.")
    }
    unknown = setdiff(names(scMeta.list), object@organs)
    if(length(unknown) > 0){
      stop("These names in 'scMeta.list' are not organs of this object: ", paste(unknown, collapse = ", "))
    }
    for (nm in names(scMeta.list)) {
      if(!inherits(x = scMeta.list[[nm]], what = c("matrix", "Matrix", "dgCMatrix"))){
        stop("'scMeta.list$", nm, "' must be a metabolite-by-cell matrix.")
      }
      if(length(intersect(colnames(scMeta.list[[nm]]), names(object@idents.list[[nm]])))==0){
        stop("None of the cell barcodes in 'scMeta.list$", nm, "' are found in the cluster labels ",
             "of organ '", nm, "'.")
      }
    }
  }

  LS.all = unique(object@net0$LS)
  dirs = c("forward", "backward", "self_organ1", "self_organ2")
  organ.map = list(forward = c(1, 2), backward = c(2, 1), self_organ1 = c(1, 1), self_organ2 = c(2, 2))

  # only the components of the pathways in object@net are resampled: the LS of the sender organ,
  # and the receptor/SE/target of the receiver organ
  net.LS = list(character(0), character(0))
  net.DG = list(character(0), character(0))
  for (dir in dirs) {
    for (d in object@net[[con.layer]][[dir]]) {
      if( is.null(dim(d)) || nrow(d)==0 ){ next }
      s.o = organ.map[[dir]][1]
      r.o = organ.map[[dir]][2]
      net.LS[[s.o]] = union(net.LS[[s.o]], d$LS)
      net.DG[[r.o]] = union(net.DG[[r.o]], c(d$Receptor, d[[em.column]], d$Target))
    }
  }
  comps.RNA = list(unique(c(net.LS[[1]], net.DG[[1]])), unique(c(net.LS[[2]], net.DG[[2]])))

  ##############################################################################
  # 1. eCDF of each organ and each data source
  ec.list = list()
  for (o in 1:2) {
    if(is.null(scMeta.list)){
      scMeta = NULL
    }else{
      scMeta = scMeta.list[[object@organs[o]]]
    }
    ec.list[[o]] = .oc_ls_ecdfs(object = object, o = o, con.layer = con.layer, LS.all = LS.all, scMeta = scMeta,
                                use.LSdata = use.LSdata, ties.method = ties.method, ecdf.type = ecdf.type,
                                verbose = verbose, label = paste0("Organ '", object@organs[o], "' (", o, "/2)"))
  }

  ##############################################################################
  # 2. each cell group is resampled once (for each data source)
  cache = new.env(parent = emptyenv())

  boot_of <- function(o, source, group){
    key = paste(o, source, group, sep = "|")
    if(exists(key, envir = cache, inherits = FALSE)){
      return(get(key, envir = cache))
    }
    ec = ec.list[[o]][[source]]
    if(is.null(ec)){
      assign(key, NULL, envir = cache)
      return(NULL)
    }
    if(source=="RNA"){
      comps = comps.RNA[[o]]
    }else{
      comps = net.LS[[o]]
    }
    # the seed depends on the organ and the group only
    idents.o = fct_drop(factor(object@idents.list[[o]]))
    if(is.null(seed)){
      seed.g = NULL
    }else{
      seed.g = as.integer(seed + 1000L*o + match(group, levels(idents.o)))
    }
    res = .oc_boot_group(ec = ec, idents = idents.o, group = group, components = comps,
                         n_boot = n_boot, seed = seed.g)
    assign(key, res, envir = cache)
    return(res)
  }

  ##############################################################################
  # 3. for each direction and receiver group: all the senders share the draws of the receiver group
  q = c((1-CI)/2, 1-(1-CI)/2)
  cmp.rows = list()
  n.pairs = 0
  spec.net = list()

  for (dir in dirs) {

    net.dir = object@net[[con.layer]][[dir]]
    if(length(net.dir)==0){ next }
    s.o = organ.map[[dir]][1]
    r.o = organ.map[[dir]][2]

    # sender and receiver group of each pair
    pair.sender = rep(NA_character_, length(net.dir))
    pair.receiver = rep(NA_character_, length(net.dir))
    for (k in 1:length(net.dir)) {
      df = net.dir[[k]]
      if( is.null(dim(df)) || nrow(df)==0 ){ next }
      pair.sender[k] = as.character(df$Sender.group[1])
      pair.receiver[k] = as.character(df$Receiver.group[1])
    }

    receivers = unique(pair.receiver[!is.na(pair.receiver)])
    if(length(receivers)==0){ next }

    for (rg in receivers) {

      ks = which(pair.receiver == rg)
      if(length(ks)==0){ next }

      if(verbose){
        message("Direction '", dir, "', receiver group '", rg, "': ", length(ks),
                " sender group(s), ", n_boot, " shared replicates")
      }

      r.boot = boot_of(r.o, "RNA", rg)

      score.list = vector("list", length(ks))
      names(score.list) = pair.sender[ks]

      for (ii in 1:length(ks)) {

        k = ks[ii]
        df = net.dir[[k]]
        sg = pair.sender[k]

        s.boots = list(RNA = boot_of(s.o, "RNA", sg), scMeta = boot_of(s.o, "scMeta", sg),
                       LSdata = boot_of(s.o, "LSdata", sg))
        sp = .oc_score_pair(df = df, s.boots = s.boots, r.boot = r.boot, em.column = em.column,
                            K = K, N = N, n_boot = n_boot)

        df$LS.ecdf = sp$LS.obs
        df$LS.ecdf.sd = .oc_row_sd(sp$LSb)
        df$LS.source = sp$LS.src
        df$Receptor.ecdf = sp$R$obs
        df$Receptor.ecdf.sd = .oc_row_sd(sp$R$B)
        df[[paste0(em.column, ".ecdf")]] = sp$EM$obs
        df[[paste0(em.column, ".ecdf.sd")]] = .oc_row_sd(sp$EM$B)
        df$Target.ecdf = sp$TT$obs
        df$Target.ecdf.sd = .oc_row_sd(sp$TT$B)
        df$chatP.ecdf = sp$obs.score
        df$chatP.ecdf.mean = apply(sp$Sc, 1, function(z) if(all(is.na(z))) NA_real_ else mean(z))
        df$chatP.ecdf.sd = .oc_row_sd(sp$Sc)
        ci = apply(sp$Sc, 1, function(z) if(all(is.na(z))) c(NA_real_, NA_real_) else quantile(z, probs = q, names = FALSE))
        df$chatP.ecdf.CI.low = ci[1, ]
        df$chatP.ecdf.CI.high = ci[2, ]

        net.dir[[k]] = df
        score.list[[ii]] = sp$Sc
        n.pairs = n.pairs + 1
      }

      # rank of the senders (1 = the highest observed probability into this receiver group)
      paths.k = list()
      for (ii in 1:length(ks)) {
        paths.k[[ii]] = net.dir[[ks[ii]]]$Path
      }
      all.paths = unique(unlist(paths.k))
      obs.mat = matrix(NA_real_, nrow = length(all.paths), ncol = length(ks),
                       dimnames = list(all.paths, pair.sender[ks]))
      for (ii in 1:length(ks)) {
        obs.mat[paths.k[[ii]], ii] = net.dir[[ks[ii]]]$chatP.ecdf
      }
      rk = t(apply(-obs.mat, 1, function(z) rank(z, na.last = "keep", ties.method = "min")))
      if(length(ks)==1){
        rk = matrix(rk, ncol = 1, dimnames = dimnames(obs.mat))
      }
      for (ii in 1:length(ks)) {
        df = net.dir[[ks[ii]]]
        df$sender.rank = as.integer(rk[df$Path, ii])
        df$sender.best = !is.na(df$sender.rank) & df$sender.rank == 1L
        net.dir[[ks[ii]]] = df
      }

      # paired comparison of two senders (both are scored on the same draws of the receiver group)
      if( isTRUE(sender.comparison) && length(ks) > 1 ){
        for (a in 1:(length(ks) - 1)) {
          for (b in (a + 1):length(ks)) {

            pa = paths.k[[a]]
            pb = paths.k[[b]]
            shared.paths = intersect(pa, pb)
            if(length(shared.paths)==0){ next }

            ia = match(shared.paths, pa)
            ib = match(shared.paths, pb)
            Sa = score.list[[a]][ia, , drop = FALSE]
            Sb = score.list[[b]][ib, , drop = FALSE]

            usable = !( apply(Sa, 1, function(z) all(is.na(z))) | apply(Sb, 1, function(z) all(is.na(z))) )
            if(!any(usable)){ next }

            p.AgtB = (1 + rowSums(Sa <= Sb))/(n_boot + 1)
            p.BgtA = (1 + rowSums(Sb <= Sa))/(n_boot + 1)
            d = rowMeans(Sa - Sb)

            cmp = data.frame(dir = dir,
                             Receiver.group = rg,
                             Sender.A = pair.sender[ks[a]],
                             Sender.B = pair.sender[ks[b]],
                             Path = shared.paths,
                             chatP.A = net.dir[[ks[a]]]$chatP.ecdf[ia],
                             chatP.B = net.dir[[ks[b]]]$chatP.ecdf[ib],
                             diff.mean = d,
                             p.AgtB = p.AgtB,
                             p.BgtA = p.BgtA,
                             stringsAsFactors = FALSE)
            cmp.rows[[length(cmp.rows) + 1]] = cmp[usable, , drop = FALSE]
          }
        }
      }
    }

    spec.net[[dir]] = net.dir
  }

  if(length(cmp.rows) > 0){
    cmp.df = do.call(rbind, cmp.rows)
    rownames(cmp.df) = NULL
  }else{
    cmp.df = data.frame()
  }

  ##############################################################################
  # 4. keep the draws of each cell group, to recover the replicates of any pathway
  comp.store = as.list(cache)
  comp.store = comp.store[!unlist(lapply(comp.store, is.null))]

  if(verbose){
    sz = format(utils::object.size(comp.store), units = "MB")
    message("Done: ", n.pairs, " sender-receiver pair(s) bootstrapped from ",
            length(comp.store), " cell-group resample(s) of ", n_boot,
            " replicates each; they use ", sz, ".")
    if(nrow(cmp.df) > 0){
      message(format(nrow(cmp.df), big.mark = ",", scientific = FALSE),
              " paired sender-versus-sender comparisons are in ",
              "object@options$ecdf.bootstrap$sender.comparison.")
    }
    message("Use Export_specificity_replicates() for the raw n_sender x n_boot matrix of a pathway.")
  }

  object@options$ecdf.bootstrap = list(n_boot = n_boot,
                                       K = K,
                                       N = N,
                                       CI = CI,
                                       ecdf.type = ecdf.type,
                                       ties.method = ties.method,
                                       em.column = em.column,
                                       use.LSdata = use.LSdata,
                                       seed = seed,
                                       organs = object@organs[1:2],
                                       components = comp.store,
                                       sender.comparison = cmp.df,
                                       con.layer = con.layer,
                                       net = spec.net)

  return(object)
}


#' @title Bootstrap replicates of one pathway
#' @description
#' Get the bootstrap replicates of one pathway into one receiver group, for each sender group (cal_netchat_ecdf_bootstrap).
#'
#' @param object an OrganChat object after cal_netchat_ecdf_bootstrap.
#' @param path the pathway, as in the column 'Path' ("LS*R*SE*T").
#' @param receiver.group the receiver cell group.
#' @param dir the direction of comunication, "forward" by default. The input should be one of the following: 'forward', 'backward', 'self_organ1', or 'self_organ2'.
#' @param senders the sender groups to return, NULL by default (all of them).
#' @param single.condition the input is TRUE by default.
#'
#' @return a matrix with one row per sender group and n_boot columns; the observed scores are stored as attribute "observed".
#' @export
Export_specificity_replicates <- function(object,
                                          path,
                                          receiver.group,
                                          dir = "forward",
                                          senders = NULL,
                                          single.condition = TRUE) {

  object = .oc_se_compat(object)

  bs = object@options$ecdf.bootstrap
  if(is.null(bs)){
    stop("This object has not been through cal_netchat_ecdf_bootstrap() yet.")
  }
  return(.oc_bs_replicates(bs, path = path, receiver.group = receiver.group, dir = dir, senders = senders))
}

.oc_bs_replicates <- function(bs, path, receiver.group, dir = "forward", senders = NULL) {

  if( !dir %in% c("forward", "backward", "self_organ1", "self_organ2") ){
    stop("The input 'dir' should be 'forward', 'backward', 'self_organ1', or 'self_organ2'.")
  }

  net.dir = bs$net[[dir]]
  if(length(net.dir)==0){
    stop("There are no pathways stored for direction '", dir, "'.")
  }

  organ.map = list(forward = c(1, 2), backward = c(2, 1), self_organ1 = c(1, 1), self_organ2 = c(2, 2))
  s.o = organ.map[[dir]][1]
  r.o = organ.map[[dir]][2]
  em.column = bs$em.column
  n_boot = bs$n_boot

  r.boot = bs$components[[paste(r.o, "RNA", receiver.group, sep = "|")]]
  if(is.null(r.boot)){
    stop("No bootstrap replicates were stored for receiver group '", receiver.group,
         "' in this direction. Check the spelling against levels(object@idents.list[[...]]).")
  }

  # replicates of one gene in the receiver group
  pick <- function(g){
    h = match(g, names(r.boot$obs))
    if(is.na(h)){
      return(rep(NA_real_, n_boot))
    }
    return(r.boot$B[h, ])
  }

  out = list()
  observed = numeric(0)

  for (k in 1:length(net.dir)) {

    df = net.dir[[k]]
    if( is.null(dim(df)) || nrow(df)==0 ){ next }
    if(as.character(df$Receiver.group[1]) != receiver.group){ next }

    sg = as.character(df$Sender.group[1])
    if( !is.null(senders) && !sg %in% senders ){ next }

    i = match(path, df$Path)
    if(is.na(i)){ next }

    if(is.na(df$LS.source[i])){ next }
    s.boot = bs$components[[paste(s.o, df$LS.source[i], sg, sep = "|")]]
    if(is.null(s.boot)){ next }

    j = match(df$LS[i], names(s.boot$obs))
    if(is.na(j)){ next }

    lsb = s.boot$B[j, ]
    rb = pick(df$Receptor[i])
    eb = pick(df[[em.column]][i])
    tb = pick(df$Target[i])

    out[[sg]] = .oc_hill(lsb*rb, bs$K, bs$N) * .oc_hill(rb*eb, bs$K, bs$N) * .oc_hill(eb*tb, bs$K, bs$N)
    observed[sg] = df$chatP.ecdf[i]
  }

  if(length(out)==0){
    stop("Pathway '", path, "' was not found for receiver group '", receiver.group,
         "' in direction '", dir, "'.")
  }

  M = do.call(rbind, out)
  colnames(M) = paste0("boot", 1:ncol(M))
  attr(M, "observed") = observed[rownames(M)]
  return(M)
}


################################################################################
# pooling the senders of one pathway into one receiver group


# bootstrap scores of each sender pair into one receiver group: a list with one element per sender
# (sender, paths, index, S = [pathway x n_boot])
.oc_pair_score_matrix <- function(object, dir, receiver.group, con.layer) {

  bs = object@options$ecdf.bootstrap
  net.dir = bs$net[[dir]]
  if(length(net.dir)==0){
    return(list())
  }

  organ.map = list(forward = c(1, 2), backward = c(2, 1), self_organ1 = c(1, 1), self_organ2 = c(2, 2))
  s.o = organ.map[[dir]][1]
  r.o = organ.map[[dir]][2]

  r.boot = bs$components[[paste(r.o, "RNA", receiver.group, sep = "|")]]
  if(is.null(r.boot)){
    return(list())
  }

  B = bs$n_boot
  em.column = bs$em.column

  # replicates of the genes in the receiver group
  grab <- function(genes){
    M = matrix(NA_real_, nrow = length(genes), ncol = B)
    h = match(genes, names(r.boot$obs))
    ok = which(!is.na(h))
    if(length(ok) > 0){
      M[ok, ] = r.boot$B[h[ok], , drop = FALSE]
    }
    return(M)
  }

  out = list()
  for (k in 1:length(net.dir)) {

    df = net.dir[[k]]
    if( is.null(dim(df)) || nrow(df)==0 ){ next }
    if(as.character(df$Receiver.group[1]) != receiver.group){ next }
    if(!"LS.source" %in% colnames(df)){ next }

    sg = as.character(df$Sender.group[1])
    nr = nrow(df)

    # the LS of each pathway comes from its data source (LS.source)
    LSb = matrix(NA_real_, nrow = nr, ncol = B)
    for (src in c("RNA", "scMeta", "LSdata")) {
      sb = bs$components[[paste(s.o, src, sg, sep = "|")]]
      if( is.null(sb) || length(sb$obs)==0 ){ next }
      rows = which(!is.na(df$LS.source) & df$LS.source == src)
      if(length(rows)==0){ next }
      h = match(df$LS[rows], names(sb$obs))
      ok = !is.na(h)
      if(any(ok)){
        LSb[rows[ok], ] = sb$B[h[ok], , drop = FALSE]
      }
    }

    Rb = grab(df$Receptor)
    Eb = grab(df[[em.column]])
    Tb = grab(df$Target)
    S = .oc_hill(LSb*Rb, bs$K, bs$N) * .oc_hill(Rb*Eb, bs$K, bs$N) * .oc_hill(Eb*Tb, bs$K, bs$N)

    out[[length(out) + 1]] = list(sender = sg, paths = as.character(df$Path), index = k, S = S)
  }

  return(out)
}


# pool the replicates of all the senders (rows of M): the probability of each value is the share of
# the pooled values strictly smaller; p = (1 + #{probability <= 0.5}) / (n_boot + 1)
.oc_pool_probability <- function(M) {

  n = nrow(M)
  B = ncol(M)
  v = as.vector(M)

  if(all(is.na(v))){
    P = matrix(NA_real_, n, B, dimnames = dimnames(M))
    return(list(P = P, p = rep(NA_real_, n)))
  }

  # rank(ties.method = "min") - 1 is the number of values strictly smaller
  smaller = rank(v, ties.method = "min", na.last = "keep") - 1
  P = matrix(smaller/length(v), nrow = n, ncol = B, dimnames = dimnames(M))

  p = (1 + rowSums(P <= 0.5, na.rm = TRUE))/(B + 1)
  p[rowSums(!is.na(P))==0] = NA_real_
  names(p) = rownames(M)

  return(list(P = P, p = p))
}


#' @title Pooled bootstrap probabilities of one pathway into one receiver group
#' @description
#' The bootstrap replicates of all the senders of one pathway into one receiver group are pooled. The probability of a
#' replicate is the share of pooled values strictly smaller than it, and the p-value of a sender is
#' (1 + number of replicates with a probability <= 0.5)/(n_boot + 1).
#'
#' @param object an OrganChat object after cal_netchat_ecdf_bootstrap.
#' @param path the pathway, as in the column 'Path' ("LS*R*SE*T").
#' @param receiver.group the receiver cell group.
#' @param dir the direction of communication, "forward" by default. The input should be one of the following: 'forward', 'backward', 'self_organ1', or 'self_organ2'.
#' @param senders the sender groups to pool, NULL by default (all of them).
#' @param single.condition the input is TRUE by default.
#'
#' @return a matrix of probabilities (one row per sender, n_boot columns), with the attributes "p", "scores" and "pool.size".
#' @export
cal_boot_probability <- function(object,
                                 path,
                                 receiver.group,
                                 dir = "forward",
                                 senders = NULL,
                                 single.condition = TRUE) {

  object = .oc_se_compat(object)

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  if(is.null(object@options$ecdf.bootstrap)){
    stop("This object has not been through cal_netchat_ecdf_bootstrap() yet.")
  }
  if( !dir %in% c("forward", "backward", "self_organ1", "self_organ2") ){
    stop("The input 'dir' should be 'forward', 'backward', 'self_organ1', or 'self_organ2'.")
  }

  sc = .oc_pair_score_matrix(object, dir, receiver.group, con.layer)
  if(length(sc)==0){
    stop("No bootstrap results were found for receiver group '", receiver.group,
         "' in direction '", dir, "'.")
  }

  rows = list()
  for (s in sc) {
    if( !is.null(senders) && !s$sender %in% senders ){ next }
    i = match(path, s$paths)
    if(is.na(i)){ next }
    rows[[s$sender]] = s$S[i, ]
  }

  if(length(rows)==0){
    stop("Pathway '", path, "' was not found for receiver group '", receiver.group,
         "' in direction '", dir, "'.")
  }

  M = do.call(rbind, rows)
  colnames(M) = paste0("boot", 1:ncol(M))

  pr = .oc_pool_probability(M)
  P = pr$P
  attr(P, "p") = pr$p
  attr(P, "scores") = M
  attr(P, "pool.size") = length(M)
  return(P)
}

#' @title Pooled bootstrap probabilities and p-values of all the pathways
#' @description
#' cal_boot_probability is applied to each pathway and receiver group. The columns boot.prob (mean probability),
#' boot.p (p-value) and n.sender (number of pooled senders) are added to the pathway tables in object@options$ecdf.bootstrap$net,
#' and the table of all the rows is stored in object@options$ecdf.bootstrap$boot.p.
#'
#' @param object an OrganChat object after cal_netchat_ecdf_bootstrap.
#' @param single.condition the input is TRUE by default.
#' @param verbose whether to report the progress.
#'
#' @return an OrganChat object
#' @export
cal_netchat_boot_probability <- function(object,
                                         single.condition = TRUE,
                                         verbose = TRUE) {

  object = .oc_se_compat(object)

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  bs = object@options$ecdf.bootstrap
  if(is.null(bs)){
    stop("This object has not been through cal_netchat_ecdf_bootstrap() yet.")
  }

  rows = list()
  n.single = 0
  n.done = 0

  for (dir in c("forward", "backward", "self_organ1", "self_organ2")) {

    net.dir = bs$net[[dir]]
    if(length(net.dir)==0){ next }

    receivers = c()
    for (d in net.dir) {
      if( is.null(dim(d)) || nrow(d)==0 ){ next }
      receivers = c(receivers, as.character(d$Receiver.group[1]))
    }
    receivers = unique(receivers)
    if(length(receivers)==0){ next }

    for (rg in receivers) {

      sc = .oc_pair_score_matrix(object, dir, rg, con.layer)
      if(length(sc)==0){ next }

      senders = c()
      all.paths = c()
      for (j in 1:length(sc)) {
        senders[j] = sc[[j]]$sender
        all.paths = c(all.paths, sc[[j]]$paths)
      }
      all.paths = unique(all.paths)

      if(verbose){
        message("Direction '", dir, "', receiver group '", rg, "': pooling up to ",
                length(sc), " sender(s) x ", bs$n_boot, " replicates for ",
                length(all.paths), " pathway(s)")
      }

      # results of each sender (only the senders that have the pathway are pooled)
      prob.acc = list()
      p.acc = list()
      n.acc = list()
      for (j in 1:length(sc)) {
        prob.acc[[j]] = rep(NA_real_, length(sc[[j]]$paths))
        p.acc[[j]] = rep(NA_real_, length(sc[[j]]$paths))
        n.acc[[j]] = rep(NA_integer_, length(sc[[j]]$paths))
      }

      for (pth in all.paths) {

        idx = rep(NA_integer_, length(sc))
        for (j in 1:length(sc)) {
          idx[j] = match(pth, sc[[j]]$paths)
        }
        have = which(!is.na(idx))
        if(length(have)==0){ next }

        M.rows = list()
        for (jj in 1:length(have)) {
          M.rows[[jj]] = sc[[have[jj]]]$S[idx[have[jj]], ]
        }
        M = do.call(rbind, M.rows)
        rownames(M) = senders[have]

        pr = .oc_pool_probability(M)
        if(length(have)==1){ n.single = n.single + 1 }

        for (jj in 1:length(have)) {
          j = have[jj]
          prob.acc[[j]][idx[j]] = mean(pr$P[jj, ], na.rm = TRUE)
          p.acc[[j]][idx[j]] = pr$p[jj]
          n.acc[[j]][idx[j]] = length(have)
        }
        n.done = n.done + 1
      }

      for (j in 1:length(sc)) {

        k = sc[[j]]$index
        df = object@options$ecdf.bootstrap$net[[dir]][[k]]
        df$boot.prob = prob.acc[[j]]
        df$boot.p = p.acc[[j]]
        df$n.sender = n.acc[[j]]
        object@options$ecdf.bootstrap$net[[dir]][[k]] = df

        rows[[length(rows) + 1]] = data.frame(dir = dir,
                                              Sender.group = sc[[j]]$sender,
                                              Receiver.group = rg,
                                              Path = sc[[j]]$paths,
                                              chatP.ecdf = df$chatP.ecdf,
                                              boot.prob = prob.acc[[j]],
                                              boot.p = p.acc[[j]],
                                              n.sender = n.acc[[j]],
                                              stringsAsFactors = FALSE)
      }
    }
  }

  if(length(rows) > 0){
    tab = do.call(rbind, rows)
    rownames(tab) = NULL
  }else{
    tab = data.frame()
  }

  object@options$ecdf.bootstrap$boot.p = tab

  if(verbose){
    message("Done: ", format(n.done, big.mark = ",", scientific = FALSE),
            " pathway-by-receiver pool(s) ranked; ",
            format(nrow(tab), big.mark = ",", scientific = FALSE),
            " sender-receiver rows carry a p-value.")
    if(n.single > 0){
      message("Note: ", format(n.single, big.mark = ",", scientific = FALSE),
              " pool(s) contained a single sender, where the p-value is ~0.5 by construction ",
              "and carries no information. The 'n.sender' column marks them.")
    }
  }

  return(object)
}



#' @title Compare the sender organs of the same cell type into one receiver organ
#' @description
#' For several organ pairs with the same receiver organ (one OrganChat object per sender organ), the cell types shared
#' by all the sender organs are compared: the receiver is resampled once and shared by all the sender organs, and the
#' bootstrap scores of the same pathway from the same cell type of each sender organ are pooled (see cal_boot_probability).
#'
#' @param object.list a named list of two-organ, single-condition OrganChat objects (after filter_OCnet0), one per sender organ.
#' The receiver organ must be the same data in all of them.
#' @param receiver the name of the receiver organ.
#' @param n_boot the number of bootstrap replicates of each cell group, 1000 by default.
#' @param K half-saturation constant of the Hill function, the default value is 0.5.
#' @param N Hill coefficient, the default value is 2.
#' @param CI the confidence level of the bootstrap interval, 0.95 by default.
#' @param scMeta.list an optional list of single-cell metabolite matrices, named as object.list.
#' @param use.LSdata whether to use the cluster-level LS data when an LS has no cell-level data, TRUE by default.
#' @param em.column the column of the SE, "SE" by default.
#' @param ecdf.type the eCDF convention, "plain" by default (see ecdf_expr).
#' @param ties.method tie handling of the ranks, "average" by default (see argsort_expr).
#' @param single.condition the input is TRUE by default.
#' @param seed an integer seed, NULL by default.
#' @param verbose whether to report the progress.
#'
#' @return an OCmultisender object: a list with the results table, the sender and receiver organs, the shared cell types
#' and the bootstrap replicates.
#'
#' @importFrom forcats fct_drop
#' @importFrom stats sd quantile
#' @export
cal_multisender_bootstrap <- function(object.list,
                                      receiver,
                                      n_boot = 1000,
                                      K = 0.5,
                                      N = 2,
                                      CI = 0.95,
                                      scMeta.list = NULL,
                                      use.LSdata = TRUE,
                                      em.column = "SE",
                                      ecdf.type = "plain",
                                      ties.method = "average",
                                      single.condition = TRUE,
                                      seed = NULL,
                                      verbose = TRUE) {

  object.list = .oc_se_compat(object.list)
  if(identical(em.column, "TF")){ em.column = "SE" }

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  ##############################################################################
  # check the inputs and find the direction of each object
  if( !ecdf.type %in% c("plain", "midpoint", "plus.one") ){
    stop("The input 'ecdf.type' must be one of 'plain', 'midpoint' or 'plus.one'.")
  }
  if( !is.list(object.list) || length(object.list) < 2 ){
    stop("'object.list' must be a list of at least two OrganChat objects, one per sender organ.")
  }
  if( is.null(n_boot) || n_boot < 2 ){
    stop("The input 'n_boot' must be at least 2; 1000 is the default.")
  }
  for (x in object.list) {
    if( !isS4(x) || !all(c("organs", "data.list", "idents.list", "net", "net0", "LSdata") %in% methods::slotNames(x)) ){
      stop("Every element of 'object.list' must be an OrganChat object.")
    }
  }

  n.obj = length(object.list)
  s.idx = integer(n.obj)
  r.idx = integer(n.obj)
  dirs = character(n.obj)
  sender.organs = character(n.obj)

  for (k in 1:n.obj) {
    org = object.list[[k]]@organs
    if(length(org)!=2){
      stop("Object ", k, " has ", length(org), " organs; each object must pair one sender organ with the receiver.")
    }
    hit = which(org == receiver)
    if(length(hit)!=1){
      stop("Object ", k, " (organs: ", paste(org, collapse = ", "), ") does not contain the receiver organ '",
           receiver, "' exactly once.")
    }
    r.idx[k] = hit
    s.idx[k] = 3L - hit
    if(hit==2){
      dirs[k] = "forward"
    }else{
      dirs[k] = "backward"
    }
    sender.organs[k] = org[s.idx[k]]
  }

  labels = names(object.list)
  if( is.null(labels) || any(labels == "") ){
    labels = sender.organs
  }
  if(anyDuplicated(labels)){
    stop("The sender organ labels are not unique (", paste(labels, collapse = ", "), "). ",
         "Name the list, e.g. list(A = OC_AR, B = OC_BR), to tell them apart.")
  }
  names(object.list) = labels

  for (k in 1:n.obj) {
    nd = object.list[[k]]@net[[con.layer]][[dirs[k]]]
    if(length(nd)==0){
      stop("Object '", labels[k], "' has no pathways for direction '", dirs[k],
           "'. Run filter_OCnet0() on it first.")
    }
    if(!em.column %in% colnames(object.list[[k]]@net0)){
      stop("The column '", em.column, "' was not found in the net0 of object '", labels[k], "'.")
    }
  }

  if(!is.null(scMeta.list)){
    unknown = setdiff(names(scMeta.list), labels)
    if(length(unknown) > 0){
      stop("These names in 'scMeta.list' are not sender organ labels: ", paste(unknown, collapse = ", "))
    }
  }

  ##############################################################################
  # the receiver must be the same data in all the objects
  ref.data = object.list[[1]]@data.list[[r.idx[1]]]
  ref.id = object.list[[1]]@idents.list[[r.idx[1]]]

  for (k in 2:n.obj) {
    d = object.list[[k]]@data.list[[r.idx[k]]]
    id = object.list[[k]]@idents.list[[r.idx[k]]]
    same.data = identical(dim(d), dim(ref.data)) && identical(dimnames(d), dimnames(ref.data)) && identical(d, ref.data)
    same.id = identical(names(id), names(ref.id)) && identical(as.character(id), as.character(ref.id))
    if( !same.data || !same.id ){
      if(!same.data){ what = "expression matrix" }else{ what = "cluster labels" }
      stop("The receiver organ '", receiver, "' is not the same data in object '", labels[k],
           "' as in object '", labels[1], "' (", what,
           " differ). Every object must be built from the same receiver cells, so that the receiver ",
           "can be resampled once and shared across sender organs.")
    }
  }

  ##############################################################################
  # the cell types shared by all the sender organs
  type.sets = list()
  for (k in 1:n.obj) {
    type.sets[[labels[k]]] = levels(fct_drop(factor(object.list[[k]]@idents.list[[s.idx[k]]])))
  }
  shared.types = type.sets[[1]]
  for (k in 2:n.obj) {
    shared.types = intersect(shared.types, type.sets[[k]])
  }
  dropped.types = list()
  for (k in 1:n.obj) {
    dropped.types[[labels[k]]] = setdiff(type.sets[[k]], shared.types)
  }

  if(length(shared.types)==0){
    type.text = c()
    for (k in 1:n.obj) {
      type.text[k] = paste(type.sets[[k]], collapse = ", ")
    }
    stop("The sender organs share no cell type. Cell types per organ:\n",
         paste0("  ", labels, ": ", type.text, collapse = "\n"))
  }
  if(verbose){
    message("Shared sender cell types (", length(shared.types), "): ", paste(shared.types, collapse = ", "))
    for (k in 1:n.obj) {
      if(length(dropped.types[[k]]) > 0){
        message("  skipped in '", labels[k], "' (not in every sender organ): ",
                paste(dropped.types[[k]], collapse = ", "))
      }
    }
  }

  LS.all = c()
  for (k in 1:n.obj) {
    LS.all = c(LS.all, object.list[[k]]@net0$LS)
  }
  LS.all = unique(LS.all)

  # only the components of the pathways in object@net are resampled
  DG.net = c()
  LS.net = vector("list", n.obj)
  for (k in 1:n.obj) {
    LS.k = c()
    R.k = c()
    SE.k = c()
    T.k = c()
    for (d in object.list[[k]]@net[[con.layer]][[dirs[k]]]) {
      if( is.null(dim(d)) || nrow(d)==0 ){ next }
      LS.k = c(LS.k, d$LS)
      R.k = c(R.k, d$Receptor)
      SE.k = c(SE.k, d[[em.column]])
      T.k = c(T.k, d$Target)
    }
    if(length(LS.k) > 0){
      LS.net[[k]] = unique(LS.k)
    }
    DG.net = c(DG.net, R.k, SE.k, T.k)
  }
  DG.net = unique(DG.net)

  ##############################################################################
  # resample the receiver once, and each shared cell type of each sender organ once
  if(verbose){ message("Receiver '", receiver, "': eCDF of the expression matrix") }
  ec.R = ecdf_expr(data = ref.data, ties.method = ties.method, type = ecdf.type, verbose = verbose)
  r.idents = fct_drop(factor(ref.id))
  r.groups = levels(r.idents)
  r.cache = list()

  s.cache = vector("list", n.obj)
  names(s.cache) = labels
  for (k in 1:n.obj) {

    if(is.null(scMeta.list)){
      scMeta = NULL
    }else{
      scMeta = scMeta.list[[labels[k]]]
    }
    srcs = .oc_ls_ecdfs(object = object.list[[k]], o = s.idx[k], con.layer = con.layer,
                        LS.all = LS.all, scMeta = scMeta,
                        use.LSdata = use.LSdata, ties.method = ties.method,
                        ecdf.type = ecdf.type, verbose = verbose,
                        label = paste0("Sender organ '", labels[k], "' (", k, "/", n.obj, ")"))

    s.idents = fct_drop(factor(object.list[[k]]@idents.list[[s.idx[k]]]))
    s.cache[[k]] = list()

    for (gi in 1:length(shared.types)) {
      g = shared.types[gi]
      # the seed depends on the organ and the cell type only
      if(is.null(seed)){
        g.seed = NULL
      }else{
        g.seed = as.integer(seed + 1000L*k + gi)
      }
      boots = list(RNA = NULL, scMeta = NULL, LSdata = NULL)
      for (src in c("RNA", "scMeta", "LSdata")) {
        if(!is.null(srcs[[src]])){
          boots[[src]] = .oc_boot_group(ec = srcs[[src]], idents = s.idents, group = g,
                                        components = LS.net[[k]], n_boot = n_boot, seed = g.seed)
        }
      }
      s.cache[[k]][[g]] = boots
    }
  }

  ##############################################################################
  # for each receiver cell type and shared sender cell type: score each sender organ on the same
  # draws of the receiver, then pool the sender organs of each pathway
  q = c((1-CI)/2, 1-(1-CI)/2)
  rows = list()
  n.single = 0
  n.pools = 0

  for (rg in r.groups) {

    for (sg in shared.types) {

      # the pathways of each sender organ
      per.organ = list()
      for (k in 1:n.obj) {
        df = NULL
        for (d in object.list[[k]]@net[[con.layer]][[dirs[k]]]) {
          if( !is.null(dim(d)) && nrow(d) > 0 &&
              as.character(d$Sender.group[1]) == sg && as.character(d$Receiver.group[1]) == rg ){
            df = d
            break
          }
        }
        if(is.null(df)){ next }
        if(is.null(r.cache[[rg]])){
          if(is.null(seed)){
            r.seed = NULL
          }else{
            r.seed = as.integer(seed + 100000L + match(rg, r.groups))
          }
          r.cache[[rg]] = .oc_boot_group(ec = ec.R, idents = r.idents, group = rg, components = DG.net,
                                         n_boot = n_boot, seed = r.seed)
        }
        sp = .oc_score_pair(df = df, s.boots = s.cache[[k]][[sg]], r.boot = r.cache[[rg]],
                            em.column = em.column, K = K, N = N, n_boot = n_boot)
        per.organ[[labels[k]]] = list(df = df, sp = sp)
      }
      if(length(per.organ)==0){ next }

      if(verbose){
        message("Receiver '", rg, "' <- '", sg, "' from ", length(per.organ), " sender organ(s): ",
                paste(names(per.organ), collapse = ", "))
      }

      all.paths = c()
      for (x in per.organ) {
        all.paths = c(all.paths, as.character(x$df$Path))
      }
      all.paths = unique(all.paths)

      for (pth in all.paths) {

        # the sender organs that have this pathway
        have = c()
        for (lb in names(per.organ)) {
          if(pth %in% per.organ[[lb]]$df$Path){
            have = c(have, lb)
          }
        }
        idx = c()
        obs = c()
        M.rows = list()
        for (lb in have) {
          idx[lb] = match(pth, per.organ[[lb]]$df$Path)
          obs[lb] = per.organ[[lb]]$sp$obs.score[idx[lb]]
          M.rows[[lb]] = per.organ[[lb]]$sp$Sc[idx[lb], ]
        }
        M = do.call(rbind, M.rows)
        rownames(M) = have

        pr = .oc_pool_probability(M)
        rk = rank(-obs, na.last = "keep", ties.method = "min")

        n.pools = n.pools + 1
        if(length(have)==1){ n.single = n.single + 1 }

        for (j in 1:length(have)) {

          lb = have[j]
          i = idx[lb]
          d = per.organ[[lb]]$df
          sp = per.organ[[lb]]$sp
          Sc = sp$Sc[i, , drop = FALSE]

          if(all(is.na(Sc))){
            ci = c(NA_real_, NA_real_)
            Sc.mean = NA_real_
          }else{
            ci = quantile(Sc, probs = q, names = FALSE)
            Sc.mean = mean(Sc)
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
                                                EM = d[[em.column]][i],
                                                Target = d$Target[i],
                                                Sender.group = sg,
                                                Receiver.group = rg,
                                                Sender.organ = lb,
                                                LS.source = sp$LS.src[i],
                                                LS.ecdf = sp$LS.obs[i],
                                                LS.ecdf.sd = .oc_row_sd(sp$LSb[i, , drop = FALSE]),
                                                chatP.ecdf = obs[[lb]],
                                                chatP.ecdf.mean = Sc.mean,
                                                chatP.ecdf.sd = .oc_row_sd(Sc),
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
    colnames(results)[colnames(results) == "EM"] = em.column
    results$organ.best = !is.na(results$organ.rank) & results$organ.rank == 1L
    rownames(results) = NULL
  }

  if(verbose){
    message("Done: ", format(n.pools, big.mark = ",", scientific = FALSE),
            " pathway x sender-type x receiver-type pool(s); ",
            format(nrow(results), big.mark = ",", scientific = FALSE), " rows.")
    if(n.single > 0){
      message("Note: ", n.single, " pool(s) contained a single sender organ (the others were removed by ",
              "filter_OCnet0()); their p-value is ~0.5 by construction. 'n.organ' marks them.")
    }
  }

  out = list(results = results,
             receiver = receiver,
             senders = labels,
             sender.organs = sender.organs,
             directions = dirs,
             shared.types = shared.types,
             dropped.types = dropped.types,
             components = list(receiver = r.cache, senders = s.cache),
             params = list(n_boot = n_boot, K = K, N = N, CI = CI, em.column = em.column,
                           ecdf.type = ecdf.type, ties.method = ties.method,
                           use.LSdata = use.LSdata, seed = seed, single.condition = single.condition))
  class(out) = "OCmultisender"
  return(out)
}


#' @title Print an OCmultisender object
#'
#' @param x an OCmultisender object
#' @param ... not used
#'
#' @return x, invisibly
#' @exportS3Method base::print
print.OCmultisender <- function(x, ...) {
  cat("An OCmultisender: sender organs ", paste(x$senders, collapse = ", "),
      "  ->  receiver organ ", x$receiver, "\n", sep = "")
  cat("  shared sender cell types :", paste(x$shared.types, collapse = ", "), "\n")
  dr = c()
  for (lb in names(x$dropped.types)) {
    if(length(x$dropped.types[[lb]]) > 0){
      dr = c(dr, paste0(lb, ": ", paste(x$dropped.types[[lb]], collapse = "/")))
    }
  }
  if(length(dr) > 0){
    cat("  skipped (not shared)     :", paste(dr, collapse = "; "), "\n")
  }
  cat("  n_boot                   : ", x$params$n_boot, " (K = ", x$params$K, ", N = ", x$params$N, ")\n", sep = "")
  r = x$results
  if(nrow(r) > 0){
    pools = unique(r[, c("Path", "Sender.group", "Receiver.group")])
    cat("  pools                    :", nrow(pools), "pathway x sender-type x receiver-type\n")
    cat("  rows                     :", nrow(r), "\n")
    cat("  pools with one organ     :", sum(!duplicated(r[r$n.organ == 1, c("Path", "Sender.group", "Receiver.group")])), "\n")
  }
  invisible(x)
}

# bootstrap scores of one pathway from one sender cell type, for each sender organ
.oc_multisender_matrix <- function(x, path, sender.group, receiver.group, organs = NULL) {

  if(!inherits(x, "OCmultisender")){
    stop("'x' must be the output of cal_multisender_bootstrap().")
  }
  r = x$results
  sel = r[r$Path == path & r$Sender.group == sender.group & r$Receiver.group == receiver.group, ]
  if(!is.null(organs)){
    sel = sel[sel$Sender.organ %in% organs, ]
  }
  if(nrow(sel)==0){
    stop("No result for pathway '", path, "', sender cell type '", sender.group,
         "' and receiver cell type '", receiver.group, "'.")
  }

  r.boot = x$components$receiver[[receiver.group]]
  if(is.null(r.boot)){
    stop("No receiver resamples stored for '", receiver.group, "'.")
  }
  p = x$params
  em = p$em.column

  # replicates of one component (NA if it is not there)
  pick <- function(boot, g){
    h = NA
    if(!is.null(boot)){ h = match(g, names(boot$obs)) }
    if(is.na(h)){
      return(rep(NA_real_, p$n_boot))
    }
    return(boot$B[h, ])
  }

  out = list()
  for (j in 1:nrow(sel)) {
    lb = sel$Sender.organ[j]
    sb = NULL
    if(!is.na(sel$LS.source[j])){
      sb = x$components$senders[[lb]][[sender.group]][[sel$LS.source[j]]]
    }
    lsb = pick(sb, sel$LS[j])
    rb = pick(r.boot, sel$Receptor[j])
    eb = pick(r.boot, sel[[em]][j])
    tb = pick(r.boot, sel$Target[j])
    out[[lb]] = .oc_hill(lsb*rb, p$K, p$N) * .oc_hill(rb*eb, p$K, p$N) * .oc_hill(eb*tb, p$K, p$N)
  }

  M = do.call(rbind, out)
  if(is.null(dim(M))){
    M = matrix(M, nrow = 1, dimnames = list(names(out), NULL))
  }
  colnames(M) = paste0("boot", 1:ncol(M))
  observed = sel$chatP.ecdf
  names(observed) = sel$Sender.organ
  attr(M, "observed") = observed[rownames(M)]
  return(M)
}


#' @title Bootstrap replicates of one multi-sender pool
#'
#' @param x the output of cal_multisender_bootstrap.
#' @param path the pathway, as in the column 'Path'.
#' @param sender.group the shared sender cell type.
#' @param receiver.group the receiver cell type.
#' @param organs the sender organs to return, NULL by default (all of them).
#'
#' @return a matrix with one row per sender organ and n_boot columns; the observed scores are stored as attribute "observed".
#' @export
Export_multisender_replicates <- function(x, path, sender.group, receiver.group, organs = NULL) {
  x = .oc_se_compat(x)
  return(.oc_multisender_matrix(x, path, sender.group, receiver.group, organs))
}


#' @title Pooled probabilities and p-values of one multi-sender pool
#'
#' @param x the output of cal_multisender_bootstrap.
#' @param path the pathway, as in the column 'Path'.
#' @param sender.group the shared sender cell type.
#' @param receiver.group the receiver cell type.
#' @param organs the sender organs to pool, NULL by default (all of them).
#'
#' @return a matrix of probabilities (one row per sender organ), with the attributes "p", "scores", "observed" and "pool.size".
#' @export
cal_multisender_probability <- function(x, path, sender.group, receiver.group, organs = NULL) {
  x = .oc_se_compat(x)
  M = .oc_multisender_matrix(x, path, sender.group, receiver.group, organs)
  obs = attr(M, "observed")
  attr(M, "observed") = NULL
  pr = .oc_pool_probability(M)
  P = pr$P
  attr(P, "p") = pr$p
  attr(P, "scores") = M
  attr(P, "observed") = obs
  attr(P, "pool.size") = length(M)
  return(P)
}


################################################################################
# cell-type and organ specificity

.oc_spec_dirs <- c("forward", "backward", "self_organ1", "self_organ2")
.oc_spec_organ.map <- list(forward = c(1, 2), backward = c(2, 1), self_organ1 = c(1, 1), self_organ2 = c(2, 2))
.oc_spec_levels <- c("exclusive", "dominant (adj. p)", "dominant (raw p)", "not specific")

# call of a pool: "exclusive" (one sender), "dominant (adj. p)" / "dominant (raw p)" / "not specific" for the
# sender ranked first, "" for the other senders
.oc_spec_call <- function(n, rank, p, padj, alpha) {
  return(ifelse(n == 1, "exclusive",
                ifelse(is.na(rank) | rank != 1, "",
                       ifelse(!is.na(padj) & padj <= alpha, "dominant (adj. p)",
                              ifelse(!is.na(p) & p <= alpha, "dominant (raw p)", "not specific")))))
}


#' @title Keep the pathways whose sender cell type produces the LS
#' @description
#' The pathways whose LS level in the sender cell type (object@LSdata) is not higher than ls.tol are removed.
#'
#' @param object an OrganChat object after filter_OCnet0.
#' @param ls.tol the lowest LS level kept, 1e-6 by default.
#' @param dirs the directions to keep and filter (all four by default); the other directions are emptied.
#' @param single.condition the input is TRUE by default.
#'
#' @return an OrganChat object; the numbers of removed rows are stored in object@options$sender.LS.filter.
#' @export
filter_sender_LS <- function(object, ls.tol = 1e-6, dirs = .oc_spec_dirs, single.condition = TRUE) {

  object = .oc_se_compat(object)

  if(!all(dirs %in% .oc_spec_dirs)){
    stop("The input 'dirs' should be among 'forward', 'backward', 'self_organ1' and 'self_organ2'.")
  }

  # "FALSE" is designed mainly for the CAOC
  if(isTRUE(single.condition)){
    con.layer = 1
  }else{
    con.layer = 2
  }

  summ = list()
  for (dir in .oc_spec_dirs) {

    if(!dir %in% dirs){
      object@net[[con.layer]][[dir]] = list()
      next
    }
    nd = object@net[[con.layer]][[dir]]
    if(length(nd)==0){ next }

    s.organ = object@organs[.oc_spec_organ.map[[dir]][1]]
    L = object@LSdata[[con.layer]][[s.organ]]
    before = 0L
    gene0 = 0L
    met0 = 0L

    for (k in 1:length(nd)) {
      d = nd[[k]]
      if( is.null(dim(d)) || nrow(d)==0 ){ next }

      # LS level of each pathway in its sender group (LSdata can have non-numeric columns, e.g. "Type")
      g = as.character(d$Sender.group)
      lv = rep(NA_real_, nrow(d))
      if(!is.null(L)){
        for (gg in intersect(unique(g), colnames(L))) {
          sel = which(g == gg)
          lv[sel] = suppressWarnings(as.numeric(L[[gg]][match(d$LS[sel], rownames(L))]))
        }
      }
      keep = !is.na(lv) & lv > ls.tol

      if("category" %in% colnames(d)){
        cat.d = d$category
      }else{
        cat.d = rep(NA_character_, nrow(d))
      }
      before = before + nrow(d)
      met0 = met0 + sum(!keep & cat.d %in% "metabolite")
      gene0 = gene0 + sum(!keep & !cat.d %in% "metabolite")
      nd[[k]] = d[keep, , drop = FALSE]
    }

    object@net[[con.layer]][[dir]] = nd
    summ[[dir]] = data.frame(dir = dir, sender.organ = s.organ, rows.before = before,
                             removed.gene.LS = gene0, removed.metabolite.LS = met0,
                             kept = before - gene0 - met0, stringsAsFactors = FALSE)
  }

  if(length(summ) > 0){
    tab = do.call(rbind, summ)
  }else{
    tab = data.frame()
  }
  rownames(tab) = NULL
  object@options$sender.LS.filter = list(ls.tol = ls.tol, dirs = dirs, summary = tab)

  return(object)
}

# a column of d, or NA if d does not have it
.oc_col_or_na <- function(d, nm) {
  if(nm %in% colnames(d)){
    return(d[[nm]])
  }
  return(rep(NA, nrow(d)))
}

# one table of all the pathways in the result of cal_netchat_ecdf_bootstrap (and cal_netchat_boot_probability)
.oc_spec_table <- function(bs, organs, em.column = "SE") {

  out = list()
  for (dir in names(bs$net)) {
    for (d in bs$net[[dir]]) {
      if( is.null(dim(d)) || nrow(d)==0 ){ next }
      om = .oc_spec_organ.map[[dir]]
      LS_name = .oc_col_or_na(d, "LS_name")
      out[[length(out) + 1]] = data.frame(dir = dir,
                                          sender.organ = organs[om[1]],
                                          receiver.organ = organs[om[2]],
                                          Sender.group = as.character(d$Sender.group),
                                          Receiver.group = as.character(d$Receiver.group),
                                          Path = d$Path,
                                          LS = d$LS,
                                          LS_name = ifelse(is.na(LS_name), d$LS, LS_name),
                                          category = .oc_col_or_na(d, "category"),
                                          Receptor = d$Receptor,
                                          SE = d[[em.column]],
                                          Target = d$Target,
                                          LS.source = .oc_col_or_na(d, "LS.source"),
                                          LS.ecdf = .oc_col_or_na(d, "LS.ecdf"),
                                          LS.ecdf.sd = .oc_col_or_na(d, "LS.ecdf.sd"),
                                          chatP.ecdf = .oc_col_or_na(d, "chatP.ecdf"),
                                          chatP.ecdf.mean = .oc_col_or_na(d, "chatP.ecdf.mean"),
                                          chatP.ecdf.sd = .oc_col_or_na(d, "chatP.ecdf.sd"),
                                          chatP.ecdf.CI.low = .oc_col_or_na(d, "chatP.ecdf.CI.low"),
                                          chatP.ecdf.CI.high = .oc_col_or_na(d, "chatP.ecdf.CI.high"),
                                          boot.prob = .oc_col_or_na(d, "boot.prob"),
                                          boot.p = .oc_col_or_na(d, "boot.p"),
                                          n.sender = .oc_col_or_na(d, "n.sender"),
                                          sender.rank = .oc_col_or_na(d, "sender.rank"),
                                          stringsAsFactors = FALSE)
    }
  }
  if(length(out)==0){
    return(data.frame())
  }
  res = do.call(rbind, out)
  rownames(res) = NULL
  return(res)
}

# the result of cal_netchat_ecdf_bootstrap, built from the replicates kept by cal_netchat_bootstrap
# (the same draws, no new resampling)
.oc_bs_from_pvalue <- function(net.layer, pv, organs) {

  reps = pv$replicates
  comp = list()
  for (nm in names(reps)) {
    if(startsWith(nm, "boot|")){
      comp[[sub("^boot\\|", "", nm)]] = list(obs = reps[[nm]]$obs, B = reps[[nm]]$B)
    }
  }

  spec.net = list()
  for (dir in .oc_spec_dirs) {

    nd = net.layer[[dir]]
    if(length(nd)==0){
      spec.net[[dir]] = list()
      next
    }

    # receiver group of each pair
    rgs = rep(NA_character_, length(nd))
    for (k in 1:length(nd)) {
      if( !is.null(dim(nd[[k]])) && nrow(nd[[k]]) > 0 ){
        rgs[k] = as.character(nd[[k]]$Receiver.group[1])
      }
    }

    for (rg in unique(rgs[!is.na(rgs)])) {
      ks = which(rgs == rg)
      all.paths = c()
      for (k in ks) {
        all.paths = c(all.paths, nd[[k]]$Path)
      }
      all.paths = unique(all.paths)
      obs = matrix(NA_real_, nrow = length(all.paths), ncol = length(ks), dimnames = list(all.paths, NULL))
      for (ii in 1:length(ks)) {
        obs[nd[[ks[ii]]]$Path, ii] = nd[[ks[ii]]]$chatP.ecdf
      }
      # rank 1 = the sender with the highest observed probability into this receiver group
      rk = t(apply(-obs, 1, function(z) rank(z, na.last = "keep", ties.method = "min")))
      if(length(ks)==1){
        rk = matrix(rk, ncol = 1, dimnames = dimnames(obs))
      }
      for (ii in 1:length(ks)) {
        d = nd[[ks[ii]]]
        d$sender.rank = as.integer(rk[d$Path, ii])
        d$sender.best = !is.na(d$sender.rank) & d$sender.rank == 1L
        nd[[ks[ii]]] = d
      }
    }
    spec.net[[dir]] = nd
  }

  return(list(n_boot = pv$n_boot, K = pv$K, N = pv$N, CI = pv$CI, ecdf.type = pv$ecdf.type,
              ties.method = pv$ties.method, em.column = pv$em.column, use.LSdata = pv$use.LSdata, seed = pv$seed,
              organs = organs, components = comp, sender.comparison = data.frame(), con.layer = 1,
              net = spec.net, source = "cal_netchat_bootstrap"))
}

#' @title Cell-type-specific pathways of one organ pair
#' @description
#' For each pathway into each receiver cell type, the sender cell types are compared on the same bootstrap draws
#' (cal_netchat_ecdf_bootstrap and cal_netchat_boot_probability), after removing the pathways whose sender does not
#' produce the LS (filter_sender_LS). Each pool (pathway, receiver group) is called "exclusive" (one sender),
#' "dominant (adj. p)", "dominant (raw p)" or "not specific" for the sender ranked first.
#'
#' @param object a single-condition OrganChat object after filter_OCnet0 (or cal_netchat_bootstrap).
#' @param n_boot the number of bootstrap replicates of each cell group, 1000 by default.
#' @param K half-saturation constant of the Hill function, the default value is 0.5.
#' @param N Hill coefficient, the default value is 2.
#' @param alpha the significance level of the calls, 0.05 by default.
#' @param p.adjust.method the method of p-value adjustment, "BH" by default.
#' @param ls.tol the lowest LS level of the sender kept, 1e-6 by default (see filter_sender_LS). NULL: no filtering.
#' @param dirs the directions to analyze, all four by default.
#' @param CI the confidence level of the bootstrap interval, 0.95 by default.
#' @param scMeta.list an optional list of single-cell metabolite matrices, named by the organs.
#' @param use.LSdata whether to use the cluster-level LS data when an LS has no cell-level data, TRUE by default.
#' @param seed an integer seed, NULL by default.
#' @param reuse.replicates whether to reuse the replicates kept by cal_netchat_bootstrap (if any), TRUE by default.
#' @param verbose whether to report the progress.
#'
#' @return an OrganChat object; the results are stored in object@options$celltype.specificity.
#' @export
OC_celltype_specificity <- function(object, n_boot = 1000, K = 0.5, N = 2, alpha = 0.05,
                                    p.adjust.method = "BH", ls.tol = 1e-6, dirs = .oc_spec_dirs,
                                    CI = 0.95, scMeta.list = NULL, use.LSdata = TRUE, seed = NULL,
                                    reuse.replicates = TRUE, verbose = TRUE) {

  object = .oc_se_compat(object)

  if(!all(dirs %in% .oc_spec_dirs)){
    stop("The input 'dirs' should be among 'forward', 'backward', 'self_organ1' and 'self_organ2'.")
  }

  # remove the pathways whose sender does not produce the LS
  x = object
  if(!is.null(ls.tol)){
    x = filter_sender_LS(x, ls.tol = ls.tol, dirs = dirs)
    filt = x@options$sender.LS.filter$summary
  }else{
    for (dir in setdiff(.oc_spec_dirs, dirs)) {
      x@net[[1]][[dir]] = list()
    }
    filt = NULL
  }

  # bootstrap: reuse the replicates of cal_netchat_bootstrap, or resample
  pv = object@options$ecdf.pvalue
  reuse = isTRUE(reuse.replicates) && !is.null(pv) && !is.null(pv$replicates)
  if(reuse){
    if(verbose){
      message("Reusing the ", pv$n_boot, " bootstrap replicates kept by cal_netchat_bootstrap() ",
              "(no new resampling; K = ", pv$K, ", N = ", pv$N, ")")
    }
    x@options$ecdf.bootstrap = .oc_bs_from_pvalue(x@net[[1]], pv, object@organs[1:2])
    n_boot = pv$n_boot
    K = pv$K
    N = pv$N
    CI = pv$CI
    use.LSdata = pv$use.LSdata
    seed = pv$seed
    replicates = "reused from cal_netchat_bootstrap()"
  }else{
    if( isTRUE(reuse.replicates) && verbose ){
      message("No kept bootstrap replicates (cal_netchat_bootstrap(keep.replicates = TRUE) keeps them): resampling.")
    }
    if(verbose){ message("Bootstrap (", n_boot, " replicates per cell group)") }
    x = cal_netchat_ecdf_bootstrap(x, n_boot = n_boot, K = K, N = N, CI = CI, scMeta.list = scMeta.list,
                                   use.LSdata = use.LSdata, sender.comparison = FALSE, seed = seed,
                                   verbose = FALSE)
    replicates = "resampled"
  }

  # pool the senders and test
  if(verbose){ message("Pooling and testing") }
  x = cal_netchat_boot_probability(x, verbose = FALSE)

  tab = .oc_spec_table(x@options$ecdf.bootstrap, object@organs[1:2])
  if(nrow(tab)==0){
    stop("No pathway left to test.")
  }
  tab$boot.p.adj = stats::p.adjust(tab$boot.p, method = p.adjust.method)
  tab$pool = paste(tab$dir, tab$Path, tab$Receiver.group, sep = " | ")
  tab$axis = paste(tab$LS_name, tab$Receptor, tab$SE, sep = " > ")
  tab$call = .oc_spec_call(tab$n.sender, tab$sender.rank, tab$boot.p, tab$boot.p.adj, alpha)

  # one row per pool (the sender ranked first)
  pools = tab[tab$call != "", , drop = FALSE]
  pools = pools[!duplicated(pools$pool), , drop = FALSE]
  pools$call = factor(pools$call, levels = .oc_spec_levels)

  # number of pools of each call, per direction
  summ = as.data.frame.matrix(table(pools$dir, pools$call))
  n.types = integer(0)
  for (d in rownames(summ)) {
    n.types = c(n.types, length(unique(tab$Sender.group[tab$dir == d])))
  }
  summ = data.frame(dir = rownames(summ),
                    sender.organ = tab$sender.organ[match(rownames(summ), tab$dir)],
                    receiver.organ = tab$receiver.organ[match(rownames(summ), tab$dir)],
                    sender.types = n.types,
                    pools = rowSums(summ),
                    summ,
                    min.p = as.vector(tapply(tab$boot.p, tab$dir, min, na.rm = TRUE)[rownames(summ)]),
                    check.names = FALSE, stringsAsFactors = FALSE)
  rownames(summ) = NULL
  pools$call = as.character(pools$call)
  rownames(pools) = NULL

  if(verbose){
    message("Done: ", nrow(pools), " pools; ", sum(pools$call == "exclusive"), " exclusive, ",
            sum(pools$call == "dominant (adj. p)"), " dominant (adj. p), ",
            sum(pools$call == "dominant (raw p)"), " dominant (raw p).")
  }

  object@options$ecdf.bootstrap = x@options$ecdf.bootstrap
  object@options$celltype.specificity = list(table = tab, pools = pools, summary = summ, filter = filt,
                                             settings = list(n_boot = n_boot, K = K, N = N, alpha = alpha,
                                                             p.adjust.method = p.adjust.method,
                                                             ls.tol = ls.tol, dirs = dirs, CI = CI,
                                                             use.LSdata = use.LSdata, seed = seed,
                                                             organs = object@organs[1:2],
                                                             replicates = replicates))
  return(object)
}


#' @title Organ-specific pathways: the same cell type in several sender organs
#' @description
#' The pathways whose sender does not produce the LS are removed (filter_sender_LS), the sender organs are compared
#' with cal_multisender_bootstrap, and each pool (pathway, shared sender cell type, receiver cell type) is called
#' "exclusive", "dominant (adj. p)", "dominant (raw p)" or "not specific" for the sender organ ranked first.
#'
#' @param object.list a named list of single-condition OrganChat objects after filter_OCnet0, one per sender organ.
#' @param receiver the receiver organ.
#' @param n_boot the number of bootstrap replicates of each cell group, 1000 by default.
#' @param K half-saturation constant of the Hill function, the default value is 0.5.
#' @param N Hill coefficient, the default value is 2.
#' @param alpha the significance level of the calls, 0.05 by default.
#' @param p.adjust.method the method of p-value adjustment, "BH" by default.
#' @param ls.tol the lowest LS level of the sender kept, 1e-6 by default. NULL: no filtering.
#' @param CI the confidence level of the bootstrap interval, 0.95 by default.
#' @param scMeta.list an optional list of single-cell metabolite matrices, named as object.list.
#' @param use.LSdata whether to use the cluster-level LS data when an LS has no cell-level data, TRUE by default.
#' @param em.column the column of the SE, "SE" by default.
#' @param seed an integer seed, NULL by default.
#' @param verbose whether to report the progress.
#'
#' @return the OCmultisender object of cal_multisender_bootstrap, with the pools, the summary and the calls.
#' @export
OC_organ_specificity <- function(object.list, receiver, n_boot = 1000, K = 0.5, N = 2, alpha = 0.05,
                                 p.adjust.method = "BH", ls.tol = 1e-6, CI = 0.95, scMeta.list = NULL,
                                 use.LSdata = TRUE, em.column = "SE", seed = NULL, verbose = TRUE) {

  object.list = .oc_se_compat(object.list)
  if(identical(em.column, "TF")){ em.column = "SE" }

  # remove the pathways whose sender does not produce the LS
  filt = NULL
  if(!is.null(ls.tol)){
    filt = list()
    for (k in seq_along(object.list)) {
      o = object.list[[k]]
      if(identical(o@organs[2], receiver)){
        dir = "forward"
      }else if(identical(o@organs[1], receiver)){
        dir = "backward"
      }else{
        stop("Object ", k, " does not contain the receiver organ '", receiver, "'.")
      }
      object.list[[k]] = filter_sender_LS(o, ls.tol = ls.tol, dirs = dir)
      f = object.list[[k]]@options$sender.LS.filter$summary
      if(nrow(f) > 0){
        lb = names(object.list)[k]
        if(is.null(lb)){ lb = k }
        filt[[length(filt) + 1]] = data.frame(object = lb, f, stringsAsFactors = FALSE)
      }
    }
    if(length(filt) > 0){
      filt = do.call(rbind, filt)
    }else{
      filt = NULL
    }
  }

  res = cal_multisender_bootstrap(object.list, receiver = receiver, n_boot = n_boot, K = K, N = N, CI = CI,
                                  scMeta.list = scMeta.list, use.LSdata = use.LSdata, em.column = em.column,
                                  seed = seed, verbose = verbose)
  res = .oc_organ_finish(res, alpha = alpha, p.adjust.method = p.adjust.method, ls.tol = ls.tol,
                         em.column = em.column, filt = filt)
  return(res)
}

# calls, pools and summary of a multi-sender result
.oc_organ_finish <- function(res, alpha, p.adjust.method, ls.tol, em.column, filt) {

  r = res$results
  if(nrow(r)==0){
    stop("No pool to test: the sender organs share no cell type with pathways into '", res$receiver, "'.")
  }
  r$boot.p.adj = stats::p.adjust(r$boot.p, method = p.adjust.method)
  r$pool = paste(r$Path, r$Sender.group, r$Receiver.group, sep = " | ")
  r$axis = paste(r$LS_name, r$Receptor, r[[em.column]], sep = " > ")
  r$call = .oc_spec_call(r$n.organ, r$organ.rank, r$boot.p, r$boot.p.adj, alpha)

  # one row per pool (the sender organ ranked first)
  pools = r[r$call != "", , drop = FALSE]
  pools = pools[!duplicated(pools$pool), , drop = FALSE]
  pools$call = factor(pools$call, levels = .oc_spec_levels)

  # number of pools of each call, per shared cell type
  summ = as.data.frame.matrix(table(pools$Sender.group, pools$call))
  summ = data.frame(shared.type = rownames(summ),
                    pools = rowSums(summ),
                    summ,
                    min.p = as.vector(tapply(r$boot.p, r$Sender.group, min, na.rm = TRUE)[rownames(summ)]),
                    check.names = FALSE, stringsAsFactors = FALSE)
  rownames(summ) = NULL
  pools$call = as.character(pools$call)
  rownames(pools) = NULL

  res$results = r
  res$pools = pools
  res$summary = summ
  res$filter = filt
  res$specificity.settings = list(alpha = alpha, p.adjust.method = p.adjust.method, ls.tol = ls.tol)
  return(res)
}

# the specificity results of x as a list (one element per condition, or "single")
.oc_spec_one_celltype <- function(cs, cond) {
  return(list(kind = "celltype", condition = cond, table = cs$table, pools = cs$pools,
              summary = cs$summary, alpha = cs$settings$alpha, bs = cs$ecdf.bootstrap))
}

.oc_spec_one_organ <- function(ms, cond) {
  if(is.null(ms$pools)){
    stop("Run OC_organ_specificity() to get the calls.")
  }
  return(list(kind = "organ", condition = cond, table = ms$results, pools = ms$pools, summary = ms$summary,
              alpha = ms$specificity.settings$alpha, ms = ms))
}

.oc_spec_list <- function(x, condition = NULL) {

  out = NULL
  if(inherits(x, "OCmultisenderCA")){
    out = list()
    for (cc in names(x$results)) {
      out[[cc]] = .oc_spec_one_organ(x$results[[cc]], cc)
    }
  }else if(inherits(x, "OCmultisender")){
    return(list(single = .oc_spec_one_organ(x, NA_character_)))
  }else if(methods::is(x, "OrganChat")){
    if(!is.null(x@options$celltype.specificity.conditions)){
      cl = x@options$celltype.specificity.conditions
      out = list()
      for (cc in names(cl)) {
        out[[cc]] = .oc_spec_one_celltype(cl[[cc]], cc)
      }
    }else if(!is.null(x@options$celltype.specificity)){
      cs = x@options$celltype.specificity
      cs$ecdf.bootstrap = x@options$ecdf.bootstrap
      return(list(single = .oc_spec_one_celltype(cs, NA_character_)))
    }
  }
  if(is.null(out)){
    stop("No specificity result: run OC_celltype_specificity() / OC_organ_specificity(), or ",
         "CAOC_celltype_specificity() / CAOC_organ_specificity() for a comparison analysis.")
  }

  # select the conditions
  if(is.null(condition)){
    return(out)
  }
  bad = setdiff(condition, names(out))
  if(length(bad) > 0){
    stop("Unknown condition: ", paste(bad, collapse = ", "), ". Choose from: ", paste(names(out), collapse = ", "))
  }
  return(out[condition])
}

.oc_spec_get <- function(x) {
  return(.oc_spec_list(x)[[1]])
}

# stack the tables of the conditions (with a column "condition")
.oc_spec_stack <- function(tabs) {

  keep = c()
  for (k in seq_along(tabs)) {
    keep[k] = !is.null(tabs[[k]]) && nrow(tabs[[k]]) > 0
  }
  tabs = tabs[keep]
  if(length(tabs)==0){
    return(data.frame())
  }
  if( length(tabs)==1 && identical(names(tabs), "single") ){
    return(tabs[[1]])
  }
  out = list()
  for (cc in names(tabs)) {
    out[[cc]] = data.frame(condition = cc, tabs[[cc]], check.names = FALSE, stringsAsFactors = FALSE)
  }
  out = do.call(rbind, out)
  rownames(out) = NULL
  return(out)
}

# one table of the specificity results of one condition
.oc_spec_summary_one <- function(sp, what, top) {

  if(what=="summary"){ return(sp$summary) }
  if(what=="table"){ return(sp$table) }
  pools = sp$pools
  if(what=="pools"){ return(pools) }

  if(sp$kind=="organ"){
    n.col = "n.organ"
    who = c("Sender.organ", "Sender.group")
    list.by = "Sender.group"
  }else{
    n.col = "n.sender"
    who = c("dir", "sender.organ", "Sender.group")
    list.by = "dir"
  }

  # the specific pools
  if(what=="specific"){
    d = pools[pools$call != "not specific", , drop = FALSE]
    d = d[order(factor(d$call, levels = .oc_spec_levels), d$boot.p), , drop = FALSE]
    cols = c(who, "call", "Receiver.group", "LS_name", "Receptor", "SE", "Target", "Path", "LS.source", n.col,
             "chatP.ecdf", "boot.prob", "boot.p", "boot.p.adj")
    out = d[, intersect(cols, colnames(d)), drop = FALSE]
    rownames(out) = NULL
    return(out)
  }

  # number of specific pools per LS > receptor > SE axis
  if(what=="axes"){
    d = pools[pools$call != "not specific", , drop = FALSE]
    if(nrow(d)==0){
      return(data.frame())
    }
    key = c(who, "call", "Receiver.group", "LS_name", "Receptor", "SE")
    d$one = 1L
    out = stats::aggregate(stats::as.formula(paste("one ~", paste(key, collapse = " + "))), data = d, FUN = sum)
    names(out)[names(out) == "one"] = "pathways"
    out = out[order(factor(out$call, levels = .oc_spec_levels), -out$pathways), ]
    rownames(out) = NULL
    return(out)
  }

  # top axes of each list: dominant pools first (by p-value), then exclusive pools (by probability)
  out = list()
  groups = split(pools, pools[[list.by]])
  for (gname in names(groups)) {
    d = groups[[gname]]
    tier = ifelse(d$call %in% c("dominant (adj. p)", "dominant (raw p)"), 1L, ifelse(d$call == "exclusive", 2L, 3L))
    key1 = ifelse(tier == 2L, -d$chatP.ecdf, d$boot.p)
    key2 = ifelse(tier == 2L, 0, -d$boot.prob)
    d = d[order(tier, key1, key2, -d$chatP.ecdf), , drop = FALSE]
    d$axis.pools = as.integer(table(d$axis)[d$axis])
    receivers = c()
    for (a in d$axis) {
      receivers = c(receivers, paste(sort(unique(d$Receiver.group[d$axis == a])), collapse = ", "))
    }
    d$axis.receivers = receivers
    d = utils::head(d[!duplicated(d$axis), , drop = FALSE], top)
    d$rank = seq_len(nrow(d))
    d$list = d[[list.by]]
    cols = c("list", "rank", "call", who, "Receiver.group", "LS_name", "Receptor", "SE", "Target", "Path", "LS.source",
             "chatP.ecdf", "boot.prob", "boot.p", "boot.p.adj", n.col, "axis.pools", "axis.receivers")
    out[[gname]] = d[, intersect(unique(cols), colnames(d)), drop = FALSE]
  }
  out = do.call(rbind, out)
  rownames(out) = NULL
  return(out)
}

#' @title Tables of the specificity analysis
#' @description
#' "summary": the number of pools of each call; "specific": the specific pools; "axes": the number of specific pools
#' per LS > R > SE axis; "top": the top axes of each list; "pools": all the pools; "table": all the tested rows.
#'
#' @param x the result of OC_celltype_specificity (an OrganChat object), OC_organ_specificity, CAOC_celltype_specificity,
#' CAOC_organ_specificity or MOOC_organ_specificity.
#' @param what the table to return, "summary" by default.
#' @param top the number of axes of each list for what = "top", 10 by default.
#' @param condition for a comparison analysis, the condition(s) to report; NULL by default (all of them).
#'
#' @return a data frame
#' @export
Summary_specificity <- function(x, what = "summary", top = 10, condition = NULL) {

  x = .oc_se_compat(x)

  if( !what %in% c("summary", "specific", "axes", "top", "pools", "table") ){
    stop("The input 'what' should be one of 'summary', 'specific', 'axes', 'top', 'pools' or 'table'.")
  }

  sps = .oc_spec_list(x, condition)
  tabs = list()
  for (cc in names(sps)) {
    tabs[[cc]] = .oc_spec_summary_one(sps[[cc]], what = what, top = top)
  }
  return(.oc_spec_stack(tabs))
}


#' @title Specific pathways per sender and receiver cell type
#' @description
#' Heatmap of the number of specific pools (dominant, and exclusive) of each sender into each receiver cell type.
#'
#' @param x the result of OC_celltype_specificity, OC_organ_specificity, CAOC_celltype_specificity, CAOC_organ_specificity
#' or MOOC_organ_specificity.
#' @param include.exclusive whether to count the exclusive pools, TRUE by default.
#' @param condition for a comparison analysis, the condition(s) to show; NULL by default (all of them).
#'
#' @return a ggplot object
#' @import ggplot2
#' @export
OC_specificity_heatmap <- function(x, include.exclusive = TRUE, condition = NULL) {

  x = .oc_se_compat(x)

  sps = .oc_spec_list(x, condition)
  calls = c("dominant (adj. p)", "dominant (raw p)")
  if(isTRUE(include.exclusive)){
    calls = c(calls, "exclusive")
  }
  kind = sps[[1]]$kind

  # number of specific pools of each sender and receiver cell type
  hms = list()
  for (cc in names(sps)) {
    tab = sps[[cc]]$table
    pools = sps[[cc]]$pools
    if(kind=="organ"){
      tab$sender = paste(tab$Sender.organ, tab$Sender.group, sep = ":")
      pools$sender = paste(pools$Sender.organ, pools$Sender.group, sep = ":")
      tab$panel = tab$Sender.group
      pools$panel = pools$Sender.group
    }else{
      tab$sender = tab$Sender.group
      pools$sender = pools$Sender.group
      tab$panel = paste(tab$sender.organ, "->", tab$receiver.organ)
      pools$panel = paste(pools$sender.organ, "->", pools$receiver.organ)
    }
    grid = unique(tab[, c("panel", "sender", "Receiver.group")])
    sp.p = pools[pools$call %in% calls, , drop = FALSE]
    if(nrow(sp.p) > 0){
      cnt = stats::aggregate(list(n = rep(1L, nrow(sp.p))), sp.p[, c("panel", "sender", "Receiver.group")], sum)
    }else{
      cnt = data.frame(panel = character(), sender = character(), Receiver.group = character(), n = integer())
    }
    hm = merge(grid, cnt, all.x = TRUE)
    hm$condition = sps[[cc]]$condition
    hms[[cc]] = hm
  }
  hm = do.call(rbind, hms)
  hm$label = ifelse(is.na(hm$n), "", hm$n)
  mx = max(c(hm$n, 1), na.rm = TRUE)
  is.CA = !all(is.na(hm$condition))
  if(is.CA){
    hm$condition = factor(hm$condition, levels = names(sps))
  }

  if(kind=="organ"){
    title = "Organ-specific pathways"
  }else{
    title = "Cell-type-specific pathways"
  }
  if(isTRUE(include.exclusive)){
    subtitle = paste0("pools where the sender is exclusive or dominant (raw p <= ", sps[[1]]$alpha, ")")
  }else{
    subtitle = paste0("pools where the sender is dominant (raw p <= ", sps[[1]]$alpha, ")")
  }

  p = ggplot(hm, aes(x = .data$Receiver.group, y = .data$sender)) +
    geom_tile(aes(fill = .data$n), colour = "white", linewidth = 0.8) +
    geom_text(aes(label = .data$label, colour = !is.na(.data$n) & .data$n > 0.6 * mx), size = 3) +
    scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
    scale_fill_gradient(low = "#C6DBEF", high = "#08306B", na.value = "#F0F0F0", name = "pathways")
  if(is.CA){
    p = p + facet_grid(panel ~ condition, scales = "free_y", space = "free_y")
  }else{
    p = p + facet_grid(panel ~ ., scales = "free_y", space = "free_y")
  }
  p = p + scale_y_discrete(limits = rev) +
    labs(x = "receiver cell type", y = "sender", title = title, subtitle = subtitle,
         caption = "grey: the sender carries pathways into that cell type, none specific") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank(),
          strip.text.y = element_text(angle = 0))

  return(p)
}
