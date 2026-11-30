# Updating OrganChatDB with user-supplied interactions
# The packaged databases are never modified: the functions return a new object.

.oc_db_layers <- c(LSR = "LS-receptor", RSE = "receptor-SE", SET = "SE-target")
.oc_db_categories <- c("metabolite", "hormone_peptide", "hormone_nonpeptide", "cytokines")

# read a data frame or a CSV/TSV file; the text columns are trimmed and kept as characters
.oc_db_input <- function(x, what) {

  if(is.null(x)){
    return(NULL)
  }
  if( is.character(x) && length(x)==1 && file.exists(x) ){
    if(grepl("\\.(tsv|txt)$", x, ignore.case = TRUE)){
      x = utils::read.delim(x, stringsAsFactors = FALSE, check.names = FALSE)
    }else{
      x = as.data.frame(readr::read_csv(x, show_col_types = FALSE, col_types = readr::cols(.default = "c")))
    }
  }
  if(!is.data.frame(x)){
    stop("'", what, "' must be a data frame or the path of a CSV/TSV file.")
  }
  x = as.data.frame(x, stringsAsFactors = FALSE)
  for (cc in colnames(x)) {
    if( is.factor(x[[cc]]) || is.character(x[[cc]]) ){
      x[[cc]] = trimws(as.character(x[[cc]]))
    }
  }
  return(x)
}

# rename the columns of the new interactions to 'from' and 'to'
.oc_db_fromto <- function(x, layer) {

  if(layer=="LSR"){
    alias = c("LS", "Receptor")
  }else if(layer=="RSE"){
    alias = c("Receptor", "SE")
  }else{
    alias = c("SE", "Target")
  }
  low = tolower(colnames(x))

  i.from = match("from", low)
  if(is.na(i.from)){ i.from = match(tolower(alias[1]), low) }
  if( is.na(i.from) && layer=="SET" ){ i.from = match("tf", low) }   # former name of SE
  i.to = match("to", low)
  if(is.na(i.to)){ i.to = match(tolower(alias[2]), low) }
  if( is.na(i.to) && layer=="RSE" ){ i.to = match("tf", low) }

  if( is.na(i.from) || is.na(i.to) ){
    stop("The new ", .oc_db_layers[[layer]], " interactions need the columns 'from' and 'to' (or '",
         alias[1], "' and '", alias[2], "').")
  }
  names(x)[c(i.from, i.to)] = c("from", "to")
  return(x)
}

# style of the gene symbols of the database: "upper" (human) or "title" (mouse)
.oc_db_case <- function(genes) {
  genes = genes[grepl("[A-Za-z]", genes) & !grepl("^HMDB[0-9]+$", genes)]
  if(length(genes)==0){
    return(NA_character_)
  }
  if(mean(genes == toupper(genes)) > 0.8){
    return("upper")
  }
  return("title")
}

# mark the rows i (not marked yet) as invalid
.oc_db_invalid <- function(st, i, why) {
  i = i & st$status == ""
  st$status[i] = "invalid"
  st$reason[i] = why
  return(st)
}

# check that 'DB' is an OrganChatDB
.oc_db_check <- function(DB) {
  is.db = is.list(DB) && length(DB)==3
  if(is.db){
    for (k in 1:3) {
      if(!is.data.frame(DB[[k]])){ is.db = FALSE }
    }
  }
  if(!is.db){
    stop("'DB' must be an OrganChatDB: a list of three data frames (LS-R, R-SE, SE-T).")
  }
  for (k in 1:3) {
    if(!all(c("from", "to") %in% colnames(DB[[k]]))){
      stop("Layer ", k, " of 'DB' has no 'from' / 'to' columns.")
    }
  }
}

#' @title Add new interactions to an OrganChatDB
#' @description
#' Add user-supplied interactions to the three layers of an OrganChatDB: LS-receptor (LS-R), receptor-signaling effector (R-SE)
#' and signaling effector-target (SET). The interactions already in the database (same 'from' and 'to') and the repeated rows
#' are ignored; the new interactions are appended. The rows with an empty 'from'/'to', an unknown category, or a metabolite LS
#' that is neither an HMDB ID nor a dictionary name are rejected. The database given as DB is not changed: an updated copy is
#' returned, to be passed as DB = to the OrganChat functions (save it with saveRDS).
#'
#' @param DB the database to start from: OrganChatDB_mouse (default), OrganChatDB_human, or a database returned by an earlier call.
#' @param LSR the new LS-receptor interactions: a data frame or the path of a CSV/TSV file, with the columns 'from' and 'to'
#' (or 'LS' and 'Receptor') and 'category' ("metabolite", "hormone_peptide", "hormone_nonpeptide" or "cytokines"; several
#' separated by ", "). Optional columns: 'source' and 'id' ("HMDB" or "Gene_symbol"). NULL by default.
#' @param RSE the new receptor-SE interactions (columns 'from'/'to' or 'Receptor'/'SE'), NULL by default.
#' @param SET the new SE-target interactions (columns 'from'/'to' or 'SE'/'Target'), NULL by default.
#' @param source the source given to the new rows without one, "user" by default.
#' @param hmdb_dictionary used to translate the metabolite names into HMDB IDs.
#' @param verbose whether to print a summary.
#'
#' @return the updated database (a list of the three layers). Its attribute "update.log" (see OrganChatDB_log) holds a summary
#' and the status of each submitted row.
#' @export
update_OrganChatDB <- function(DB = OrganChat::OrganChatDB_mouse, LSR = NULL, RSE = NULL, SET = NULL,
                               source = "user", hmdb_dictionary = OrganChat::OrganChatDB_hmdb_dictionary,
                               verbose = TRUE) {

  .oc_db_check(DB)
  new = list(LSR = .oc_db_input(LSR, "LSR"), RSE = .oc_db_input(RSE, "RSE"), SET = .oc_db_input(SET, "SET"))
  if( is.null(new$LSR) && is.null(new$RSE) && is.null(new$SET) ){
    stop("Give new interactions in 'LSR', 'RSE' and/or 'SET'.")
  }

  out = DB
  attr(out, "update.log") = NULL
  db.case = .oc_db_case(c(DB[[1]]$to, DB[[1]]$from[DB[[1]]$id %in% "Gene_symbol"]))
  status.all = list()
  summ = list()

  for (k in 1:3) {

    layer = names(new)[k]
    x = new[[layer]]
    if(is.null(x)){ next }
    x = .oc_db_fromto(x, layer)
    n = nrow(x)
    st = data.frame(layer = layer, row = seq_len(n), from = x$from, to = x$to, status = "", reason = "",
                    stringsAsFactors = FALSE)
    st = .oc_db_invalid(st, is.na(x$from) | x$from == "" | is.na(x$to) | x$to == "", "empty 'from' or 'to'")
    if(!"source" %in% colnames(x)){
      x$source = NA_character_
    }
    x$source[is.na(x$source) | x$source == ""] = source

    if(layer=="LSR"){

      # category
      if(!"category" %in% colnames(x)){
        stop("New LS-receptor interactions need a 'category' column (", paste(.oc_db_categories, collapse = ", "), ").")
      }
      cats = strsplit(ifelse(is.na(x$category), "", x$category), "\\s*[,;]\\s*")
      cat.ok = rep(FALSE, n)
      is.met = rep(FALSE, n)
      for (i in seq_len(n)) {
        cat.ok[i] = length(cats[[i]]) > 0 && all(cats[[i]] %in% .oc_db_categories)
        is.met[i] = "metabolite" %in% cats[[i]]
      }
      st = .oc_db_invalid(st, !cat.ok, paste0("unknown category (use ", paste(.oc_db_categories, collapse = ", "), ")"))

      # metabolite names -> HMDB IDs
      is.hmdb = grepl("^HMDB[0-9]{7}$", x$from)
      ren = which(is.met & !is.hmdb & st$status == "")
      if( length(ren) > 0 && !is.null(hmdb_dictionary) ){
        dn = as.character(hmdb_dictionary[[2]])
        di = as.character(hmdb_dictionary[[1]])
        for (i in ren) {
          ids = unique(di[which(tolower(dn) == tolower(x$from[i]))])
          if(length(ids)==1){
            st$reason[i] = paste0("metabolite name '", x$from[i], "' -> ", ids)
            x$from[i] = ids
            st$from[i] = ids
          }else if(length(ids) > 1){
            st = .oc_db_invalid(st, seq_len(n) == i, paste0("ambiguous metabolite name (", length(ids), " HMDB IDs)"))
          }
        }
        is.hmdb = grepl("^HMDB[0-9]{7}$", x$from)
      }
      st = .oc_db_invalid(st, is.met & !is.hmdb, "a metabolite LS must be an HMDB ID (HMDB + 7 digits) or a dictionary name")

      # id
      id.auto = ifelse(is.hmdb, "HMDB", "Gene_symbol")
      if(!"id" %in% colnames(x)){
        x$id = id.auto
      }
      no.id = is.na(x$id) | x$id == ""
      x$id[no.id] = id.auto[no.id]
      st = .oc_db_invalid(st, !x$id %in% c("HMDB", "Gene_symbol") | (x$id == "HMDB") != is.hmdb, "'id' does not fit the LS")
    }

    # duplicates: in the input, then in the database (same from and to)
    # each pair as one string: from and to separated by a tab
    key = paste(x$from, x$to, sep = "\t")
    valid = which(st$status == "")
    st$status[valid[duplicated(key[valid])]] = "repeated in input"
    rep.in = st$status == "repeated in input"
    in.db = st$status == "" & key %in% paste(DB[[k]]$from, DB[[k]]$to, sep = "\t")
    st$status[in.db] = "already in DB"
    add = st$status == ""
    st$status[add] = "added"

    # the added rows not connected to the next layer
    nc = rep(FALSE, n)
    if(layer=="LSR"){
      next.from = character(0)
      if(!is.null(new$RSE)){ next.from = .oc_db_fromto(new$RSE, "RSE")$from }
      nc = add & !x$to %in% out[[2]]$from & !x$to %in% next.from
    }
    if(layer=="RSE"){
      next.from = character(0)
      if(!is.null(new$SET)){ next.from = .oc_db_fromto(new$SET, "SET")$from }
      nc = add & !x$to %in% out[[3]]$from & !x$to %in% next.from
    }

    # the added gene symbols with a style unlike the database
    style.off = rep(FALSE, n)
    if(!is.na(db.case)){
      if(layer=="LSR"){
        g = c(ifelse(x$id == "Gene_symbol", x$from, NA), x$to)
      }else{
        g = c(x$from, x$to)
      }
      off = rep(FALSE, length(g))
      for (j in seq_along(g)) {
        z = g[j]
        if( is.na(z) || !grepl("[A-Za-z]", z) || grepl("^HMDB", z) ){ next }
        if(db.case=="upper"){
          off[j] = z != toupper(z)
        }else{
          off[j] = z == toupper(z) && nchar(z) > 1 && grepl("[A-Z]{2}", z)
        }
      }
      style.off = add & (off[seq_len(n)] | off[n + seq_len(n)])
      st$reason[style.off] = trimws(paste(st$reason[style.off], "gene symbol style differs from the database"))
    }
    if(layer=="LSR"){
      st$reason[nc] = trimws(paste(st$reason[nc], "receptor has no receptor-SE interaction"))
    }else{
      st$reason[nc] = trimws(paste(st$reason[nc], "SE has no SE-target interaction"))
    }

    # add the new rows
    if(any(add)){
      cols = colnames(DB[[k]])
      rows = x[add, , drop = FALSE]
      rows$path = paste(rows$from, rows$to, sep = "*")
      for (cc in setdiff(cols, colnames(rows))) {
        rows[[cc]] = NA
      }
      out[[k]] = rbind(DB[[k]], rows[, cols, drop = FALSE])
      rownames(out[[k]]) = NULL
    }

    summ[[layer]] = data.frame(layer = layer, description = .oc_db_layers[[layer]], submitted = n,
                               added = sum(add), already.in.DB = sum(in.db), repeated.in.input = sum(rep.in),
                               invalid = sum(st$status == "invalid"), not.connected = sum(nc),
                               style.warning = sum(style.off), rows.before = nrow(DB[[k]]),
                               rows.after = nrow(out[[k]]), stringsAsFactors = FALSE)
    status.all[[layer]] = st
  }

  summary = do.call(rbind, summ)
  rownames(summary) = NULL
  details = do.call(rbind, status.all)
  rownames(details) = NULL
  attr(out, "update.log") = list(summary = summary, details = details, date = Sys.time())

  if(verbose){
    for (i in seq_len(nrow(summary))) {
      s = summary[i, ]
      txt = paste0(s$description, ": ", s$submitted, " submitted, ", s$added, " added, ", s$already.in.DB,
                   " already in DB, ", s$repeated.in.input, " repeated, ", s$invalid, " invalid")
      if(s$not.connected > 0){
        txt = paste0(txt, "; ", s$not.connected, " added but not connected to the next layer")
      }
      if(s$style.warning > 0){
        txt = paste0(txt, "; ", s$style.warning, " with a gene-symbol style unlike the database")
      }
      message(txt)
    }
    if( any(summary$invalid > 0) || any(summary$style.warning > 0) || any(summary$not.connected > 0) ){
      message("See OrganChatDB_log() for the rows concerned.")
    }
  }

  return(out)
}

# whether each interaction of each layer is part of a complete LS-R-SE-T chain
.oc_db_in_chain <- function(DB) {
  rse = DB[[2]]$from %in% DB[[1]]$to & DB[[2]]$to %in% DB[[3]]$from
  return(list(DB[[1]]$to %in% DB[[2]]$from[rse], rse, DB[[3]]$from %in% DB[[2]]$to[rse]))
}

# metabolite names -> HMDB IDs (the names not in 'known' and found once in the dictionary)
.oc_db_name2hmdb <- function(x, known, hmdb_dictionary) {

  note = rep("", length(x))
  if(is.null(hmdb_dictionary)){
    return(list(x = x, note = note))
  }
  try.it = which(!is.na(x) & x != "" & !x %in% known & !grepl("^HMDB[0-9]{7}$", x))
  if(length(try.it) > 0){
    dn = tolower(as.character(hmdb_dictionary[[2]]))
    di = as.character(hmdb_dictionary[[1]])
    for (i in try.it) {
      ids = unique(di[which(dn == tolower(x[i]))])
      if(length(ids)==1){
        note[i] = paste0("metabolite name '", x[i], "' -> ", ids)
        x[i] = ids
      }
    }
  }
  return(list(x = x, note = note))
}

#' @title Remove interactions from an OrganChatDB
#' @description
#' Remove interactions from the three layers of an OrganChatDB: given pairs, all the interactions of given molecules
#' (in all the layers), or all the interactions of given sources (e.g. "user" for those added by update_OrganChatDB).
#' The database given as DB is not changed: an updated copy is returned, to be passed as DB = to the OrganChat functions.
#'
#' @param DB the database to start from: OrganChatDB_mouse (default), OrganChatDB_human, or a database returned by an earlier call.
#' @param LSR the LS-receptor pairs to remove: a data frame or the path of a CSV/TSV file, with the columns 'from' and 'to'
#' (or 'LS' and 'Receptor'). A metabolite LS can be given by its name. NULL by default.
#' @param RSE the receptor-SE pairs to remove (columns 'from'/'to' or 'Receptor'/'SE'), NULL by default.
#' @param SET the SE-target pairs to remove (columns 'from'/'to' or 'SE'/'Target'), NULL by default.
#' @param molecules a vector of genes, LS or metabolites: all their interactions are removed, NULL by default.
#' @param source a vector of sources: all their interactions are removed, NULL by default.
#' @param prune whether to remove also the interactions that are no longer part of a complete LS-R-SE-T chain after the
#' removal, FALSE by default (their number is reported).
#' @param hmdb_dictionary used to translate the metabolite names into HMDB IDs.
#' @param verbose whether to print a summary.
#'
#' @return the updated database (a list of the three layers). Its attribute "update.log" (see OrganChatDB_log) holds a summary,
#' the status of each request and the removed rows.
#' @export
remove_OrganChatDB <- function(DB = OrganChat::OrganChatDB_mouse, LSR = NULL, RSE = NULL, SET = NULL,
                               molecules = NULL, source = NULL, prune = FALSE,
                               hmdb_dictionary = OrganChat::OrganChatDB_hmdb_dictionary, verbose = TRUE) {

  .oc_db_check(DB)
  pairs = list(LSR = .oc_db_input(LSR, "LSR"), RSE = .oc_db_input(RSE, "RSE"), SET = .oc_db_input(SET, "SET"))
  if( is.null(pairs$LSR) && is.null(pairs$RSE) && is.null(pairs$SET) && length(molecules)==0 && length(source)==0 ){
    stop("Give the interactions to remove in 'LSR', 'RSE', 'SET', 'molecules' and/or 'source'.")
  }
  layers = names(.oc_db_layers)

  # why each row is removed ("" = kept)
  drop = list()
  for (k in 1:3) {
    drop[[k]] = rep("", nrow(DB[[k]]))
  }
  status = list()

  ##############################################################################
  # 1. pairs
  for (k in 1:3) {
    x = pairs[[k]]
    if(is.null(x)){ next }
    x = .oc_db_fromto(x, layers[k])
    n = nrow(x)
    from = as.character(x$from)
    to = as.character(x$to)
    note = rep("", n)
    if(k==1){
      tr = .oc_db_name2hmdb(from, DB[[1]]$from, hmdb_dictionary)
      from = tr$x
      note = tr$note
    }
    st = rep("", n)
    st[is.na(from) | from == "" | is.na(to) | to == ""] = "invalid"

    # each pair as one string: from and to separated by a tab
    key = paste(from, to, sep = "\t")
    dbkey = paste(DB[[k]]$from, DB[[k]]$to, sep = "\t")

    # a valid pair given more than once is used once
    valid = which(st == "")
    st[valid[duplicated(key[valid])]] = "repeated in input"

    # number of rows of the DB removed by each pair
    use = st == ""
    hit = dbkey %in% key[use]
    n.db = table(dbkey[hit])
    nrem = rep(0L, n)
    nrem[use] = as.integer(n.db[key[use]])
    nrem[is.na(nrem)] = 0L
    st[use] = ifelse(nrem[use] > 0, "removed", "not in DB")
    drop[[k]][hit & drop[[k]] == ""] = "pair"
    status[[length(status) + 1]] = data.frame(layer = layers[k], request = "pair", from = from, to = to,
                                              status = st, rows.removed = nrem, note = note,
                                              stringsAsFactors = FALSE)
  }

  ##############################################################################
  # 2. molecules, in all the layers
  if(length(molecules) > 0){
    mol = unique(trimws(as.character(molecules)))
    in.db = rep(FALSE, length(mol))
    for (k in 1:3) {
      in.db = in.db | mol %in% DB[[k]]$from | mol %in% DB[[k]]$to
    }
    tr = .oc_db_name2hmdb(mol, mol[in.db], hmdb_dictionary)
    nrem = matrix(0L, length(mol), 3)
    for (k in 1:3) {
      hit = DB[[k]]$from %in% tr$x | DB[[k]]$to %in% tr$x
      drop[[k]][hit & drop[[k]] == ""] = "molecule"
      for (j in seq_along(tr$x)) {
        nrem[j, k] = sum(DB[[k]]$from == tr$x[j] | DB[[k]]$to == tr$x[j])
      }
    }
    status[[length(status) + 1]] = data.frame(layer = "all", request = "molecule", from = tr$x, to = NA_character_,
                                              status = ifelse(rowSums(nrem) > 0, "removed", "not in DB"),
                                              rows.removed = as.integer(rowSums(nrem)), note = tr$note,
                                              stringsAsFactors = FALSE)
  }

  ##############################################################################
  # 3. sources, in all the layers
  if(length(source) > 0){
    src = unique(as.character(source))
    nrem = matrix(0L, length(src), 3)
    for (k in 1:3) {
      if(!"source" %in% colnames(DB[[k]])){ next }
      hit = DB[[k]]$source %in% src
      drop[[k]][hit & drop[[k]] == ""] = "source"
      for (j in seq_along(src)) {
        nrem[j, k] = sum(DB[[k]]$source %in% src[j])
      }
    }
    status[[length(status) + 1]] = data.frame(layer = "all", request = "source", from = src, to = NA_character_,
                                              status = ifelse(rowSums(nrem) > 0, "removed", "not in DB"),
                                              rows.removed = as.integer(rowSums(nrem)), note = "",
                                              stringsAsFactors = FALSE)
  }

  ##############################################################################
  # 4. the interactions that were in a complete chain before and are not anymore
  chain.before = .oc_db_in_chain(DB)
  kept = list()
  for (k in 1:3) {
    kept[[k]] = DB[[k]][drop[[k]] == "", , drop = FALSE]
  }
  chain.after = .oc_db_in_chain(kept)
  broken = list()
  for (k in 1:3) {
    broken[[k]] = chain.before[[k]][drop[[k]] == ""] & !chain.after[[k]]
  }
  if(isTRUE(prune)){
    for (k in 1:3) {
      drop[[k]][drop[[k]] == ""][broken[[k]]] = "pruned"
    }
  }

  # the updated database and the removed rows
  out = list()
  removed = list()
  for (k in 1:3) {
    x = DB[[k]][drop[[k]] == "", , drop = FALSE]
    rownames(x) = NULL
    out[[k]] = x

    x = DB[[k]][drop[[k]] != "", intersect(c("from", "to", "category", "id", "source", "path"), colnames(DB[[k]])), drop = FALSE]
    if(nrow(x)==0){ next }
    for (cc in setdiff(c("category", "id", "source", "path"), colnames(x))) {
      x[[cc]] = NA_character_
    }
    removed[[length(removed) + 1]] = data.frame(layer = layers[k], x[, c("from", "to", "category", "id", "source", "path")],
                                                removed.by = drop[[k]][drop[[k]] != ""], stringsAsFactors = FALSE)
  }
  names(out) = names(DB)
  removed = do.call(rbind, removed)
  if(is.null(removed)){
    removed = data.frame(layer = character(0), from = character(0), to = character(0), category = character(0),
                         id = character(0), source = character(0), path = character(0), removed.by = character(0))
  }
  rownames(removed) = NULL

  # summary
  n.pair = integer(3)
  n.molecule = integer(3)
  n.source = integer(3)
  n.pruned = integer(3)
  n.broken = integer(3)
  n.before = integer(3)
  n.after = integer(3)
  for (k in 1:3) {
    n.pair[k] = sum(drop[[k]] == "pair")
    n.molecule[k] = sum(drop[[k]] == "molecule")
    n.source[k] = sum(drop[[k]] == "source")
    n.pruned[k] = sum(drop[[k]] == "pruned")
    n.broken[k] = sum(broken[[k]])
    n.before[k] = nrow(DB[[k]])
    n.after[k] = nrow(out[[k]])
  }
  if(isTRUE(prune)){
    n.broken = 0L
  }
  summary = data.frame(layer = layers, description = unname(.oc_db_layers),
                       removed.pair = n.pair, removed.molecule = n.molecule, removed.source = n.source,
                       removed.pruned = n.pruned, chain.broken.kept = n.broken,
                       rows.before = n.before, rows.after = n.after, stringsAsFactors = FALSE)
  rownames(summary) = NULL
  details = do.call(rbind, status)
  if(is.null(details)){
    details = data.frame()
  }
  rownames(details) = NULL
  attr(out, "update.log") = list(operation = "remove", summary = summary, details = details,
                                 removed = removed, date = Sys.time())

  if(verbose){
    for (i in seq_len(nrow(summary))) {
      s = summary[i, ]
      txt = paste0(s$description, ": ", s$rows.before - s$rows.after, " interactions removed (",
                   s$rows.before, " -> ", s$rows.after, ")")
      if(s$removed.pruned > 0){
        txt = paste0(txt, ", of which ", s$removed.pruned, " pruned")
      }
      if(s$chain.broken.kept > 0){
        txt = paste0(txt, "; ", s$chain.broken.kept,
                     " kept but no longer in a complete LS-R-SE-T chain (prune = TRUE removes them)")
      }
      message(txt)
    }
    if(nrow(details) > 0){
      txt = paste0("Requests: ", sum(details$status == "removed"), " removed, ", sum(details$status == "not in DB"), " not in DB")
      if(any(details$status == "invalid")){
        txt = paste0(txt, ", ", sum(details$status == "invalid"), " invalid")
      }
      if(any(details$status == "repeated in input")){
        txt = paste0(txt, ", ", sum(details$status == "repeated in input"), " repeated")
      }
      message(txt, ". See OrganChatDB_log().")
    }
    if(any(summary$rows.after == 0)){
      warning("A layer of the database is now empty.")
    }
  }

  return(out)
}

#' @title What an update of OrganChatDB did
#' @description
#' The log of the last call of update_OrganChatDB or remove_OrganChatDB that produced the database.
#'
#' @param DB a database returned by update_OrganChatDB or remove_OrganChatDB.
#' @param what "summary" (default, one row per layer), "details" (each submitted row or request with its status),
#' "added" (the added rows, after update_OrganChatDB) or "removed" (the removed rows, after remove_OrganChatDB).
#'
#' @return a data frame
#' @export
OrganChatDB_log <- function(DB, what = "summary") {

  if( !what %in% c("summary", "details", "added", "removed") ){
    stop("The input 'what' should be one of 'summary', 'details', 'added' or 'removed'.")
  }
  lg = attr(DB, "update.log")
  if(is.null(lg)){
    stop("This database carries no update log (it was not returned by update_OrganChatDB() or remove_OrganChatDB()).")
  }
  if(what=="summary"){
    return(lg$summary)
  }
  if(what=="details"){
    return(lg$details)
  }
  is.remove = identical(lg$operation, "remove")
  if(what=="removed"){
    if(!is.remove){
      stop("The last operation was an addition (update_OrganChatDB()); nothing was removed.")
    }
    return(lg$removed)
  }
  if(is.remove){
    stop("The last operation was a removal (remove_OrganChatDB()); use what = \"removed\".")
  }
  return(lg$details[lg$details$status == "added", , drop = FALSE])
}

#' @title Add metabolite names to the HMDB dictionary
#' @description
#' Add metabolite name - HMDB ID pairs to a copy of the dictionary. The pairs already in the dictionary are ignored.
#'
#' @param new a data frame or the path of a CSV file, with the HMDB ID (column 'ID', or the first column) and the name
#' (column 'Name', or the second column).
#' @param dictionary the dictionary to start from, OrganChatDB_hmdb_dictionary by default.
#' @param verbose whether to print a summary.
#'
#' @return the updated dictionary, with the attribute "update.log".
#' @export
update_hmdb_dictionary <- function(new, dictionary = OrganChat::OrganChatDB_hmdb_dictionary, verbose = TRUE) {

  x = .oc_db_input(new, "new")
  ic = match("id", tolower(colnames(x)))
  if(is.na(ic)){ ic = 1 }
  nc = match("name", tolower(colnames(x)))
  if(is.na(nc)){ nc = 2 }
  x = data.frame(ID = as.character(x[[ic]]), Name = as.character(x[[nc]]), stringsAsFactors = FALSE)

  st = rep("", nrow(x))
  st[is.na(x$ID) | is.na(x$Name) | x$Name == "" | !grepl("^HMDB[0-9]{7}$", x$ID)] = "invalid"
  # each pair as one string: ID and name separated by a tab
  key = paste(x$ID, tolower(x$Name), sep = "\t")
  valid = which(st == "")
  st[valid[duplicated(key[valid])]] = "repeated in input"
  st[st == "" & key %in% paste(dictionary[[1]], tolower(dictionary[[2]]), sep = "\t")] = "already in dictionary"
  st[st == ""] = "added"

  add = x[st == "added", , drop = FALSE]
  colnames(add) = colnames(dictionary)[1:2]
  out = dictionary
  if(nrow(add) > 0){
    out = rbind(dictionary, add)
  }
  attr(out, "update.log") = data.frame(x, status = st, stringsAsFactors = FALSE)

  if(verbose){
    message(nrow(x), " submitted, ", sum(st == "added"), " added, ", sum(st == "already in dictionary"),
            " already in dictionary, ", sum(st == "repeated in input"), " repeated, ", sum(st == "invalid"), " invalid")
  }

  return(out)
}
