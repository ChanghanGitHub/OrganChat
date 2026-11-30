# The signaling effector (SE) was called "TF" in the earlier versions of OrganChat.
# .oc_se_compat() renames, in an object (or a table) made by an earlier version:
#   - the columns "TF", "TF.value" and "TF.ecdf" of the tables,
#   - the layer "TF" (column "layer" of the tables and the names of the lists),
#   - the setting em.column = "TF",
# so that the object can still be used.

.oc_se_cols <- c(TF = "SE", TF.value = "SE.value", TF.ecdf = "SE.ecdf")

# the parts of an object that are never renamed: the data matrices and the bootstrap replicates
.oc_skip_list <- function(nm, el) {
  if(nm == "data.list"){
    return(TRUE)
  }
  if( nm == "replicates" && is.list(el) && length(el) > 0 ){
    return(any(grepl("^(boot|null)\\|", names(el))))
  }
  return(FALSE)
}

# rename "TF" to "SE" in x. If x has nothing to rename it is returned as it is, so that
# 'changed' is FALSE and the (possibly large) object is not copied.
.oc_se_rename <- function(x) {

  # a table
  if(is.data.frame(x)){
    changed = FALSE
    nm = names(x)
    hit = nm %in% names(.oc_se_cols)
    if(any(hit)){
      nm[hit] = unname(.oc_se_cols[nm[hit]])
      if(data.table::is.data.table(x)){
        x = data.table::setnames(data.table::copy(x), nm)
      }else{
        names(x) = nm
      }
      changed = TRUE
    }
    if( "layer" %in% names(x) && is.character(x$layer) && any(x$layer == "TF", na.rm = TRUE) ){
      x$layer[x$layer %in% "TF"] = "SE"
      rn = attr(x, "row.names")
      if(is.character(rn)){
        rownames(x) = sub("\\.TF(\\.|$)", ".SE\\1", rn)
      }
      changed = TRUE
    }
    return(list(x = x, changed = changed))
  }

  # an OrganChat object
  if(isS4(x)){
    changed = FALSE
    if(methods::is(x, "OrganChat")){
      for (s in c("net0", "net", "DEpath", "options")) {
        r = .oc_se_rename(methods::slot(x, s))
        if(r$changed){
          methods::slot(x, s) = r$x
          changed = TRUE
        }
      }
    }
    return(list(x = x, changed = changed))
  }

  # a list
  if(is.list(x)){
    changed = FALSE
    nm = names(x)
    for (k in seq_along(x)) {
      if( !is.null(nm) && .oc_skip_list(nm[k], x[[k]]) ){ next }
      if( !is.null(nm) && nm[k] == "em.column" && identical(x[[k]], "TF") ){
        x[[k]] = "SE"
        changed = TRUE
        next
      }
      if(is.null(x[[k]])){ next }
      r = .oc_se_rename(x[[k]])
      if(r$changed){
        x[[k]] = r$x
        changed = TRUE
      }
    }
    if( !is.null(nm) && "TF" %in% nm ){
      names(x)[nm == "TF"] = "SE"
      changed = TRUE
    }
    # the settings kept as an attribute of a list (e.g. "ecdf.pvalue" of the MO_pairwise_analysis results)
    for (a in setdiff(names(attributes(x)), c("names", "class", "dim", "dimnames", "row.names"))) {
      if(!is.list(attr(x, a))){ next }
      r = .oc_se_rename(attr(x, a))
      if(r$changed){
        attr(x, a) = r$x
        changed = TRUE
      }
    }
    return(list(x = x, changed = changed))
  }

  return(list(x = x, changed = FALSE))
}

.oc_se_compat <- function(x) {
  if( is.null(x) || is.atomic(x) || is.function(x) ){
    return(x)
  }
  return(.oc_se_rename(x)$x)
}
