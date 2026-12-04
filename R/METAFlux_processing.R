#' @title Updated METAFlux generate_boots function
#' @description
#' Updated METAFlux generate_boots function to be compatible with Seurat V5
#' generate_boots: Generate bootstrap index data
#' @param celltype colnames of single cell data.Colnames should be labeled as cell type or cluster.
#' @param n  number of bootstrap
#'
#'
#' @return a data frame
#'
generate_boots <- function(celltype, n) {
dt <- data.frame(cluster = celltype, id = 1:length(celltype))
index <- do.call(cbind, sapply(1:n, function(x) {
  splits <- dt %>%
    group_by(cluster) %>%
    sample_n(dplyr::n(), replace = TRUE) %>%
    ungroup() %>%
    dplyr::select("id")
}))
return(index)
}


#' @title Updated METAFlux get_ave_exp function
#' @description
#' Updated METAFlux get_ave_exp function to be compatible with Seurat V5
#' get_ave_exp: Calculate mean expression for one bootstrap
#'
#' @param i index
#' @param myseurat single cell Seurat object.METAFlux will calculate on "data" slot
#' @param samples generated bootstrap index data
#' @param myident Seurat idents.This will be a character string indicating the grouping of the seurat object
#'
#' @return a data frame
#'
#' @import Seurat
#' @import dplyr
#' @importFrom SeuratObject CreateAssay5Object
#'
get_ave_exp_Updated <- function(i, myseurat, samples, myident) {
  meta.data = myseurat@meta.data[samples[,i],]
  sample <- myseurat@assays$RNA$counts[,samples[,i]]
  name <- colnames(sample)
  for (j in 1:length(name)) {
    name[j] <- paste0(name[j], "_", j)
  }
  colnames(sample) <- name
  rownames(meta.data) <- name
  sample <- CreateAssay5Object(sample)
  options(Seurat.object.assay.version = "v5")
  SeuratObject <- suppressWarnings(
    CreateSeuratObject(counts=sample, meta.data = meta.data))
  SeuratObject <- NormalizeData(SeuratObject, verbose = FALSE)
  ave <- GetAssayData(AverageExpression(SeuratObject, group.by = myident,return.seurat = T), assay = "RNA") %>% as.data.frame()
  return(ave)
}


#' @title Updated METAFlux calculate_avg_exp function
#' @description
#' Updated METAFlux calculate_avg_exp function to be compatible with Seurat V5
#' calculate_avg_exp: Calculate bootstrap mean expression for single cell data
#'
#' @param n_bootstrap number of bootstrap
#' @param seed random seed
#' @param myseurat Seurat object. METAFlux will calculate on "data" slot
#' @param myident Seurat idents for grouping.This will be a character string indicating the grouping of the seurat object
#'
#' @return mean expression data
#'
#' @import Seurat
#'
#' @export
#'
calculate_avg_exp_Updated <- function(myseurat, myident, n_bootstrap, seed) {
  set.seed(seed)
  samples = generate_boots(myseurat@meta.data[,myident], n_bootstrap)
  exp <- lapply(1:n_bootstrap, get_ave_exp_Updated, myseurat, samples, myident)
  exp <- do.call(cbind, exp)
  return(exp)
}


#' @title Perform METAFlux analysis in OrganChat
#' @description
#' Run METAFlux in OrganChat with updated functions
#'
#' @param Data.input Seurat object
#' @param myident Seurat idents for grouping.This will be a character string indicating the grouping of the seurat object
#' @param n_bootstrap number of the bootstrap test, the default value is 5.
#' @param seed random seed, the default value is 1.
#' @param medium = human_blood
#'
#' @return mean expression data
#'
#' @import Seurat
#'
#'
#'
#'
#'
#' @export
#'
run_METAFlux <- function(Data.input,
                         myident,
                         n_bootstrap=5,
                         seed=1,
                         medium = human_blood){

  # library(METAFlux)

  if(class(Data.input) != "Seurat"){
    stop("The input data should be a Seurat object.")
  }

  if(is.null(myident)){
    stop("The input 'myident' is missing.")
  }

  mean_exp = calculate_avg_exp_Updated(myseurat = Data.input, myident = myident, n_bootstrap = n_bootstrap, seed = seed)

  #calculate metabolic reaction scores
  scores <- calculate_reaction_score(data = mean_exp)

  #calculate the fractions of celltype/clusters
  x = round(table(Data.input@meta.data[ , myident])/nrow(Data.input@meta.data), 3)
  if(length(x) > 1){
    x[1] = 1- sum(x[2:length(x)])
  }else{
    x[1] = 1
  }

  flux = compute_sc_flux(num_cell = length(x), fraction = unname(x), fluxscore = scores, medium = medium)

  return(flux)
}


# cell type k in the METAFlux output -> cell.types[k]
.oc_metaflux_cluster <- function(cluster, cell.types) {
  cluster = as.character(cluster)
  is.cell = cluster != "external_medium"
  k = suppressWarnings(as.integer(cluster[is.cell]))
  if( anyNA(k) || any(k < 1 | k > length(cell.types)) ){
    stop("The cell type numbers in the METAFlux output (1 to ", max(k, na.rm = TRUE), ") do not match ",
         "'cell.types' (", length(cell.types), " cell types).")
  }
  cluster[is.cell] = as.character(cell.types)[k]
  return(cluster)
}


#' @title Process and reformat the METAFlux output
#' @description
#' Calculate the average flux value based on the bootstrap results; adding cluster labels, reaction IDs, etc.
#' The cell type k in the METAFlux output is labelled as `cell.types[k]`, so cell.types must be in the same order as in run_METAFlux.
#'
#' @param flux the METAFlux output table
#' @param cell.types a char of cell cluster levels
#' @param exclude specify if neglect the the reactions driven by external_medium, internal_medium, or both.
#' The input should be one of the following: "None", "external_medium", "internal_medium", "Both". The default value is "None".
#' @param METAFlux_lookup use the METAFlux_lookup database to match the reaction ID.
#' @param scale.byflux no longer used (the min-max scaling has been removed), see scale.method.
#' @param scale.method "none" (default): the average flux is not scaled here, but together with the other organ in merge_metabolite.bygroup.
#' "byflux": the release and uptake are divided by the largest release and the largest uptake of this organ, respectively.
#'
#' @return a data frame
#'
#' @importFrom stringr str_split
#' @importFrom forcats fct_drop
#'
#'
#'
#'
#'
#' @import dplyr
#'
#' @export
#'
METAFlux_reformat <- function(flux,
                              cell.types,
                              exclude = "None",
                              METAFlux_lookup = OrganChat::METAFlux_lookup,
                              scale.byflux = NULL,
                              scale.method = NULL){

  if(is.null(cell.types)){ stop("The file 'cell.types' is missing.") }

  if(is.null(exclude)){
    exclude = "None"
  }else if( !exclude %in% c("None", "external_medium", "internal_medium", "Both")){
    stop("The input 'exclude' must be one of the following: 'None', 'external_medium', 'internal_medium', or 'Both'.")
  }

  if(is.null(METAFlux_lookup)){ stop("The file 'METAFlux_lookup' is missing.") }

  # scaling method ('scale.byflux' is not used anymore)
  if(!is.null(scale.byflux)){
    warning("'scale.byflux' is no longer used: the earlier min-max scaling was incorrect and has been removed. ",
            "The flux is returned according to 'scale.method' (default \"none\", not scaled); both organs are ",
            "scaled together in merge_metabolite.bygroup().")
  }
  if(is.null(scale.method)){ scale.method = "none" }
  if( !scale.method %in% c("none", "byflux") ){
    stop("The input 'scale.method' must be either 'none' or 'byflux'.")
  }

  # separate it into two parts: celltype & external_medium
  flux_celltype <- flux[ (startsWith(rownames(flux), "celltype") ) ==TRUE, ]
  flux_exmedium <- flux[ (startsWith(rownames(flux), "external_medium") ) ==TRUE, ]

  # for celltype part, separate it by determining if its an internal_medium or not
  flux_celltype_normal <- flux_celltype[ grepl("internal_medium", rownames(flux_celltype), fixed=TRUE) ==FALSE,  ]
  flux_celltype_inmedium <- flux_celltype[ grepl("internal_medium", rownames(flux_celltype), fixed=TRUE) ==TRUE,  ]

  ##############################################################################
  # for "flux_celltype_normal"
  df <- flux_celltype_normal
  x <- str_split(rownames(df), fixed(" "), n=3)
  cluster <- character(0)
  ReactionID <- character(0)

  for (i in seq_along(x)) {
    cluster <- c(cluster, x[[i]][2])
    ReactionID <- c(ReactionID, x[[i]][3])
  }

  df$cluster <- as.factor(cluster)
  df$ReactionID <- ReactionID
  df$celltype_internal_medium <- rep("FALSE", nrow(df))
  rownames(df) <- seq_along(x)
  # output
  df.normal <- df

  ##############################################################################
  # for "flux_celltype_inmedium"
  df <- flux_celltype_inmedium
  x <- str_split(rownames(df), fixed(" "), n=4)
  cluster <- character(0)
  ReactionID <- character(0)

  for (i in seq_along(x)) {
    cluster <- c(cluster, x[[i]][2])
    ReactionID <- c(ReactionID, x[[i]][4])
  }

  df$cluster <- as.factor(cluster)
  df$ReactionID <- ReactionID
  df$celltype_internal_medium <- rep("TRUE", nrow(df))
  rownames(df) <- seq_along(x)
  # output
  df.inmedium <- df

  ##############################################################################
  # for "flux_exmedium"
  df <- flux_exmedium
  x <- str_split(rownames(df), fixed(" "), n=2)
  cluster <- character(0)
  ReactionID <- character(0)

  for (i in seq_along(x)) {
    cluster <- c(cluster, x[[i]][1])
    ReactionID <- c(ReactionID, x[[i]][2])
  }

  df$cluster <- as.factor(cluster)
  df$ReactionID <- ReactionID
  df$celltype_internal_medium <- rep("FALSE", nrow(df))
  rownames(df) <- seq_along(x)
  # output
  df.exmedium <- df

  ##############################################################################

  if( exclude == "None" ){
    flux_reformatted <- rbind(df.normal, df.inmedium, df.exmedium)
    cluster.levels <- c(cell.types, "external_medium")
  }else if( exclude == "Both" ){
    flux_reformatted <- df.normal
    cluster.levels <- c(cell.types)
  }else if( exclude == "internal_medium" ){
    flux_reformatted <- rbind(df.normal, df.exmedium)
    cluster.levels <- c(cell.types, "external_medium")
  }else if( exclude == "external_medium" ){
    flux_reformatted <- rbind(df.normal, df.inmedium)
    cluster.levels <- c(cell.types)
  }
  # cell type k of METAFlux -> cell.types[k]
  flux_reformatted$cluster <- factor(.oc_metaflux_cluster(flux_reformatted$cluster, cell.types),
                                     levels = cluster.levels)


  # sd & mean
  n_bootstrap = ncol(flux)
  flux_reformatted$Mean <- apply(flux_reformatted[, 1:n_bootstrap], 1, mean)
  flux_reformatted$Std <- apply(flux_reformatted[, 1:n_bootstrap], 1, sd)

  # find the rows that recorded in the "METAFlux_lookup" table
  matched_ID <- METAFlux_lookup$ReactionID[METAFlux_lookup$Status == 1]
  flux_reformatted <- flux_reformatted[ (flux_reformatted$ReactionID %in% matched_ID), ]

  if( scale.method == "byflux" ){
    # release / largest release, uptake / largest uptake (over the cell type rows)
    m = flux_reformatted$Mean
    is.cell = as.character(flux_reformatted$cluster) != "external_medium"
    pos = !is.na(m) & m > 0
    neg = !is.na(m) & m < 0
    m.r = suppressWarnings(max(m[is.cell & pos]))    # -Inf if there is no release
    m.u = suppressWarnings(max(-m[is.cell & neg]))   # -Inf if there is no uptake
    if(is.finite(m.r)){ m[pos] = m[pos]/m.r }
    if(is.finite(m.u)){ m[neg] = m[neg]/m.u }
    flux_reformatted$Mean = m
    flux_output <- flux_reformatted
  }else{
    # average flux, not scaled
    flux_output <- flux_reformatted
  }

  return(flux_output)
}


#' @title Convert the processed METAFlux output for OrganChat analysis
#' @description
#' Match the ReactionID (Metabolite name) to the HMDB ID, construct the data frame (row--metabolites (LS), col--clusters) that is ready
#' to be stored under "OrganChat object - LSdata - organ". A reaction matched to the same HMDB ID more than once
#' (through several names in \code{METAFlux_lookup} or \code{hmdb_dictionary}) is counted once.
#'
#' @param cell.types a char of cell cluster levels
#' @param flux the processed and reformated METAFlux output table
#' @param METAFlux_lookup use the METAFlux_lookup database to match the reaction ID; the copy shipped with
#' the package (\code{METAFlux_lookup}) by default.
#' @param hmdb_dictionary OrganChat-provided database matching "metabolite name" and the HMDB ID;
#' \code{OrganChatDB_hmdb_dictionary}, shipped with the package, by default.
#'
#' @return a data frame
#'
#' @importFrom stats aggregate
#' @importFrom stringr str_split
#' @importFrom forcats fct_drop
#' @import dplyr
#'
#' @export
#'
METAFlux_convert_OrganChat <- function(cell.types,
                                       flux,
                                       METAFlux_lookup = OrganChat::METAFlux_lookup,
                                       hmdb_dictionary = OrganChat::OrganChatDB_hmdb_dictionary){

  if(is.null(cell.types)){ stop("The file 'cell.types' is missing.") }
  if(is.null(METAFlux_lookup)){ stop("The file 'METAFlux_lookup' is missing.") }
  if(is.null(hmdb_dictionary)){ stop("The file 'hmdb_dictionary' is missing.") }

  flux <- flux[ flux$cluster %in% cell.types , c("cluster", "ReactionID", "Mean")]

  # the HMDB IDs of each reaction, matched by the metabolite name (upper/lower case ignored)
  lookup <- data.frame(ReactionID = METAFlux_lookup$ReactionID, Name = tolower(METAFlux_lookup$Name))
  lookup <- lookup[lookup$ReactionID %in% flux$ReactionID, ]
  dict <- data.frame(ID = hmdb_dictionary$ID, Name = tolower(hmdb_dictionary$Name))
  dict <- dict[dict$Name %in% lookup$Name, ]
  reaction.ID <- left_join(lookup, dict, by = join_by(Name), relationship = "many-to-many")
  # a reaction matched to the same HMDB ID more than once (through several names) is counted once
  reaction.ID <- unique(reaction.ID[ , c("ReactionID", "ID")])

  flux <- left_join(flux, reaction.ID, by = join_by(ReactionID), relationship = "many-to-many")
  flux_output <- data.frame(Metabolite = flux$ID, Value = flux$Mean, Cluster = flux$cluster)
  flux_output <- aggregate(flux_output$Value, by = list(flux_output$Metabolite, flux_output$Cluster), sum)
  colnames(flux_output) <- c("Metabolite", "Cluster", "Value")

  # check if the Number of metabolites between clusters are equal
  if( length(unique(flux_output$Cluster))!=length(cell.types) ){
    stop("The number of clusters in the flux data is not equal to the number of cell.types.")
  }

  flux_output$Cluster <- factor(flux_output$Cluster, levels = cell.types)
  # a metabolite missing in a cluster has no flux there (0 below)
  missing = any(table(flux_output$Metabolite) != length(cell.types))
  if(missing){
    warning("Some metabolites are missing in some clusters, their flux is set to 0 there.")
  }

  LS.df = data.frame(LS = unique(flux_output$Metabolite))
  for (i in 1:length(cell.types)) {
    LS.new = data.frame( LS = flux_output$Metabolite[flux_output$Cluster == cell.types[i]],
                         Value = flux_output$Value[flux_output$Cluster == cell.types[i]])
    colnames(LS.new)[2] = cell.types[i]
    LS.df = left_join(LS.df, LS.new, join_by(LS), relationship = "many-to-many")
  }

  rownames(LS.df) = LS.df$LS
  LS.df = LS.df[ , 2:ncol(LS.df), drop = FALSE]
  if(missing){
    LS.df[is.na(LS.df)] = 0
  }

  return(LS.df)
}



