# Datasets shipped with OrganChat (data/*.rda, lazy-loaded: available after library(OrganChat),
# read into memory the first time they are used).
#
# The numbers of rows below are those of the versions shipped with OrganChat 0.1.3 (OrganChatDB of
# 2026-10-21, hmdb dictionary of 2024-01-29, METAFlux lookup of 2024-01-31). Update them by hand if
# the files in data/ are replaced.
#
#' @title OrganChatDB for mouse
#' @description The three layers of the mouse OrganChatDB, as the list that the \code{DB} argument of
#' \code{\link{OCnet0_infer}}, \code{\link{cal_scRNA.bygroup}}, \code{\link{CA_net0_infer}},
#' \code{\link{MO_pairwise_analysis}} and the other inference functions expects (the default of
#' \code{DB}).
#' @format a list of three data frames:
#' \describe{
#'   \item{\code{[[1]]} LS-R layer}{2,238 rows: \code{from} (LS), \code{to} (receptor), \code{category}
#'   (metabolite, hormone_peptide, hormone_nonpeptide, cytokines), \code{id} and two more columns;}
#'   \item{\code{[[2]]} R-SE layer}{3,563,093 rows: \code{from} (receptor), \code{to} (signaling effector) and two more columns;}
#'   \item{\code{[[3]]} SE-T layer}{4,196,999 rows: \code{from} (signaling effector), \code{to} (target) and two more columns.}
#' }
#' Same content as \code{LSR_layer1_mouse}, \code{RSE_layer2_mouse}, \code{SET_layer3_mouse} in
#' \code{Tutorial_data}.
#' @examples
#' \dontrun{
#' OC <- OCnet0_infer(OC, DB = OrganChatDB_mouse, target = targets)
#' }
"OrganChatDB_mouse"

#' @title OrganChatDB for human
#' @description The three layers of the human OrganChatDB (LS-R, R-SE, SE-T), in the same format as
#' \code{\link{OrganChatDB_mouse}}. Pass it as \code{DB = OrganChatDB_human} for human data.
#' @format a list of three data frames with 2,138, 3,923,144 and 4,688,278 rows.
#' Same content as \code{LSR_layer1_human}, \code{RSE_layer2_human}, \code{SET_layer3_human}.
"OrganChatDB_human"

#' @title Metabolite name - HMDB ID dictionary
#' @description 1,412,559 metabolite synonyms for 217,920 HMDB IDs from the Human Metabolome Database
#' (2024-01-29), used to name metabolite LS (default \code{hmdb_dictionary} of
#' \code{\link{OCnet0_infer}} and \code{\link{CA_net0_infer}}).
#' @format a tibble with two columns: the HMDB ID and the metabolite name.
"OrganChatDB_hmdb_dictionary"

#' @title METAFlux reaction lookup table
#' @description Lookup table (2024-01-31) matching METAFlux reaction IDs to metabolites, used by
#' \code{\link{METAFlux_convert_OrganChat}} and \code{\link{METAFlux_reformat}} (their default).
#' @format a tibble with 1,648 rows and 4 columns, including \code{ReactionID} and \code{Status}.
"METAFlux_lookup"
