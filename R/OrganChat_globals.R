# Package-level declarations.

# readr is attached with OrganChat (Depends) so that tutorials can use read_csv() directly;
# importing one function records the dependency in NAMESPACE.
#' @importFrom readr read_csv
NULL

# column names used inside data.table expressions
utils::globalVariables(c(".SD"))
