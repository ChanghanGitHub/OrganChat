# Organs with ONE cell group (2026-11): every step must keep data frames (drop = FALSE) and
# cell-group pairs without pathways (stored as list()) must not stop the workflow.

one_setup <- function() {
  set.seed(1)
  genes <- c("Lsig", "Rec1", "Tf1", "Tg1", paste0("G", 1:6))
  mk <- function(groups, n, prefix) {
    cells <- paste0(prefix, seq_len(length(groups) * n))
    m <- matrix(round(rexp(length(genes) * length(cells), 1), 3), length(genes), dimnames = list(genes, cells))
    m["Lsig", ] <- m["Lsig", ] + 2
    list(m = Matrix::Matrix(m, sparse = TRUE), id = setNames(factor(rep(groups, each = n)), cells),
         cl = setNames(factor(rep(c("S", "H"), length.out = length(cells))), cells))
  }
  list(A = mk("Pit", 40, "a"), B = mk(c("B1", "B2"), 40, "b"), C = mk(c("C1", "C2"), 40, "c"),
       DB = list(data.frame(from = c("Lsig", "HMDB0000001"), to = "Rec1", category = c("hormone_peptide", "metabolite"),
                            id = c("Gene_symbol", "HMDB")),
                 data.frame(from = "Rec1", to = "Tf1"), data.frame(from = "Tf1", to = "Tg1")),
       dict = data.frame(ID = "HMDB0000001", Name = "toy"))
}
one_flux <- function(cols, v) as.data.frame(matrix(v, 1, length(cols), dimnames = list("HMDB0000001", cols)))

test_that("single condition: an organ with one cell group runs through the workflow", {
  s <- one_setup()
  oc <- suppressWarnings(create_OrganChat(list(s$A$m, s$B$m), organs = c("A", "B"), idents.list = list(s$A$id, s$B$id)))
  oc <- merge_metabolite.bygroup(oc, list(one_flux("Pit", 3), one_flux(c("B1", "B2"), c(-1, -2))), type = "flux")
  oc <- cal_scRNA.bygroup(oc, DB = s$DB)
  expect_true(is.data.frame(oc@LSdata[[1]]$A))
  expect_true(all(c("Lsig", "HMDB0000001") %in% rownames(oc@LSdata[[1]]$A)))
  expect_identical(colnames(oc@LSdata[[1]]$A), c("Pit", "Type"))
  oc <- OCnet0_infer(oc, DB = s$DB, hmdb_dictionary = s$dict)
  oc <- filter_OCnet0(oc, cutoff_value = c(0, 0, 0, 0))
  expect_true(any(vapply(oc@net[[1]]$backward, function(d) !is.data.frame(d), logical(1))))   # empty pairs exist
  expect_no_error(oc <- cal_netchat_prob(oc, K = 0.5, N = 2))
  expect_true(all(vapply(oc@net[[1]]$forward, function(d) "chatP" %in% names(d), logical(1))))
})

test_that("comparison and multi-organ: one cell group and empty pairs do not stop the analysis", {
  s <- one_setup()
  ca <- suppressWarnings(create_OrganChat(list(s$A$m, s$B$m), organs = c("A", "B"), idents.list = list(s$A$id, s$B$id),
                                          ComparisonAnalysis = TRUE, conditions = c("S", "H"),
                                          conditions.list = list(s$A$cl, s$B$cl)))
  ca <- CA_merge_metabolite.bygroup(ca, list(one_flux("Pit", 3), one_flux(c("B1", "B2"), c(-1, -2))),
                                    list(one_flux("Pit", 2), one_flux(c("B1", "B2"), c(-1, -3))), type = "flux")
  expect_true(is.data.frame(ca@LSdata[[1]]$A) && "HMDB0000001" %in% rownames(ca@LSdata[[1]]$A))
  ca <- CA_cal_scRNA.bygroup(ca, DB = s$DB)
  ca <- CA_net0_infer(ca, DB = s$DB, hmdb_dictionary = s$dict)
  expect_no_error(ca <- suppressWarnings(suppressMessages(CA_net_analysis(ca, K = 0.5, N = 2, R = 20, CA_cutoff_value = c(0, 0, 0, 0), seed = 1))))
  expect_no_error(ca <- DEpath_table(ca))
  mo <- suppressWarnings(create_OrganChat(list(s$A$m, s$B$m, s$C$m), organs = c("A", "B", "C"),
                                          idents.list = list(s$A$id, s$B$id, s$C$id), ComparisonAnalysis = TRUE,
                                          conditions = c("S", "H"), conditions.list = list(s$A$cl, s$B$cl, s$C$cl)))
  f3 <- list(one_flux("Pit", 3), one_flux(c("B1", "B2"), c(-1, -2)), one_flux(c("C1", "C2"), c(1, -1)))
  mo <- MO_merge_metabolite.bygroup(mo, f3, f3, type = "flux")
  mo <- MO_cal_scRNA.bygroup(mo, DB = s$DB)
  expect_true(is.data.frame(mo@LSdata[[1]]$A) && "Lsig" %in% rownames(mo@LSdata[[1]]$A))
  expect_no_error(suppressWarnings(suppressMessages(capture.output(
    MO_pairwise_analysis(mo, DB = s$DB, K = 0.5, N = 2, R = 20, CA_cutoff_value = c(0, 0, 0, 0), seed = 1)))))
})

test_that("METAFlux helpers with one cell type", {
  rx <- head(METAFlux_lookup$ReactionID[METAFlux_lookup$Status == 1], 5)
  mf <- as.data.frame(matrix(rep(c(1, -2, 3, -4, 5, 0.5, 1, 2, -1, 1), 2), ncol = 2,
                             dimnames = list(c(paste("celltype 1", rx), paste("external_medium", rx)), c("b1", "b2"))))
  mf <- rbind(mf, data.frame(b1 = 0.1, b2 = 0.1, row.names = paste("celltype 1 internal_medium", rx[1])))
  cv <- METAFlux_convert_OrganChat("Pit", METAFlux_reformat(mf, "Pit", METAFlux_lookup = METAFlux_lookup))
  expect_true(is.data.frame(cv))
  expect_identical(colnames(cv), "Pit")
  expect_true(all(grepl("^HMDB", rownames(cv))))
  # run_METAFlux: the cell fraction of a single cell type is 1 (it was NA); METAFlux steps are mocked
  seu <- SeuratObject::CreateSeuratObject(counts = Matrix::Matrix(matrix(1, 3, 4, dimnames = list(paste0("g", 1:3), paste0("c", 1:4))), sparse = TRUE))
  seu$Type <- factor(rep("Pit", 4))
  local_mocked_bindings(calculate_avg_exp_Updated = function(...) matrix(1), .package = "OrganChat")
  assign("calculate_reaction_score", function(data) data, envir = globalenv())
  assign("compute_sc_flux", function(num_cell, fraction, fluxscore, medium) list(num_cell = num_cell, fraction = fraction), envir = globalenv())
  r <- run_METAFlux(seu, myident = "Type", n_bootstrap = 2, seed = 1, medium = NULL)
  expect_equal(r$num_cell, 1)
  expect_equal(as.numeric(r$fraction), 1)
  seu$Type <- factor(c("P1", "P1", "P1", "P2"))
  r <- run_METAFlux(seu, myident = "Type", n_bootstrap = 2, seed = 1, medium = NULL)
  expect_equal(as.numeric(r$fraction), c(0.75, 0.25))
  rm(list = c("calculate_reaction_score", "compute_sc_flux"), envir = globalenv())
})
