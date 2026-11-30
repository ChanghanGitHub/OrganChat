# Tests of the LS scaling (2026-11): merge_metabolite.bygroup(), cal_scRNA.bygroup(),
# CA_ versions and METAFlux_reformat(). Toy data only.

toy_oc <- function(CA = FALSE) {
  set.seed(1)
  mk <- function(genes, n, max.expr) {
    m <- matrix(round(runif(length(genes) * n, 0, max.expr), 2), nrow = length(genes),
                dimnames = list(genes, paste0(sample(1e6, 1), "_c", 1:n)))
    Matrix::Matrix(m, sparse = TRUE)
  }
  genes <- c("LS1", "LS2", "R1", "TF1", "T1", "G1")
  d1 <- mk(genes, 40, 4); d2 <- mk(genes, 40, 8)
  d1["LS1", ] <- 2; d2["LS1", ] <- 2                   # same expression in both organs
  id <- function(d) setNames(factor(rep(c("A", "B"), each = ncol(d) / 2)), colnames(d))
  if (!CA) {
    return(suppressWarnings(create_OrganChat(list(d1, d2), organs = c("o1", "o2"), idents.list = list(id(d1), id(d2)))))
  }
  cond <- function(d) setNames(factor(rep(c("S", "H", "S", "H"), each = ncol(d) / 4)), colnames(d))
  suppressWarnings(create_OrganChat(list(d1, d2), organs = c("o1", "o2"), idents.list = list(id(d1), id(d2)),
                                    ComparisonAnalysis = TRUE, conditions = c("S", "H"),
                                    conditions.list = list(cond(d1), cond(d2))))
}
toy_DB <- list(data.frame(from = c("LS1", "LS2"), to = "R1"))

test_that("flux: release and uptake scaled separately, one denominator for both organs", {
  f1 <- data.frame(A = c(4, 1, -5, 0), B = c(-0.001, 2, 0.5, 0), row.names = paste0("HMDB", 1:4))
  f2 <- data.frame(A = c(2, -1, 0.5, 0), B = c(0.5, -2.5, 1, 0), row.names = paste0("HMDB", 1:4))
  oc <- merge_metabolite.bygroup(toy_oc(), list(f1, f2), type = "flux", scale.max = 10)
  v1 <- as.matrix(oc@LSdata[[1]]$o1[, c("A", "B")]); v2 <- as.matrix(oc@LSdata[[1]]$o2[, c("A", "B")])
  raw <- c(as.matrix(f1), as.matrix(f2)); new <- c(v1, v2)
  expect_equal(new[raw > 0], raw[raw > 0] / 4 * 10)
  expect_equal(new[raw < 0], raw[raw < 0] / 5 * 10)      # largest uptake -> -10, order kept
  expect_true(all(new[raw == 0] == 0))
  expect_equal(range(new), c(-10, 10))
  # amount data: x / max|x| * 10
  oca <- merge_metabolite.bygroup(toy_oc(), list(abs(f1), abs(f2)), type = "amount", scale.max = 10)
  expect_equal(as.matrix(oca@LSdata[[1]]$o1[, c("A", "B")]), as.matrix(abs(f1)) / 5 * 10)
  # the old-denominator option is gone
  expect_error(merge_metabolite.bygroup(toy_oc(), list(f1, f2), type = "flux", flux.by.direction = FALSE))
})

test_that("RNA LS: one denominator for both organs; DGdata not scaled", {
  oc <- cal_scRNA.bygroup(toy_oc(), DB = toy_DB, scale.max = 10)
  M <- max(sapply(oc@DGdata[[1]], function(d) max(as.matrix(d))))
  for (o in c("o1", "o2")) {
    expect_equal(as.matrix(oc@LSdata[[1]][[o]][, c("A", "B")]),
                 as.matrix(oc@DGdata[[1]][[o]][c("LS1", "LS2"), c("A", "B")]) / M * 10)
  }
  # same expression in both organs -> same LS value, i.e. no gradient
  expect_equal(unlist(oc@LSdata[[1]]$o1["LS1", c("A", "B")]), unlist(oc@LSdata[[1]]$o2["LS1", c("A", "B")]))
  # DGdata keep the mean expression (not scaled); the old per-organ option is gone
  M1 <- max(as.matrix(oc@DGdata[[1]]$o1)); M2 <- max(as.matrix(oc@DGdata[[1]]$o2))
  expect_true(M1 != M2)                                      # per-organ scaling would have given a gradient
  expect_error(cal_scRNA.bygroup(toy_oc(), DB = toy_DB, scale.joint = FALSE))
  ocd <- cal_scRNA.bygroup(toy_oc(), DB = toy_DB, scale.max = 10, scale.DG = TRUE)
  expect_equal(as.matrix(ocd@DGdata[[1]]$o2), as.matrix(oc@DGdata[[1]]$o2) / M * 10)
})

test_that("CAOC: one denominator over both organs and both conditions", {
  oc <- CA_cal_scRNA.bygroup(toy_oc(CA = TRUE), DB = toy_DB, scale.max = 10)
  M <- max(sapply(c(oc@DGdata[[1]], oc@DGdata[[2]]), function(d) max(as.matrix(d))))
  for (i in 1:2) for (o in c("o1", "o2")) {
    expect_equal(as.matrix(oc@LSdata[[i]][[o]][, c("A", "B")]),
                 as.matrix(oc@DGdata[[i]][[o]][c("LS1", "LS2"), c("A", "B")]) / M * 10)
  }
  f <- function(s) list(data.frame(A = c(s, -1), B = c(1, -2), row.names = c("H1", "H2")),
                        data.frame(A = c(1, -3 * s), B = c(0, 1), row.names = c("H1", "H2")))
  oc <- CA_merge_metabolite.bygroup(toy_oc(CA = TRUE), f(2), f(1), type = "flux", scale.max = 10)
  all.v <- unlist(lapply(c(oc@LSdata[[1]], oc@LSdata[[2]]), function(d) as.matrix(d[, c("A", "B")])))
  expect_equal(range(all.v), c(-10, 10))
  expect_equal(oc@LSdata[[2]]$o1["H1", "A"], 1 / 2 * 10)   # condition 2 keeps its smaller release
})

test_that("METAFlux_reformat: no scaling by default; byflux keeps the uptake order; scale.byflux ignored", {
  rx <- head(METAFlux_lookup$ReactionID[METAFlux_lookup$Status == 1], 6)
  rn <- c(as.vector(outer(c("1", "2"), rx, function(k, r) paste("celltype", k, r))),
          paste("celltype", c("1", "2"), "internal_medium", rx[1]), paste("external_medium", rx))
  set.seed(4)
  flux <- as.data.frame(matrix(rep(c(-5, -1, -1e-6, 1e-6, 1, 3, 2, -2, 0.5, -0.5, 4, -4, 0.2, -0.2, rnorm(6, 0, 20)), 3) +
                                 rnorm(20 * 3, 0, 1e-9), nrow = 20, dimnames = list(rn, paste0("b", 1:3))))
  n0 <- METAFlux_reformat(flux, c("A", "B"), METAFlux_lookup = METAFlux_lookup)
  expect_equal(sort(n0$Mean), sort(unname(rowMeans(flux))))   # average flux, not scaled
  nb <- METAFlux_reformat(flux, c("A", "B"), METAFlux_lookup = METAFlux_lookup, scale.method = "byflux")
  cell <- as.character(nb$cluster) != "external_medium"
  expect_equal(range(nb$Mean[cell]), c(-1, 1))
  expect_equal(rank(nb$Mean), rank(n0$Mean))                 # order (and sign) kept
  # the earlier min-max scaling is gone: scale.byflux only gives a warning and is ignored
  expect_warning(lg <- METAFlux_reformat(flux, c("A", "B"), METAFlux_lookup = METAFlux_lookup, scale.byflux = TRUE))
  expect_identical(lg, n0)
  expect_error(METAFlux_reformat(flux, c("A", "B"), METAFlux_lookup = METAFlux_lookup, scale.method = "legacy"))
})

test_that("cal_scMeta: organs given together share the denominators", {
  oc <- toy_oc()
  d <- oc@data.list; id <- oc@idents.list
  met <- function(m, shift) { m <- as.matrix(m[c("LS1", "R1", "G1"), ]) - shift; rownames(m) <- c("HMDB1", "HMDB2", "HMDB3"); m }
  m1 <- met(d[[1]], 0); m2 <- met(d[[2]], 0)
  a <- cal_scMeta.bygroup(toy_oc(), list(o1 = m1, o2 = m2), idents = list(id[[1]], id[[2]]), type = "amount")
  v <- c(as.matrix(a@LSdata[[1]]$o1[, c("A", "B")]), as.matrix(a@LSdata[[1]]$o2[, c("A", "B")]))
  expect_equal(max(v), 10)
  # HMDB1 has the same value (2) in both organs -> same scaled value, no gradient
  expect_equal(unlist(a@LSdata[[1]]$o1["HMDB1", c("A", "B")]), unlist(a@LSdata[[1]]$o2["HMDB1", c("A", "B")]))
  # flux: release and uptake scaled separately, signs kept
  f <- cal_scMeta.bygroup(toy_oc(), list(o1 = met(d[[1]], 2), o2 = met(d[[2]], 3)), idents = list(id[[1]], id[[2]]),
                          mean_method = "mean", type = "flux")
  fv <- c(as.matrix(f@LSdata[[1]]$o1[, c("A", "B")]), as.matrix(f@LSdata[[1]]$o2[, c("A", "B")]))
  expect_equal(range(fv), c(-10, 10))
  # one organ only: allowed, with a warning
  expect_warning(cal_scMeta.bygroup(toy_oc(), m1, organ.name = "o1", idents = id[[1]]), "only")
})

test_that("METAFlux_reformat: cell type k is labelled cell.types[k], also with 10 or more cell types", {
  rx <- head(METAFlux_lookup$ReactionID[METAFlux_lookup$Status == 1], 3)
  K <- 12
  rn <- c(as.vector(t(outer(as.character(1:K), rx, function(k, r) paste("celltype", k, r)))),
          paste("celltype", 1:K, "internal_medium", rx[1]), paste("external_medium", rx))
  k <- suppressWarnings(as.integer(sub("^celltype ([0-9]+) .*", "\\1", rn))); k[is.na(k)] <- 0
  flux <- as.data.frame(matrix(rep(k * 100 + 1, 2), ncol = 2, dimnames = list(rn, c("b1", "b2"))))
  ct <- sprintf("CT%02d", 1:K)
  f <- METAFlux_reformat(flux, ct, METAFlux_lookup = METAFlux_lookup)
  cell <- f$cluster != "external_medium"
  expect_equal(as.character(f$cluster[cell]), ct[(f$Mean[cell] - 1) / 100])
  expect_equal(levels(f$cluster), c(ct, "external_medium"))
  expect_error(METAFlux_reformat(flux, ct[1:10], METAFlux_lookup = METAFlux_lookup))
})

test_that("LSdata eCDF uses only the LS taken from LSdata (not the gene-LS rows)", {
  oc <- toy_oc()
  lsd <- data.frame(A = c(5, 1, 3), B = c(2, 4, 9), Type = c("flux", "flux", "amount"),
                    row.names = c("HMDB1", "HMDB2", "LS1"))       # LS1 is a gene (in the expression matrix)
  oc@LSdata[[1]]$o1 <- lsd
  e1 <- OrganChat:::.oc_ls_ecdfs(oc, o = 1, con.layer = 1, LS.all = c("HMDB1", "HMDB2", "LS1"), verbose = FALSE)
  m1 <- as.matrix(e1$LSdata)
  expect_setequal(rownames(m1), c("HMDB1", "HMDB2"))
  # changing the (unused) gene-LS row does not change the metabolite eCDF
  oc@LSdata[[1]]$o1["LS1", c("A", "B")] <- c(100, 0.01)
  e2 <- OrganChat:::.oc_ls_ecdfs(oc, o = 1, con.layer = 1, LS.all = c("HMDB1", "HMDB2", "LS1"), verbose = FALSE)
  expect_identical(as.matrix(e2$LSdata), m1)
  # the gene LS is still available from the expression matrix
  expect_true("LS1" %in% rownames(as.matrix(e1$RNA)))
})
