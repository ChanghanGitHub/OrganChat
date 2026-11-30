# Tests of the network centrality module (R/OrganChat_centrality.R) on small networks with known answers.

measures <- function(W, organ = rep("A", nrow(W))) {
  OrganChat:::.oc_cent_measures(W, same = outer(organ, organ, "=="), organ.idx = as.integer(factor(organ)))
}

test_that("information centrality equals n / sum of effective resistances (Stephenson & Zelen)", {
  set.seed(1)
  for (r in 1:50) {
    n <- sample(3:12, 1)
    W <- matrix(rexp(n * n) * (runif(n * n) < 0.5), n, n)
    A <- W + t(W); diag(A) <- 0
    memb <- igraph::components(igraph::graph_from_adjacency_matrix((A > 0) * 1, mode = "undirected"))$membership
    ref <- numeric(n)
    for (cc in unique(memb)) {
      idx <- which(memb == cc); m <- length(idx)
      if (m < 2) next
      L <- diag(rowSums(A[idx, idx, drop = FALSE]), m) - A[idx, idx, drop = FALSE]
      Lp <- solve(L + 1 / m) - 1 / m                      # pseudo-inverse of a connected Laplacian
      ref[idx] <- m / rowSums(outer(diag(Lp), diag(Lp), "+") - 2 * Lp)
    }
    expect_equal(OrganChat:::.oc_cent_info(W), ref, tolerance = 1e-8)
  }
  W <- matrix(0, 3, 3); W[1, 2] <- 1; W[2, 3] <- 1     # path a - b - c
  expect_equal(OrganChat:::.oc_cent_info(W), c(1, 1.5, 1))
})

test_that("degrees and betweenness equal igraph's", {
  set.seed(2)
  for (r in 1:50) {
    n <- sample(3:12, 1)
    W <- matrix(rexp(n * n) * (runif(n * n) < 0.5), n, n)
    M <- measures(W)
    g <- igraph::graph_from_adjacency_matrix(W, mode = "directed", weighted = TRUE, diag = TRUE)
    expect_equal(unname(M[, "outdeg"]), unname(igraph::strength(g, mode = "out")))
    expect_equal(unname(M[, "indeg"]), unname(igraph::strength(g, mode = "in")))
    Wd <- W; diag(Wd) <- 0
    g2 <- igraph::graph_from_adjacency_matrix(Wd, mode = "directed", weighted = TRUE)
    if (igraph::ecount(g2) > 0) {
      expect_equal(unname(M[, "betweenness"]), as.numeric(igraph::betweenness(g2, weights = 1 / igraph::E(g2)$weight)))
    }
  }
  W <- matrix(0, 3, 3); W[1, 2] <- 1; W[2, 3] <- 1
  expect_equal(unname(measures(W)[, "betweenness"]), c(0, 1, 0))
})

test_that("organ-level measures are computed as defined", {
  W <- matrix(1:16, 4, 4)                                # W[i, j]: sender i -> receiver j
  M <- measures(W, organ = c("A", "A", "B", "B"))
  expect_equal(unname(M[, "out.inter"]), c(22, 24, 10, 12))
  expect_equal(unname(M[, "out.intra"] + M[, "out.inter"]), unname(M[, "outdeg"]))
  expect_equal(unname(M[, "broadcast.index"]), c(22/28, 24/32, 10/36, 12/40))
  expect_equal(unname(M[, "organ.out.share"]), c(22/46, 24/46, 10/22, 12/22))
  expect_equal(sum(M[, "out.share"]), 1)
})

test_that("molecular layer: flow share and essentiality", {
  rs <- data.frame(Path = c("L1*R1*T1*G1", "L1*R2*T1*G1", "L2*R1*T2*G2", "L2*R1*T2*G3"),
                   LS = c("L1", "L1", "L2", "L2"), Receptor = c("R1", "R2", "R1", "R1"),
                   SE = c("T1", "T1", "T2", "T2"), Target = c("G1", "G1", "G2", "G3"), w = c(1, 3, 2, 4))
  m <- OrganChat:::.oc_molecule_layer(rs)
  get <- function(mol, col) m[[col]][m$molecule == mol]
  expect_equal(get("R1", "flow.share"), 0.7)
  expect_equal(get("R1", "essentiality"), 0.6)          # L1 -> G1 can bypass R1 through R2
  expect_equal(get("R2", "essentiality"), 0)
  expect_equal(get("T1", "essentiality"), 0.4)
  expect_true(all(m$essentiality[m$layer %in% c("Receptor", "SE")] <= m$flow.share[m$layer %in% c("Receptor", "SE")] + 1e-12))
})

test_that("change statistics: interval and two-sided bootstrap p-value", {
  D <- rbind(seq(1, 10, length.out = 99), seq(-5, 5, length.out = 99))
  st <- OrganChat:::.oc_delta_stats(D, c(0.025, 0.975))
  expect_equal(unname(st[1, "pval"]), 2 / 100)          # all replicate changes > 0
  expect_true(st[2, "pval"] > 0.9)                       # centred on 0
})

test_that("OC_net_centrality never runs the bootstrap again", {
  called <- unique(c(all.names(body(OC_net_centrality)), all.names(body(OrganChat:::.oc_cent_stream)),
                     all.names(body(OC_centrality_compare))))
  expect_false(any(c("cal_netchat_ecdf_pvalue", "cal_netchat_bootstrap", "sample", "sample.int") %in% called))
})
