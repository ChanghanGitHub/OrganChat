# Tests of the specificity module (R/OrganChat_specificity.R): pooling and testing.

brute <- function(M) {          # probability = share of pooled values strictly smaller
  v <- as.vector(M)
  matrix(vapply(v, function(x) sum(v < x), numeric(1)) / length(v), nrow = nrow(M), dimnames = dimnames(M))
}

test_that("pooled probability follows its definition", {
  set.seed(2)
  M <- matrix(round(runif(5 * 40), 3), nrow = 5, dimnames = list(paste0("S", 1:5), NULL))
  pr <- OrganChat:::.oc_pool_probability(M)
  expect_equal(unname(pr$P), unname(brute(M)))
  expect_equal(min(pr$P), 0)
  expect_equal(max(pr$P), (length(M) - 1) / length(M))
  expect_false(is.unsorted(as.vector(pr$P)[order(as.vector(M))]))          # higher value, higher probability
  expect_equal(pr$p, (1 + rowSums(pr$P <= 0.5)) / (ncol(M) + 1))           # p-value definition
})

test_that("ties share a probability and a p-value", {
  set.seed(3)
  M <- matrix(round(runif(4 * 30), 2), nrow = 4, dimnames = list(paste0("S", 1:4), NULL))
  M[2, ] <- M[1, ]
  pr <- OrganChat:::.oc_pool_probability(M)
  expect_identical(pr$P[1, ], pr$P[2, ])
  expect_identical(unname(pr$p[1]), unname(pr$p[2]))
  expect_equal(unname(pr$P), unname(brute(M)))
})

test_that("degenerate and extreme pools", {
  set.seed(4)
  expect_lt(abs(OrganChat:::.oc_pool_probability(matrix(rnorm(1000), nrow = 1))$p - 0.5), 0.002)  # one sender: p ~ 0.5
  pd <- OrganChat:::.oc_pool_probability(rbind(A = rep(10, 200), B = rep(1, 200), C = rep(2, 200)))
  expect_equal(unname(pd$p["A"]), 1 / 201)                                   # dominant sender hits the floor
  expect_equal(unname(pd$p["B"]), 1)
})

test_that("calls of a pool", {
  call <- OrganChat:::.oc_spec_call
  expect_identical(call(1, 1, 0.5, 0.5, 0.05), "exclusive")
  expect_identical(call(1, NA, NA, NA, 0.05), "exclusive")
  expect_identical(call(3, 2, 0.001, 0.001, 0.05), "")                       # not the leader
  expect_identical(call(3, 1, 0.001, 0.01, 0.05), "dominant (adj. p)")
  expect_identical(call(3, 1, 0.01, 0.2, 0.05), "dominant (raw p)")
  expect_identical(call(3, 1, 0.2, 0.5, 0.05), "not specific")
})

test_that("the specificity functions do not write into object@net", {
  for (f in c("cal_netchat_ecdf_bootstrap", "cal_netchat_boot_probability", "OC_celltype_specificity")) {
    code <- paste(deparse(body(get(f, envir = asNamespace("OrganChat")))), collapse = "\n")
    expect_false(grepl("object@net\\[\\[[^]]*\\]\\][^\\n]*<-", code), info = f)
  }
})

test_that("comparison-analysis helpers", {
  stk <- OrganChat:::.oc_spec_stack
  a <- data.frame(x = 1:2, y = c("a", "b")); b <- data.frame(x = 3L, y = "c")
  expect_identical(stk(list(single = a)), a)                                 # single condition: unchanged
  s <- stk(list(Sick = a, Healthy = b))
  expect_identical(names(s), c("condition", "x", "y"))
  expect_identical(s$condition, c("Sick", "Sick", "Healthy"))
  expect_identical(nrow(stk(list(Sick = a, Healthy = data.frame()))), 2L)   # empty tables are skipped
  expect_identical(OrganChat:::.oc_fmt_num(c(0.0004, 0.02, NA)), c("<0.001", "0.020", ""))
  expect_error(OrganChat:::.oc_spec_list(list()), "No specificity result")
  oc <- methods::new("OrganChat", organs = c("A", "B"), conditions = character(0))
  expect_error(OrganChat:::.oc_CA_single(oc, 1), "comparison")
})

test_that("name-keyed seeds depend on names only", {
  nk <- OrganChat:::.oc_name_key
  expect_identical(nk("muscle"), nk("muscle"))
  expect_false(identical(nk("muscle"), nk("joint")))
  expect_false(identical(nk("T cells"), nk("B cells")))
  expect_true(is.integer(nk("Mesenchymal progenitors")))
})
