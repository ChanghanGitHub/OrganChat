# Tests of the LS-R module (R/OrganChat_LSR.R): LS-receptor pairs and their signaling probability.

# A small two-organ data set: organ A (groups a1, a2), organ B (groups b1, b2).
# DB: LS "M1" (a metabolite, flux) and "L1" (a gene) bind the receptors "R1", "R2", "R3";
# only R1 has a downstream effector (R1 -> E1 -> T1); "L1" -> "L1" (LS = receptor) must be dropped.
lsr_toy <- function(comparison = FALSE) {
  genes <- c("L1", "R1", "R2", "R3", "E1", "T1")
  mk <- function(n, seed, prefix) {
    set.seed(seed)
    m <- matrix(rpois(length(genes) * n, 3), nrow = length(genes), dimnames = list(genes, paste0(prefix, seq_len(n))))
    Matrix::Matrix(m, sparse = TRUE)
  }
  dA <- mk(40, 1, "A"); dB <- mk(40, 2, "B")
  iA <- factor(rep(c("a1", "a2"), each = 20)); names(iA) <- colnames(dA)
  iB <- factor(rep(c("b1", "b2"), each = 20)); names(iB) <- colnames(dB)
  DB <- list(
    data.frame(from = c("M1", "M1", "L1", "L1", "L1"), to = c("R1", "R2", "R1", "R3", "L1"),
               category = c("metabolite", "metabolite", "cytokine", "cytokine", "cytokine"),
               source = "test", path = "x", id = c("HMDB1", "HMDB1", "Gene_symbol", "Gene_symbol", "Gene_symbol")),
    data.frame(from = "R1", to = "E1"),
    data.frame(from = "E1", to = "T1"))
  flux1 <- list(data.frame(a1 = 2, a2 = -1, row.names = "M1"), data.frame(b1 = -3, b2 = 1, row.names = "M1"))
  flux2 <- list(data.frame(a1 = 1, a2 = 2, row.names = "M1"), data.frame(b1 = -1, b2 = -2, row.names = "M1"))
  if (!comparison) {
    obj <- suppressMessages(create_OrganChat(list(dA, dB), organs = c("A", "B"), idents.list = list(iA, iB)))
    obj <- merge_metabolite.bygroup(obj, metabolitedata.list = flux1, type = "flux", scale.max = 10)
    obj <- cal_scRNA.bygroup(obj, DB = DB, scale.max = 10)
  } else {
    cA <- factor(rep(c("X", "Y"), 20)); names(cA) <- colnames(dA)
    cB <- factor(rep(c("X", "Y"), 20)); names(cB) <- colnames(dB)
    obj <- suppressMessages(create_OrganChat(list(dA, dB), organs = c("A", "B"), idents.list = list(iA, iB),
                                             ComparisonAnalysis = TRUE, conditions = c("X", "Y"),
                                             conditions.list = list(cA, cB)))
    obj <- CA_merge_metabolite.bygroup(obj, flux1, flux2, type = "flux", scale.max = 10)
    obj <- CA_cal_scRNA.bygroup(obj, DB = DB, scale.max = 10)
  }
  list(obj = obj, DB = DB)
}

hill1 <- function(ls, r, K, N) { x <- pmax(ls, 0) * r; x^N / (x^N + K^N) }

test_that("LS-R pairs use all receptors of the first layer and follow the Hill model", {
  toy <- lsr_toy()
  obj <- OC_LSR_prob(toy$obj, DB = toy$DB, K = 0.5, N = 2, verbose = FALSE)
  cand <- obj@options$LSR$candidates
  expect_setequal(cand$Path, c("M1*R1", "M1*R2", "L1*R1", "L1*R3"))   # R2, R3 have no downstream; L1*L1 dropped
  tab <- Export_LSR_table(obj)
  expect_false(is.unsorted(-tab$chatP_LSR))
  expect_equal(tab$chatP_LSR, hill1(tab$LS.value, tab$Receptor.value, 0.5, 2))
  # values come from the object's LS and expression data
  r <- tab[tab$dir == "forward" & tab$LS == "L1" & tab$Receptor == "R3", ][1, ]
  LSd <- obj@LSdata[[1]]; DGd <- obj@DGdata[[1]]
  expect_equal(r$LS.value, LSd$A[r$LS, r$Sender.group] - LSd$B[r$LS, r$Receiver.group])
  expect_equal(r$Receptor.value, DGd$B[r$Receptor, r$Receiver.group])
})

test_that("flux LS: the sender releases and the receiver takes up", {
  toy <- lsr_toy()
  obj <- OC_LSR_prob(toy$obj, DB = toy$DB, verbose = FALSE)
  tab <- Export_LSR_table(obj)
  m <- tab[tab$LS == "M1", ]
  # A -> B: only a1 releases (2) and only b1 takes up (-3)
  expect_setequal(unique(paste(m$Sender.group[m$dir == "forward"], m$Receiver.group[m$dir == "forward"])), "a1 b1")
  # B -> A: b2 releases but no group of A takes up M1 except a2
  expect_setequal(unique(paste(m$Sender.group[m$dir == "backward"], m$Receiver.group[m$dir == "backward"])), "b2 a2")
  # within an organ: every releasing sender, LS value = sender value
  s1 <- m[m$dir == "self_organ1", ]
  expect_true(all(s1$Sender.group == "a1"))
  expect_equal(unique(s1$LS.value), obj@LSdata[[1]]$A["M1", "a1"])
  expect_true(all(grepl("^A_", names(obj@options$LSR$net$self_organ1))))
})

test_that("cutoff_value, LS and receptor restrict the pairs", {
  toy <- lsr_toy()
  all <- Export_LSR_table(OC_LSR_prob(toy$obj, DB = toy$DB, verbose = FALSE))
  sub <- Export_LSR_table(OC_LSR_prob(toy$obj, DB = toy$DB, receptor = "R1", verbose = FALSE))
  expect_true(all(sub$Receptor == "R1"))
  expect_equal(nrow(sub), sum(all$Receptor == "R1"))
  cut <- Export_LSR_table(OC_LSR_prob(toy$obj, DB = toy$DB, cutoff_value = c(0, 1e6), verbose = FALSE))
  expect_equal(nrow(cut), 0)
  expect_equal(nrow(Export_LSR_table(OC_LSR_prob(toy$obj, DB = toy$DB, verbose = FALSE), chatP_cutoff = 2)), 0)
  expect_error(OC_LSR_prob(toy$obj, DB = toy$DB, cutoff_value = c(0, 0, 0, 0)), "2 values")
})

test_that("chatP_LSR equals chatP_layer1 of the pathways, and nothing else changes", {
  toy <- lsr_toy()
  obj <- OCnet0_infer(toy$obj, DB = toy$DB)
  # LS cutoff -Inf: every cell-group pair keeps an LS (cal_netchat_prob() needs non-empty pairs)
  obj <- filter_OCnet0(obj, cutoff_value = c(-Inf, 0, 0, 0))
  obj <- cal_netchat_prob(obj, K = 0.3, N = 1)
  lsr <- OC_LSR_prob(obj, DB = toy$DB, cutoff_value = c(-Inf, 0), K = 0.3, N = 1, verbose = FALSE)
  expect_identical(lsr@net0, obj@net0)
  expect_identical(lsr@net, obj@net)
  expect_identical(setdiff(names(lsr@options), "LSR"), if (is.null(names(obj@options))) character(0) else names(obj@options))
  for (nm in names(obj@options)) expect_identical(lsr@options[[nm]], obj@options[[nm]])
  path <- do.call(rbind, lapply(names(obj@net[[1]]), function(d) {
    x <- do.call(rbind, obj@net[[1]][[d]]); if (is.null(x) || nrow(x) == 0) return(NULL); x$dir <- d; x }))
  tab <- Export_LSR_table(lsr)
  key <- function(x) paste(x$dir, x$Sender.group, x$Receiver.group, x$LS, x$Receptor)
  m <- match(key(path), key(tab))
  expect_false(anyNA(m))                                   # every pathway's LS-R pair is found
  expect_equal(tab$chatP_LSR[m], path$chatP_layer1)
  expect_true(all(tab$chatP_LSR[m] >= path$chatP - 1e-12))
  expect_true(nrow(tab) > length(unique(m)))               # and there are LS-R pairs without pathways
})

test_that("comparison objects: one result per condition", {
  toy <- lsr_toy(comparison = TRUE)
  obj <- OC_LSR_prob(toy$obj, DB = toy$DB, K = 0.5, N = 2, verbose = FALSE)
  expect_named(obj@options$LSR$net, c("X", "Y"))
  tab <- Export_LSR_table(obj)
  expect_setequal(unique(tab$condition), c("X", "Y"))
  expect_equal(tab$chatP_LSR, hill1(tab$LS.value, tab$Receptor.value, 0.5, 2))
  y <- Export_LSR_table(obj, condition = "Y", dir = "forward")
  expect_true(all(y$condition == "Y" & y$dir == "forward"))
  # condition Y: B takes up M1 in both groups, A releases in both -> 4 forward group pairs for M1
  expect_equal(nrow(unique(y[y$LS == "M1", c("Sender.group", "Receiver.group")])), 4)
  r <- y[y$LS == "L1", ][1, ]
  expect_equal(r$LS.value, obj@LSdata[[2]]$A["L1", r$Sender.group] - obj@LSdata[[2]]$B["L1", r$Receiver.group])
  expect_error(Export_LSR_table(obj, condition = "Z"), "must be among")
})

test_that("guards", {
  toy <- lsr_toy()
  expect_error(Export_LSR_table(toy$obj), "Run OC_LSR_prob")
  expect_error(OC_LSR_prob(toy$obj, DB = toy$DB, LS = "none"), "No LS-receptor pair")
})

test_that("K and N default to those of the pathway analysis, so chatP_LSR = chatP_layer1", {
  toy <- lsr_toy()
  obj <- OCnet0_infer(toy$obj, DB = toy$DB)
  obj <- filter_OCnet0(obj, cutoff_value = c(-Inf, 0, 0, 0))
  obj <- cal_netchat_prob(obj, K = 0.3, N = 1.5)
  # only cal_netchat_prob was run: K and N are recovered from chatP_layer1
  lsr <- OC_LSR_prob(obj, DB = toy$DB, cutoff_value = c(-Inf, 0), verbose = FALSE)
  st <- lsr@options$LSR$settings
  expect_equal(c(st$K, st$N), c(0.3, 1.5))
  expect_match(st$KN.source, "inferred")
  chk <- lsr@options$LSR$layer1.check
  expect_equal(chk$n.found, chk$n.pathway)
  expect_equal(chk$max.diff, 0)
  # settings stored by the bootstrap take precedence
  obj2 <- obj; obj2@options$ecdf.pvalue <- list(K = 0.3, N = 1.5)
  st2 <- OC_LSR_prob(obj2, DB = toy$DB, cutoff_value = c(-Inf, 0), verbose = FALSE)@options$LSR$settings
  expect_match(st2$KN.source, "settings")
  # K/N given and different from the pathway analysis: error; the same values are accepted
  expect_error(OC_LSR_prob(obj, DB = toy$DB, cutoff_value = c(-Inf, 0), K = 0.5, N = 2, verbose = FALSE),
               "differ from the pathway analysis")
  expect_error(OC_LSR_prob(obj, DB = toy$DB, cutoff_value = c(-Inf, 0), N = 2, verbose = FALSE),
               "differ from the pathway analysis")
  ok <- OC_LSR_prob(obj, DB = toy$DB, cutoff_value = c(-Inf, 0), K = 0.3, N = 1.5, verbose = FALSE)
  expect_equal(ok@options$LSR$layer1.check$max.diff, 0)
  # no pathway analysis: defaults of cal_netchat_prob()
  st3 <- OC_LSR_prob(toy$obj, DB = toy$DB, verbose = FALSE)@options$LSR$settings
  expect_equal(c(st3$K, st3$N), c(0.5, 2))
  expect_null(OC_LSR_prob(toy$obj, DB = toy$DB, verbose = FALSE)@options$LSR$layer1.check)
})

test_that("Export_LSR_table stops when the pathways were computed later with another K or N", {
  toy <- lsr_toy()
  obj <- OC_LSR_prob(toy$obj, DB = toy$DB, cutoff_value = c(-Inf, 0), K = 0.3, N = 1.5, verbose = FALSE)
  path <- filter_OCnet0(OCnet0_infer(obj, DB = toy$DB), cutoff_value = c(-Inf, 0, 0, 0))
  same <- cal_netchat_prob(path, K = 0.3, N = 1.5)
  expect_gt(nrow(Export_LSR_table(same)), 0)
  other <- cal_netchat_prob(path, K = 0.5, N = 2)
  expect_error(Export_LSR_table(other), "Rerun OC_LSR_prob")
  # rerunning OC_LSR_prob() takes the K and N of the pathways
  again <- OC_LSR_prob(other, DB = toy$DB, cutoff_value = c(-Inf, 0), verbose = FALSE)
  expect_equal(c(again@options$LSR$settings$K, again@options$LSR$settings$N), c(0.5, 2))
  expect_equal(again@options$LSR$layer1.check$max.diff, 0)
})
