# Tests of update_OrganChatDB() / update_hmdb_dictionary() on a small toy database.

toy_db <- function() {
  list(data.frame(from = c("Lig1", "HMDB0000001"), to = c("Rec1", "Rec2"),
                  category = c("hormone_peptide", "metabolite"), source = "db",
                  path = c("Lig1*Rec1", "HMDB0000001*Rec2"), id = c("Gene_symbol", "HMDB"),
                  stringsAsFactors = FALSE),
       data.frame(from = c("Rec1", "Rec2"), to = c("Tf1", "Tf2"), source = "db",
                  path = c("Rec1*Tf1", "Rec2*Tf2"), stringsAsFactors = FALSE),
       data.frame(from = c("Tf1", "Tf2"), to = c("Tg1", "Tg2"), source = "db",
                  path = c("Tf1*Tg1", "Tf2*Tg2"), stringsAsFactors = FALSE))
}
dict <- data.frame(ID = c("HMDB0000001", "HMDB0000002", "HMDB0000003", "HMDB0000004"),
                   Name = c("Alpha", "Beta", "Gamma", "Gamma"), stringsAsFactors = FALSE)

test_that("new interactions are added, duplicates ignored, the input database is unchanged", {
  db <- toy_db(); db0 <- db
  new <- data.frame(from = c("Lig1", "Lig2", "Lig2", "Lig3"), to = c("Rec1", "Rec1", "Rec1", "Rec2"),
                    category = "cytokines", stringsAsFactors = FALSE)
  out <- update_OrganChatDB(db, LSR = new, hmdb_dictionary = dict, verbose = FALSE)
  expect_identical(db, db0)
  expect_equal(nrow(out[[1]]), 4)
  expect_identical(out[[1]][1:2, ], db[[1]])                               # existing rows untouched, first
  expect_identical(out[[1]]$path[3:4], c("Lig2*Rec1", "Lig3*Rec2"))
  expect_identical(out[[1]]$source[3:4], c("user", "user"))
  expect_identical(colnames(out[[1]]), colnames(db[[1]]))
  expect_identical(out[2:3], db[2:3])
  d <- OrganChatDB_log(out, "details")
  expect_identical(d$status, c("already in DB", "added", "repeated in input", "added"))
  s <- OrganChatDB_log(out)
  expect_identical(c(s$added, s$already.in.DB, s$repeated.in.input, s$invalid), c(2L, 1L, 1L, 0L))
  again <- update_OrganChatDB(out, LSR = new, hmdb_dictionary = dict, verbose = FALSE)   # idempotent
  expect_identical(unclass(again)[1:3], unclass(out)[1:3])
})

test_that("input checks: categories, metabolites, id, empty values, column aliases", {
  db <- toy_db()
  new <- data.frame(LS = c("Lig4", "Beta", "Gamma", "Delta", "HMDB0000009", "", "Lig5", "Lig6"),
                    Receptor = c("Rec1", "Rec2", "Rec2", "Rec2", "Rec1", "Rec1", "Rec1", "Rec1"),
                    category = c("cytokines, hormone_peptide", "metabolite", "metabolite", "metabolite",
                                 "hormone_nonpeptide; metabolite", "cytokines", "growth_factor", "cytokines"),
                    id = c(NA, NA, NA, NA, NA, NA, NA, "HMDB"), stringsAsFactors = FALSE)
  out <- update_OrganChatDB(db, LSR = new, hmdb_dictionary = dict, verbose = FALSE)
  d <- OrganChatDB_log(out, "details")
  expect_identical(d$status, c("added", "added", "invalid", "invalid", "added", "invalid", "invalid", "invalid"))
  expect_identical(d$from[2], "HMDB0000002")                                # name -> HMDB ID
  expect_match(d$reason[3], "ambiguous")
  expect_match(d$reason[4], "HMDB ID")
  expect_identical(out[[1]]$id[out[[1]]$from == "HMDB0000009"], "HMDB")
  expect_identical(out[[1]]$id[out[[1]]$from == "Lig4"], "Gene_symbol")
  expect_error(update_OrganChatDB(db, LSR = data.frame(from = "a", to = "b"), verbose = FALSE), "category")
  expect_error(update_OrganChatDB(db, verbose = FALSE), "Give new interactions")
})

test_that("RSE and SET layers, connectivity and gene-symbol style", {
  db <- toy_db()
  out <- update_OrganChatDB(db,
                            LSR = data.frame(from = "Lig7", to = c("Rec9", "REC1X"), category = "cytokines"),
                            RSE = data.frame(Receptor = c("Rec1", "Rec3"), TF = c("Tf1", "Tf9")),
                            SET = data.frame(TF = "Tf3", Target = "Tg3"), hmdb_dictionary = dict, verbose = FALSE)
  s <- OrganChatDB_log(out)
  expect_identical(s$added, c(2L, 1L, 1L))
  expect_identical(s$already.in.DB, c(0L, 1L, 0L))
  expect_identical(s$not.connected, c(2L, 1L, 0L))                          # Rec9, REC1X; Tf9
  expect_identical(s$style.warning[1], 1L)                                  # "REC1X" in a title-case DB
  expect_identical(nrow(out[[3]]), 3L)
})

test_that("update_hmdb_dictionary adds new pairs only", {
  out <- update_hmdb_dictionary(data.frame(ID = c("HMDB0000001", "HMDB0000005", "HMDB0000005", "bad"),
                                           Name = c("alpha", "Epsilon", "Epsilon", "x")), dictionary = dict, verbose = FALSE)
  expect_identical(attr(out, "update.log")$status, c("already in dictionary", "added", "repeated in input", "invalid"))
  expect_identical(nrow(out), 5L)
  expect_identical(nrow(dict), 4L)
})


# ---------------------------------------------------------------- remove_OrganChatDB()

test_that("pairs are removed, the input database is unchanged, the log lists everything", {
  db <- toy_db(); db0 <- db
  out <- remove_OrganChatDB(db, LSR = data.frame(LS = c("Lig1", "Lig1", "LigX", "Alpha", ""),
                                                 Receptor = c("Rec1", "Rec1", "Rec1", "Rec2", "Rec1")),
                            hmdb_dictionary = dict, verbose = FALSE)
  expect_identical(db, db0)
  expect_equal(nrow(out[[1]]), 0)                                   # Lig1-Rec1 and Alpha (= HMDB0000001)-Rec2
  expect_identical(out[2:3], lapply(db[2:3], function(x) { rownames(x) <- NULL; x }))   # no prune
  d <- OrganChatDB_log(out, "details")
  expect_identical(d$status, c("removed", "repeated in input", "not in DB", "removed", "invalid"))
  expect_match(d$note[4], "HMDB0000001")
  r <- OrganChatDB_log(out, "removed")
  expect_identical(r$path, c("Lig1*Rec1", "HMDB0000001*Rec2"))
  s <- OrganChatDB_log(out)
  expect_identical(s$chain.broken.kept, c(0L, 2L, 2L))               # R-SE and SE-T lost their LS-R
  expect_error(OrganChatDB_log(out, "added"), "removal")
  expect_warning(remove_OrganChatDB(db, LSR = data.frame(from = c("Lig1", "HMDB0000001"), to = c("Rec1", "Rec2")),
                                    hmdb_dictionary = dict), "empty")
})

test_that("prune removes only the interactions whose chain was broken by the removal", {
  db <- toy_db()
  db[[1]] <- rbind(db[[1]], data.frame(from = "Lig9", to = "Rec9", category = "cytokines", source = "db",
                                       path = "Lig9*Rec9", id = "Gene_symbol"))   # receptor without downstream
  db[[3]] <- rbind(db[[3]], data.frame(from = "Tf9", to = "Tg9", source = "db", path = "Tf9*Tg9"))  # orphan SE-T
  out <- remove_OrganChatDB(db, LSR = data.frame(from = "Lig1", to = "Rec1"), prune = TRUE, verbose = FALSE)
  expect_identical(out[[1]]$path, c("HMDB0000001*Rec2", "Lig9*Rec9"))       # Lig9-Rec9 kept (never in a chain)
  expect_identical(out[[2]]$path, "Rec2*Tf2")                                # Rec1-Tf1 pruned
  expect_identical(out[[3]]$path, c("Tf2*Tg2", "Tf9*Tg9"))                   # Tf1-Tg1 pruned, Tf9-Tg9 kept
  r <- OrganChatDB_log(out, "removed")
  expect_identical(r$removed.by, c("pair", "pruned", "pruned"))
})

test_that("molecules and sources are removed in all layers; round trip with update_OrganChatDB", {
  db <- toy_db()
  out <- remove_OrganChatDB(db, molecules = c("Tf1", "Nothing"), verbose = FALSE)
  expect_identical(out[[1]], db[[1]])
  expect_identical(out[[2]]$path, "Rec2*Tf2")
  expect_identical(out[[3]]$path, "Tf2*Tg2")
  d <- OrganChatDB_log(out, "details")
  expect_identical(d$status, c("removed", "not in DB"))
  expect_identical(d$rows.removed, c(2L, 0L))
  out2 <- remove_OrganChatDB(db, molecules = "Alpha", hmdb_dictionary = dict, verbose = FALSE)   # metabolite name
  expect_identical(out2[[1]]$path, "Lig1*Rec1")
  # add, then remove what was added (source "user"): back to the original database
  added <- update_OrganChatDB(db, LSR = data.frame(from = "Lig2", to = "Rec1", category = "cytokines"),
                              SET = data.frame(from = "Tf1", to = "Tg5"), verbose = FALSE)
  back <- remove_OrganChatDB(added, source = "user", verbose = FALSE)
  expect_identical(unclass(back)[1:3], lapply(db, function(x) { rownames(x) <- NULL; x }))
  expect_identical(OrganChatDB_log(back)$removed.source, c(1L, 0L, 1L))
  expect_error(remove_OrganChatDB(db), "Give the interactions")
})
