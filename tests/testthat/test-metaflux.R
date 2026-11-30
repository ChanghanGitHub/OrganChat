test_that("a name listed twice for the same HMDB ID is counted once", {
  # 'alpha-pinene-oxide' is listed twice for HMDB0003667 (upper and lower case)
  flux = data.frame(cluster = c("A", "B"), ReactionID = "HMR_9266", Mean = 5)
  out = METAFlux_convert_OrganChat(c("A", "B"), flux)
  expect_equal(rownames(out), "HMDB0003667")
  expect_equal(unname(unlist(out[1, ])), c(5, 5))
})
