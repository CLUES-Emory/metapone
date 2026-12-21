# metapone_matched(): weights and scores on a small hand-made match table
m <- data.frame(feature_id = c("F1", "F1", "F2", "F3", "F4"), mode = "pos",
                p = c(0.01, 0.01, 0.5, 0.02, NA), id = c("A", "B", "A", "C", "C"))
pa <- data.frame(database = "x", pathway.name = c("P1", "P1", "P2", "P2"), ID = c("A", "C", "B", "D"),
                 KEGG.ID = NA, category = "test")

test_that("weights follow metapone's rules", {
  set.seed(1)
  r <- ptable(metapone_matched(m, pa, p.threshold = 0.05, n.permu = 50))
  # F1 has 2 matches: (1/2)^0.5 each; A total = 0.707 + 1 (F2) = 1.707 > 1 -> scaled to sqrt(1.707)
  wA1 <- sqrt(1 / 2) * sqrt(1 + sqrt(1 / 2)) / (1 + sqrt(1 / 2))
  wA2 <- 1 * sqrt(1 + sqrt(1 / 2)) / (1 + sqrt(1 / 2))
  wC <- 2 * sqrt(2) / 2 / 2                        # C on F3 and F4 (1 each), total 2 -> sqrt(2), each sqrt(2)/2
  expect_equal(r["P1", "n_mapped_metabolites"], wA1 + wA2 + 2 * wC, tolerance = 1e-12)
  # significant: F1 (A) and F3 (C); F4 has NA p and counts as not significant
  expect_equal(r["P1", "n_significant_metabolites"], wA1 + wC, tolerance = 1e-12)
  expect_equal(r["P2", "n_significant_metabolites"], sqrt(1 / 2), tolerance = 1e-12)
  expect_equal(r["P1", "n_mapped_ids"], 2L)
  expect_equal(r["P2", "n_metabolites"], 2)
})

test_that("min.mapped limits the BH set", {
  set.seed(1)
  r <- ptable(metapone_matched(m, pa, n.permu = 50, min.mapped = 2))
  expect_true(is.na(r["P2", "adjust.p"]))
})

test_that("tie = TRUE gives every row of a compound unit its representative's significance", {
  mt <- data.frame(feature_id = c("F1", "F2", "F3"), mode = "pos", p = c(0.01, 0.6, 0.5), id = c("A", "A", "C"),
                   unit_feature = c("F1", "F1", "F3"))
  pt <- data.frame(database = "x", pathway.name = c("P1", "P1"), ID = c("A", "C"), KEGG.ID = NA, category = "t")
  set.seed(1); r0 <- ptable(metapone_matched(mt, pt, n.permu = 20, tie = FALSE))
  set.seed(1); r1 <- ptable(metapone_matched(mt, pt, n.permu = 20, tie = TRUE))
  wA <- sqrt(2) / 2                                  # A on F1 and F2 (1 each), total 2 -> sqrt(2)
  expect_equal(r0["P1", "n_significant_metabolites"], wA, tolerance = 1e-12)
  expect_equal(r1["P1", "n_significant_metabolites"], 2 * wA, tolerance = 1e-12)
  expect_equal(r1["P1", "n_mapped_metabolites"], r0["P1", "n_mapped_metabolites"])
  expect_error(metapone_matched(mt[, 1:4], pt, tie = TRUE))
})
