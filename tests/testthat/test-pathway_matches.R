# pathway_matches(): xMSannotator Stage 4b rows -> metapone match table
ann <- data.frame(
  compound_id = c("C1", "C1", "C2", "C2", "C3", "C1"),
  Confidence  = c(2, 2, 1, 1, 0, 2),
  Adduct      = c("M+H", "M+H_[+1]", "M+Na", "M+Na", "M+H", "M+H"),
  feature_id  = c("F1", "F2", "F1", "F1", "F3", "F1"),
  mz = c(100, 101, 100, 100, 150, 100), time = c(10, 10, 10, 10, 20, 10))
res <- data.frame(feature_id = c("F1", "F2", "F3"), p = c(0.01, 0.2, 0.03))

test_that("Confidence filter keeps rows at or above min.conf", {
  m <- pathway_matches(ann, res, mode = "C18pos", min.conf = 1)
  expect_false("C3" %in% m$id)
  m0 <- pathway_matches(ann, res, mode = "C18pos", min.conf = 0)
  expect_true("C3" %in% m0$id)
})

test_that("isotope rows are kept and flagged", {
  m <- pathway_matches(ann, res, mode = "C18pos", min.conf = 1)
  iso <- m[m$feature_id == "F2", ]
  expect_equal(nrow(iso), 1)
  expect_true(iso$isotope)
  expect_equal(iso$id, "C1")
})

test_that("duplicate feature x compound x ion rows are collapsed", {
  m <- pathway_matches(ann, res, mode = "C18pos", min.conf = 1)
  expect_equal(sum(m$feature_id == "F1" & m$id == "C1" & m$ion == "M+H"), 1)
  expect_equal(sum(m$feature_id == "F1" & m$id == "C2"), 1)
})

test_that("p comes from the results table and unknown features are dropped", {
  r2 <- res[res$feature_id != "F2", ]
  m <- pathway_matches(ann, r2, mode = "C18pos", min.conf = 1)
  expect_false("F2" %in% m$feature_id)
  expect_equal(attr(m, "dropped_not_in_results"), 1)
  expect_equal(unique(m$p[m$feature_id == "F1"]), 0.01)
  expect_equal(unique(m$mode), "C18pos")
})

test_that("unit_feature = primary ion of the compound in the same RT cluster", {
  a2 <- data.frame(compound_id = c("C1", "C1", "C1", "C1", "C2"), Confidence = 2,
                   Adduct = c("M+Na", "M+H", "M+H_[+1]", "M+Na", "M+Na"),
                   feature_id = c("F5", "F1", "F2", "F6", "F7"), mz = 1, time = 1,
                   Module_RTclust = c("1_1", "1_1", "1_1", "2_1", "3_1"), mean_int_vec = c(9, 5, 1, 3, 4))
  r2 <- data.frame(feature_id = c("F1", "F2", "F5", "F6", "F7"), p = 0.5)
  m <- pathway_matches(a2, r2, mode = "C18pos", min.conf = 1)
  u <- setNames(m$unit_feature, paste(m$feature_id, m$id))
  expect_equal(unname(u[c("F1 C1", "F2 C1", "F5 C1")]), c("F1", "F1", "F1"))  # M+H wins over the more intense M+Na
  expect_equal(unname(u["F6 C1"]), "F6")                                      # other RT cluster: own unit
  expect_equal(unname(u["F7 C2"]), "F7")
})
