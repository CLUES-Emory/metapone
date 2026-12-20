# metapone_null(): random-split null on small hand-made tables
set.seed(42)
n <- 16; batch <- rep(c("b1", "b2"), c(8, 8))
Y <- matrix(rnorm(8 * n), 8, n, dimnames = list(paste("pos", paste0("F", 1:8)), NULL))
m <- data.frame(feature_id = paste0("F", c(1, 1, 2, 3, 4, 5, 6, 7, 8)), mode = "pos",
                p = c(0.01, 0.01, 0.5, 0.02, 0.9, 0.03, 0.7, 0.2, NA), id = c("A", "B", "A", "C", "D", "E", "F", "G", "H"))
pa <- data.frame(database = "x", pathway.name = rep(c("P1", "P2"), each = 4), ID = c("A", "C", "D", "E", "B", "F", "G", "H"),
                 KEGG.ID = NA, category = "test")

test_that("the split test equals lm(y ~ group + batch)", {
  g <- numeric(n); g[c(1, 3, 5, 7, 9, 10, 11, 12)] <- 1
  cen <- function(v) v - ave(v, batch)
  Yr <- t(apply(Y, 1, cen)); Gc <- matrix(cen(g), ncol = 1)
  p <- metapone:::split_test_p(Yr, Gc, df = n - 2 - 1)[, 1]
  ref <- apply(Y, 1, function(y) summary(lm(y ~ g + factor(batch)))$coefficients["g", 4])
  expect_equal(unname(p), unname(ref), tolerance = 1e-10)
})

test_that("score, expected score and Z follow the formula", {
  r <- metapone_null(m, pa, Y, batch = batch, n.null = 50, min.mapped = 1, seed = 1)
  # weights (power 1): F1 has 2 matches -> 1/2 each; A = 1/2 (F1) + 1 (F2) = 1.5 > 1 -> scaled by sqrt(1.5) / 1.5
  sA <- sqrt(1.5) / 1.5; w <- c(F1A = 0.5 * sA, F1B = 0.5, F2 = sA, F3 = 1, F4 = 1, F5 = 1, F6 = 1, F7 = 1, F8 = 1)
  # P1 = A, C, D, E on F1, F2, F3, F4, F5; significant (p <= 0.05): F1, F3, F5. F8 has NA p: not significant
  score <- unname(w["F1A"] + w["F3"] + w["F5"]); mapped <- unname(w["F1A"] + w["F2"] + w["F3"] + w["F4"] + w["F5"])
  tw <- c(F1 = w[["F1A"]] + w[["F1B"]], F2 = w[["F2"]], F3 = 1, F4 = 1, F5 = 1, F6 = 1, F7 = 1, F8 = 1)
  pi <- sum(tw[c("F1", "F3", "F5")]) / sum(tw)
  sw2 <- unname(w["F1A"]^2 + w["F2"]^2 + 3)
  p1 <- r[r$pathway == "P1", ]
  expect_equal(p1$n_significant_metabolites, score, tolerance = 1e-12)
  expect_equal(p1$n_mapped_metabolites, mapped, tolerance = 1e-12)
  expect_equal(p1$expected, pi * mapped, tolerance = 1e-12)
  expect_equal(p1$z, (score - pi * mapped) / sqrt(pi * (1 - pi) * sw2), tolerance = 1e-12)
  expect_equal(p1$n_mapped_ids, 4L)
  expect_equal(p1$`significant metabolites`, "A,C,E")
  expect_true(all(r$p_value >= 1 / 51 & r$p_value <= 1))
  expect_equal(r$rank, 1:2)
  expect_false(any(c("adjust.p", "lfdr") %in% names(r)))
})

test_that("the result is reproducible with a seed, and min.mapped filters pathways", {
  a <- metapone_null(m, pa, Y, batch = batch, n.null = 50, min.mapped = 1, seed = 7)
  b <- metapone_null(m, pa, Y, batch = batch, n.null = 50, min.mapped = 1, seed = 7)
  expect_identical(a, b)
  expect_equal(nrow(metapone_null(m, pa, Y, batch = batch, n.null = 20, min.mapped = 5, seed = 7)), 0)
  expect_equal(attr(a, "info")$expected_p05_by_chance, 0.1)
})

test_that("splits are half of each batch; one batch and unequal batches run", {
  ctx <- metapone:::null_setup(m, pa, 1, 10)
  b3 <- rep(c("b1", "b2"), c(5, 11))
  for (bt in list(batch, b3, NULL)) {
    r <- metapone_null(m, pa, Y, batch = bt, n.null = 20, min.mapped = 1, seed = 3)
    expect_equal(nrow(r), 2)
    expect_equal(attr(r, "info")$batches, if (is.null(bt)) 1L else 2L)
  }
  set.seed(3); idx <- split(seq_len(n), b3)
  g <- numeric(n); for (i in idx) g[sample(i, floor(length(i) / 2))] <- 1
  expect_equal(as.vector(tapply(g, b3, sum)), c(2, 5))
  expect_equal(dim(metapone:::null_split_z(ctx, Y, b3, 0.05, 20, seed = 3)), c(2L, 20L))
})

test_that("intensity as a list of tables by mode gives the same result", {
  m2 <- m; m2$mode <- rep(c("pos", "neg"), c(5, 4))
  Y2 <- Y; rownames(Y2) <- paste(m2$mode[match(paste0("F", 1:8), m2$feature_id)], paste0("F", 1:8))
  lst <- lapply(c(pos = "pos", neg = "neg"), function(md) { x <- Y2[sub(" .*", "", rownames(Y2)) == md, , drop = FALSE]
    rownames(x) <- sub(".* ", "", rownames(x)); x })
  expect_identical(metapone_null(m2, pa, Y2, batch = batch, n.null = 30, min.mapped = 1, seed = 5),
                   metapone_null(m2, pa, lst, batch = batch, n.null = 30, min.mapped = 1, seed = 5))
})

test_that("wrong inputs stop with a message", {
  expect_error(metapone_null(m, pa, Y[1:5, ], batch = batch, n.null = 10), "not in the intensity table")
  expect_error(metapone_null(m, pa, Y, batch = batch[1:10], n.null = 10), "one value per sample")
  expect_error(metapone_null(m, pa, Y, batch = rep(c("b1", "b2"), c(13, 3)), n.null = 10), "at least 4 samples")
  Yna <- Y; Yna[1, 1] <- NA
  expect_error(metapone_null(m, pa, Yna, batch = batch, n.null = 10), "missing values")
  m3 <- m; m3$p[2] <- 0.5
  expect_error(metapone_null(m3, pa, Y, batch = batch, n.null = 10), "more than one p-value")
})
