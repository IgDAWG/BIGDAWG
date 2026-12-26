if (!exists("cci", mode = "function")) {
  root <- if (file.exists("../../R/stat_functions.R")) "../.." else "."
  source(file.path(root, "R", "stat_functions.R"))
  source(file.path(root, "R", "general_functions.R"))
  source(file.path(root, "R", "L.R"))
}

test_that("cci confidence intervals agree with two-sided Fisher p-values for risk alleles", {
  # Asymmetric 2x2 table where stats::fisher.test() returns p < 0.05 (0.033762)
  # but central conf.int includes 1 (0.9511, 14.8509).
  tab <- make2x2(8, 5, 36, 81)
  res <- cci(cctable = tab, design = "case-control")

  expect_equal(res$p.value, fisher.test(tab)$p.value)
  expect_equal(res$or, fisher.test(tab)$estimate)
  expect_lt(res$p.value, 0.05)
  expect_gt(res$ci.or[1], 1)
  expect_gt(res$ci.or[2], 1)
})

test_that("cci confidence intervals agree with two-sided Fisher p-values for protective alleles", {
  # Zero-cell and non-zero protective tables where stats::fisher.test() returns
  # p < 0.05 while its central conf.int upper bound exceeds 1.
  cases <- list(
    make2x2(0, 6, 30, 33),
    make2x2(1, 7, 41, 34)
  )
  for (tab in cases) {
    res <- cci(cctable = tab, design = "case-control")
    expect_lt(res$p.value, 0.05)
    expect_lt(res$ci.or[2], 1)
  }
})

test_that("L locus analysis OR table agrees between sig and CI bounds", {
  alleles0 <- c(rep("24:02", 5), rep("01:01", 40), rep("02:01", 41))
  alleles1 <- c(rep("24:02", 8), rep("01:01", 18), rep("02:01", 18))
  g0 <- matrix(alleles0, ncol = 2, byrow = TRUE)
  g1 <- matrix(alleles1, ncol = 2, byrow = TRUE)
  genos <- rbind(g0, g1)
  colnames(genos) <- c("A", "A")
  grp <- c(rep(0, nrow(g0)), rep(1, nrow(g1)))

  res <- suppressWarnings(L(c("A", "A"), "A", genos, grp, Strict.Bin = FALSE))
  or_tab <- res$OR
  row_2402 <- or_tab[or_tab[, "Allele"] == "24:02", ]

  expect_equal(as.character(row_2402[["sig"]]), "*")
  expect_lt(as.numeric(row_2402[["p.value"]]), 0.05)
  expect_gt(as.numeric(row_2402[["CI.lower"]]), 1)
})

test_that("cci respects custom alpha and edge-case 2x2 tables consistently", {
  tables <- list(
    make2x2(8, 5, 36, 81),
    make2x2(1, 7, 41, 34),
    make2x2(0, 6, 30, 33),
    make2x2(6, 0, 33, 30),
    make2x2(2, 9, 44, 42),
    make2x2(15, 20, 100, 120),
    make2x2(0, 0, 10, 10)
  )
  for (alpha in c(0.05, 0.01)) {
    for (tab in tables) {
      res <- cci(cctable = tab, design = "case-control", alpha = alpha)
      ci_excludes_1 <- (res$ci.or[1] > 1) || (res$ci.or[2] < 1)
      expect_equal(res$p.value <= alpha, ci_excludes_1)
    }
  }
})
