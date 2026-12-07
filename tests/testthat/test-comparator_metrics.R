# overview 

# compare_metagene
# filtering_impact
# detect outlier_features
# cluster_metagene

# wasserstein [helper]
# pair_by_rownames [helper]
# binwise_wilcox [helper]


##### helpers and variables
generate_bm <- function(cov, attr = list(file = NULL, norm.libsize = TRUE, norm.binlength = TRUE,
                                         norm.sumShape = FALSE, merged = TRUE, norm.maxShape = FALSE, ratio = FALSE)) {
  binMatrixConstructor(cov = cov, libsize = 0, binLength = rep("100:2,500:6,100:2", nrow(cov)),
                       attributes = attr)
}

set.seed(42)
example_mat <- matrix(sample.int(10, size = 110, replace = T), nrow = 11, # comparisons on more than 10 features for wilcox
                      dimnames = list(paste0("gene", 1:11), paste0("B", 1:10))) 
example_bms <- list(sample1 = generate_bm(example_mat), sample2 = generate_bm(example_mat + 2))
# shuffled genes
example_mat2 <- matrix(sample.int(10, size = 110, replace = T), nrow = 11, 
                       dimnames = list(paste0("gene", sample.int(11, size = 11)), 
                                       # shuffle genes so rows are matched by name (if needed)
                                       paste0("B", 1:10))) 
example_bms_shuf <- list(sample1 = generate_bm(example_mat), 
                         sample2 = generate_bm(example_mat2))
# multiple samples
example_bms_multiple <- list(sample1 = generate_bm(example_mat), 
                             sample2 = generate_bm(example_mat2), 
                             sample3 = generate_bm(example_mat*2))
##### tests


# compare_metagene

test_that("[compare_metagene] inputs are parsed correctly", {
  # run_dir and metagene_data set -> fail
  expect_error(suppressMessages(compare_metagene(metagene_data = example_bms, run_dir = "any_dir"), "not both"))
  # neither are set -> fail
  expect_error(suppressMessages(compare_metagene()), "Provide either")
  # run_dir set -> loads data correctly (only load_metagene_data method so not really the place to test here?)
  # only that params are correctly passed to load_metagene_data?
  # more or less than two conditions -> fail
  expect_error(suppressMessages(compare_metagene(example_bms, conditions = "sample1")), "name exactly two")
  expect_error(suppressMessages(compare_metagene(example_bms, conditions = c("sample1", "test", "etst2"))), "name exactly two")
  example_bms_3 <- list(sample1 = generate_bm(example_mat), sample2 = generate_bm(example_mat + 2), 
                        sample3 = generate_bm(example_mat + 4))
  expect_error(suppressMessages(compare_metagene(example_bms_3)), "only compare two conditions")
  # conditions not in data -> fail
  expect_error(suppressMessages(compare_metagene(example_bms, conditions = c("sample1", "test"))), 
               "not in metagene data")
  # bin numbers differ -> fail
  expect_error(suppressMessages(compare_metagene(list(
    sample1 = example_bms$sample1, 
    sample_short = generate_bm(example_mat[,1:3])))), 
    "bin numbers differ")
})

test_that("[compare_metagene] output is formatted correctly", {
  # order is kept in result -> direction matters for method diff!
  out <- suppressMessages(compare_metagene(example_bms[c("sample2", "sample1")]))
  expect_equal(c(out$cond1[1], out$cond2[1]), c("sample2", "sample1"))
  # output has correct columns -> warn when changing output!!
  expect_equal(colnames(out), c("bin", "cond1", "cond2", "method", "p", "padj", "npairs", "value"))
  # wilcox columns are NA for other methods such as diff
  expect_equal(out$p[1], NA)
})

test_that("[compare_metagene] output matches precomputed values", {
  # shift on example data is always 2 (or -2 if order is reversed)
  expect_equal(suppressMessages(compare_metagene(example_bms))$value, rep(2, 10))
  expect_equal(suppressMessages(compare_metagene(example_bms[c("sample2", "sample1")]))$value, rep(-2, 10))
  expect_equal(suppressMessages(compare_metagene(example_bms, method = "rmsd"))$value, rep(2, 10))
  expect_equal(suppressMessages(compare_metagene(example_bms, method = "wasserstein"))$value, rep(2, 10))
  expect_equal(suppressMessages(compare_metagene(example_bms, method = "wilcoxon"))$value, rep(2, 10))
  
})

test_that("[compare_metagene] output matches recomputed values based on rownames matching", {
  # test methods against new computation
  # difference
  expect_equal(suppressMessages(compare_metagene(example_bms_shuf)$value), 
               unname(colMeans(example_mat2) - colMeans(example_mat)))
  # rmsd
  expect_equal(suppressMessages(compare_metagene(example_bms_shuf, method = "rmsd"))$value, 
               unname(sqrt(colMeans((example_mat2[rownames(example_mat),] - example_mat)^2))))
  # wasserstein
  expect_equal(suppressMessages(compare_metagene(example_bms_shuf, method = "wasserstein"))$value, 
               sapply(1:10, function(i) mean(abs(sort(example_mat[, i]) - sort(example_mat2[, i])))))
  # wilcox
  expect_equal(suppressMessages(compare_metagene(example_bms_shuf, method = "wilcoxon"))$p, 
               sapply(1:10, function(i) wilcox.test(example_mat2[rownames(example_mat),][, i], 
                                                    example_mat[, i], paired = TRUE, exact = FALSE)$p.value))
})

test_that("[compare_metagene] wilcoxon behaviour", {
  # comparing a matrix with itself gives p 1 and value 0
  res_same <- compare_metagene(list(sample = example_bms$sample1, same = example_bms$sample1), 
                   method = "wilcoxon")
  expect_equal(res_same$p, rep(1, nrow(res_same)))
  expect_equal(res_same$padj, rep(1, nrow(res_same)))
  expect_equal(res_same$npairs, rep(0, nrow(res_same)))
  expect_equal(res_same$value, rep(0, nrow(res_same)))
  # bonferroni is correct
  res <- compare_metagene(example_bms_shuf, method = "wilcoxon")
  expect_equal(res$padj, pmin(res$p * 10, 1))
  expect_equal(res$npairs, unname(colSums(example_mat2[rownames(example_mat), ] != example_mat)))
})

# filtering_impact
test_that("[filtering_impact] wrong inputs are caught", {
  expect_error(filtering_impact(before = 3, after = example_bms_multiple$sample1), 
               "<before> must be a binMatrix")
  expect_error(filtering_impact(before = example_bms_multiple$sample1, after = 3), 
               "<after> must be a binMatrix")
  expect_error(filtering_impact(before = example_bms_multiple, after = example_bms_multiple$sample3), 
               "<before> has more than one condition")
  expect_error(filtering_impact(before = example_bms_multiple$sample2, after = example_bms_multiple), 
               "<after> has more than one condition")
  expect_error(filtering_impact(before = example_bms_multiple, after = example_bms_multiple, 
                                condition = "sampleX"), 
               "<condition> not found in <before>")
  expect_error(filtering_impact(before = example_bms_multiple, after = example_bms, 
                                condition = "sample3"), 
               "<condition> not found in <after>")
  expect_error(filtering_impact(before = generate_bm(example_mat), 
                                after = generate_bm(example_mat[, c(1:7)])), 
               "bin numbers differ")
  expect_error(filtering_impact(before = generate_bm(example_mat), 
                                after = generate_bm(example_mat, attr = list(file = NULL, norm.libsize = TRUE, norm.binlength = TRUE,
                                        norm.sumShape = TRUE, merged = TRUE, norm.maxShape = FALSE, ratio = FALSE))), 
               "normalization differs")
  expect_error(filtering_impact(before = generate_bm(example_mat), 
                                after = generate_bm(example_mat[c(1, 1, 2, 3),])), 
               "duplicate rownames detected")
  expect_warning(filtering_impact(before = generate_bm(example_mat), after = generate_bm(example_mat)), 
                 "are identical")
  expect_message(filtering_impact(before = generate_bm(example_mat[1:5,]), after = generate_bm(example_mat)), 
                 "sets differ")
  
})

test_that("[filtering_impact] test values_changed", {
  res <- filtering_impact(example_bms$sample1, example_bms$sample2) # added 2 to matrix
  expect_equal(res$summary$comparison_type, "values_changed")
  expect_equal(res$per_bin$curve_before, unname(colMeans(example_bms$sample1@cov)))
  expect_equal(res$per_bin$curve_after, unname(colMeans(example_bms$sample2@cov)))
  expect_equal(res$per_bin$percent_changed, 2*100/unname(colMeans(example_bms$sample1@cov)))
  expect_equal(res$summary$percent_features_removed, 0)
  expect_true(is.na(res$summary$percent_signal_removed))
  expect_true(all(is.na(res$per_bin$curve_removed)))
  # +2 everywhere -> the biggest percent change is where the before-curve is lowest
  expect_equal(res$summary$largest_percent_change_atBin, unname(which.min(colMeans(example_mat))))
  expect_equal(res$summary$largest_percent_change, 200 / min(colMeans(example_mat)))
})

test_that("[filtering_impact] test filtering", {
  res <- filtering_impact(generate_bm(example_mat), generate_bm(example_mat[1:9,]))
  expect_equal(res$summary$comparison_type, "filtering")
  expect_equal(res$per_bin$curve_removed, unname(colMeans(example_mat[10:11,])))
  expect_equal(res$summary$percent_signal_removed, 100-(100*sum(example_mat[1:9,])/sum(example_mat)))
})

test_that("[filtering_impact] test population_changed", {
  res <- filtering_impact(generate_bm(example_mat[4:11,]), generate_bm(example_mat[1:9,]))
  expect_equal(res$summary$comparison_type, "population_changed")
  expect_equal(res$summary$percent_features_removed, 25)
  expect_true(is.na(res$summary$percent_signal_removed))
  expect_true(all(is.na(res$per_bin$curve_removed)))
})

test_that("[filtering_impact] bins with 0 coverage give NA", {
  example_mat_0 <- example_mat
  example_mat_0[, 1] <- 0
  res <- filtering_impact(generate_bm(example_mat_0), generate_bm(example_mat_0[1:9, ]))
  expect_true(is.na(res$per_bin$percent_changed[1]))
  expect_false(anyNA(res$per_bin$percent_changed[-1]))
  
  # no coverage at all -> no largest change either
  example_mat_all0 <- example_mat * 0
  res <- filtering_impact(generate_bm(example_mat_all0), generate_bm(example_mat_all0[1:9, ]))
  expect_true(all(is.na(res$per_bin$percent_changed)))
  expect_true(is.na(res$summary$largest_percent_change))
  expect_true(is.na(res$summary$largest_percent_change_atBin))
})

test_that("[detect_outlier_features] wrong inputs are caught", {
  #threshold settings
  expect_error(detect_outlier_features(example_mat, threshold = c(0, 2)), 
               "single number")
  expect_error(detect_outlier_features(example_mat, threshold = c(NA, 1)), 
               "single number")
  expect_error(detect_outlier_features(example_mat, threshold = "string"), 
               "number or NA")
  expect_error(detect_outlier_features(example_mat, threshold = -4), 
               "must be in")
  expect_error(detect_outlier_features(example_mat, method = "MAD", threshold = -4), 
               "must be positive")
  
  #binmatrix
  expect_error(detect_outlier_features(example_mat), "must be a binMatrix")
  expect_error(detect_outlier_features(list()), "must be a binMatrix")
  expect_error(detect_outlier_features(list(generate_bm(example_mat), example_mat)), 
               "must be a binMatrix")
  expect_error(detect_outlier_features(list(m1 = generate_bm(example_mat), m1 = generate_bm(example_mat))), 
               "must be unique")
  expect_error(detect_outlier_features(generate_bm(matrix(0, nrow = 5, ncol = 5))), 
               "has no rownames")
  expect_error(detect_outlier_features(generate_bm(matrix(Inf, nrow = 5, ncol = 5, dimnames = list(paste0("r", 1:5), paste0("c", 1:5))))), 
               "contains non-finite values")
  expect_error(detect_outlier_features(generate_bm(matrix(0, nrow = 5, ncol = 5, dimnames = list(paste0("r", 1:5), paste0("c", 1:5))))), 
               "bins have 0")
  expect_error(detect_outlier_features(generate_bm(matrix(NA, nrow = 5, ncol = 5, dimnames = list(paste0("r", 1:5), paste0("c", 1:5)))), 
                                       method = "MAD"), 
               "rows are NA")
  expect_error(detect_outlier_features(generate_bm(matrix(5, nrow = 5, ncol = 5, dimnames = list(paste0("r", 1:5), paste0("c", 1:5)))), 
                                       method = "MAD"), 
               "MAD of the per-feature maxima is zero")
  expect_warning(expect_error(detect_outlier_features(generate_bm(matrix(5, nrow = 5, ncol = 5, dimnames = list(paste0("r", 1:5), paste0("c", 1:5))))), 
                "flagged as outliers"), "flagged for removal") # double wrap bc otherwise backtrace will be shown
  
})

test_that("[detect_outlier_features] stats generated correctly", {
  recalc_mat <- rbind(matrix(c(rep(1, 6)), ncol = 2, 
                       dimnames = list(c("r1", "r2", "r3"), c("c1", "c2"))), 
                      "outlier" = c(7, 1))
  res <- detect_outlier_features(generate_bm(recalc_mat), threshold = 0.5)
  expect_equal(res$threshold, 0.5)
  expect_equal(res$method, "influence")
  expect_equal(res$stats$binMatrix, c(r1 = 0.25, r2 = 0.25, r3 = 0.25, outlier = 0.7))
  expect_equal(res$keep, c("r1", "r2", "r3"))
  expect_equal(res$remove, "outlier")
  expect_message(detect_outlier_features(generate_bm(recalc_mat), threshold = 0.5),
                 "outlier (share: 70.0% at bin c1)", fixed = TRUE)
  
  # feature directly at threshold is kept 
  res_thresh <- detect_outlier_features(generate_bm(recalc_mat), threshold = 0.7)
  expect_equal(res_thresh$remove, character(0))
  
  mad_mat <- matrix(c(1, 0, 3, 2, 100, 0, 2, 1, 4, 5), ncol = 2,
                    dimnames = list(c("r1", "r2", "r3", "r4", "outlier"), c("c1", "c2")))
  # MAD
  res_mad <- detect_outlier_features(generate_bm(mad_mat), method = "MAD")
  expect_equal(res_mad$stats$binMatrix, c(r1 = 1, r2 = 2, r3 = 3, r4 = 4, outlier = 100))
  expect_equal(res_mad$cutoffs, c(binMatrix = 3 + 3 * 1.4826)) # median + threshold * mad
  expect_equal(res_mad$remove, "outlier")
  expect_equal(res_mad$keep, c("r1", "r2", "r3", "r4"))
  expect_message(detect_outlier_features(generate_bm(mad_mat), method = "MAD"),
                 "outlier (max coverage: 100)", fixed = TRUE)
  # quantile: 0.75 lands exactly on the 4th of 5 values -> cutoff 4, r4 is kept
  res_quantile <- detect_outlier_features(generate_bm(mad_mat), method = "quantile", threshold = 0.75)
  expect_equal(res_quantile$stats$binMatrix, c(r1 = 1, r2 = 2, r3 = 3, r4 = 4, outlier = 100))
  expect_equal(res_quantile$cutoffs, c(binMatrix = 4))
  expect_equal(res_quantile$remove, "outlier")
  expect_equal(res_quantile$keep, c("r1", "r2", "r3", "r4"))
})

test_that("[detect_outlier_features] report-only and union flags", {
  mad_mat <- matrix(c(1, 0, 3, 2, 100, 0, 2, 1, 4, 5), ncol = 2,
                    dimnames = list(c("r1", "r2", "r3", "r4", "outlier"), c("c1", "c2")))
  for (m in c("influence", "MAD", "quantile")) {
    res <- detect_outlier_features(generate_bm(mad_mat), method = m, threshold = NA)
    expect_equal(res$remove, character(0))
    expect_equal(res$keep, rownames(mad_mat))
    expect_equal(res$cutoffs, c(binMatrix = NA_real_))
  }
  expect_message(detect_outlier_features(generate_bm(mad_mat), threshold = NA), "report only")
  
  # running on lists gives union
  recalc_mat <- rbind(matrix(c(rep(1, 6)), ncol = 2,
                             dimnames = list(c("r1", "r2", "r3"), c("c1", "c2"))),
                      "outlier" = c(7, 1))
  cond_b <- recalc_mat
  cond_b["r1", ] <- c(7, 1)
  cond_b["outlier", ] <- c(1, 1)
  two_conds <- list(A = generate_bm(recalc_mat), B = generate_bm(cond_b))
  res <- detect_outlier_features(two_conds, threshold = 0.5)
  expect_setequal(res$remove, c("outlier", "r1"))
  expect_setequal(res$keep, c("r2", "r3"))
  expect_equal(names(res$stats), c("A", "B"))
  expect_message(detect_outlier_features(two_conds, threshold = 0.5),
                 "2 unique ids flagged, 2 are kept")
  # unnamed list gets condition_1, condition_2
  res_unnamed <- detect_outlier_features(unname(two_conds), threshold = 0.5)
  expect_equal(names(res_unnamed$stats), c("condition_1", "condition_2"))
})


test_that("[cluster_metagene] wrong inputs are caught", {
  skip_if_not_installed("fastcluster"); skip_if_not_installed("parallelDist")
  # k
  expect_error(cluster_metagene(example_mat, k = NA), "<k> must be")
  expect_error(cluster_metagene(example_mat, k = 1), "<k> must be")
  expect_error(cluster_metagene(example_mat, k = c(3, 4)), "<k> must be")
  expect_error(cluster_metagene(example_mat, k = 2.4), "<k> must be")
  # binmatrix
  expect_error(cluster_metagene(example_mat, k = 4), "must be a binMatrix")
  expect_error(cluster_metagene(list(), k = 4), "must be a binMatrix")
  expect_error(cluster_metagene(list(generate_bm(example_mat), example_mat), k = 4), 
               "must be a binMatrix")
  expect_error(cluster_metagene(list(name1 = generate_bm(example_mat), name1 = generate_bm(example_mat)), k = 4), 
               "names must be unique")
  # conditions
  expect_error(cluster_metagene(example_bms, k = 4, conditions = c("sample1", "sample1", "sam")), 
               "not in metagene data: sam")
  
  # rownames and binmat contents
  expect_error(cluster_metagene(generate_bm(matrix(0, nrow = 3, ncol = 3)), k = 4), 
               "need unique rownames")
  expect_error(cluster_metagene(generate_bm(matrix(0, nrow = 3, ncol = 3, 
              dimnames = list(c("r1", "r1", "r3"), c("c1", "c2", "c3")))), k = 4), 
               "need unique rownames")
  expect_error(cluster_metagene(
    list(m1 = generate_bm(matrix(0, nrow = 3, ncol = 3, dimnames = list(c("r1", "r2", "r3"), c("c1", "c2", "c3")))), 
         m2 = generate_bm(matrix(0, nrow = 3, ncol = 3, dimnames = list(c("r4", "r5", "r6"), c("c1", "c2", "c3"))))), k = 2), 
               "have the same feature set")
  expect_error(cluster_metagene(
    list(m1 = generate_bm(matrix(0, nrow = 3, ncol = 3, dimnames = list(c("r1", "r2", "r3"), c("c1", "c2", "c3")))), 
         m2 = generate_bm(matrix(0, nrow = 3, ncol = 2, dimnames = list(c("r1", "r2", "r3"), c("c1", "c2"))))), k = 2), 
    "number of bins")
  expect_error(cluster_metagene(
    list(m1 = generate_bm(matrix(0, nrow = 3, ncol = 3, dimnames = list(c("r1", "r2", "r3"), c("c1", "c2", "c3")))), 
         m2 = generate_bm(matrix(-1, nrow = 3, ncol = 3, dimnames = list(c("r1", "r2", "r3"), c("c1", "c2", "c3"))))), k = 2), 
    "contain positive")
  expect_error(cluster_metagene(
    list(m1 = generate_bm(matrix(0, nrow = 3, ncol = 3, dimnames = list(c("r1", "r2", "r3"), c("c1", "c2", "c3")))), 
         m2 = generate_bm(matrix(NA, nrow = 3, ncol = 3, dimnames = list(c("r1", "r2", "r3"), c("c1", "c2", "c3"))))), k = 2), 
    "finite values")
  expect_error(cluster_metagene(generate_bm(
    matrix(rep(c(0, 0, 1), 3), nrow = 3, ncol = 3, dimnames = list(c("r1", "r2", "r3"), c("c1", "c2", "c3")))), 
    k = 2), 
    "features left")
  
})

test_that("[cluster_metagene] output list structured as documented, conditions and normBy take effect", {
  skip_if_not_installed("fastcluster"); skip_if_not_installed("parallelDist")
  # checking all output fields
  res <- cluster_metagene(generate_bm(matrix(c(1, 1, 1, 2, 2, 2, 7, 4, 1, 8, 5, 2), byrow = TRUE, 
                   ncol = 3, dimnames = list(paste0("r", 1:4), paste0("c", 1:3)))), 
                   k = 2)
  expect_equal(res$clusters, list(cluster1 = c("r1", "r2"), cluster2 = c("r3", "r4")))
  expect_equal(res$no_coverage, character(0))
  expect_equal(res$k, 2)
  expect_s3_class(res$tree, "hclust")
  expect_equal(res$tree$labels, paste0("r", 1:4))
  expect_equal(unname(stats::cutree(res$tree, k = 2)), c(1, 1, 2, 2)) # recutting tree gives same clusters
  
  mat_zerocov <- matrix(c(0, 0, 0, 2, 2, 2, 7, 4, 1, 8, 5, 2), byrow = TRUE, 
                        ncol = 3, dimnames = list(paste0("r", 1:4), paste0("c", 1:3)))
  res_zerocov <- cluster_metagene(generate_bm(mat_zerocov), k = 2)
  expect_equal(res_zerocov$no_coverage, c("r1"))
  expect_message((cluster_metagene(generate_bm(mat_zerocov), k = 2)), "Dropping 1")
  expect_equal(unlist(res_zerocov$clusters, use.names = FALSE), c("r2", "r3", "r4"))
  
  # normby affects clusters
  shape_mat <- matrix(c(1, 2, 3,  10, 20, 30,  3, 2, 1,  30, 20, 10), byrow = TRUE, ncol = 3,
                      dimnames = list(c("grow_small", "grow_high", "decr_small", "decr_high"), paste0("c", 1:3)))
  by_direction <- list(cluster1 = c("grow_small", "grow_high"), cluster2 = c("decr_small", "decr_high"))
  by_val <- list(cluster1 = c("grow_small", "decr_small"), cluster2 = c("grow_high", "decr_high"))
  expect_equal(cluster_metagene(generate_bm(shape_mat), k = 2)$clusters, by_direction)
  expect_equal(cluster_metagene(generate_bm(shape_mat), k = 2, normBy = "max")$clusters, by_direction)
  expect_equal(cluster_metagene(generate_bm(shape_mat), k = 2, normBy = "none")$clusters, by_val) 
  
  # conditions determine which matrices are used for clustering
  binmats_dirs <- list(m1 = generate_bm(matrix(c(rep(c(1, 2, 3), 2), rep(c(3, 2, 1), 2)), byrow = TRUE, ncol = 3, dimnames = list(paste0("r", 1:4), paste0("c", 1:3)))), 
                       m2 = generate_bm(matrix(c(rep(c(1, 2, 3, 3, 2, 1), 2)), byrow = TRUE, ncol = 3, dimnames = list(paste0("r", 1:4), paste0("c", 1:3)))))
  
  expect_equal(cluster_metagene(binmats_dirs, k = 2, conditions = "m1")$clusters$cluster1, 
               c("r1", "r2"))
  expect_equal(cluster_metagene(binmats_dirs, k = 2, conditions = "m2")$clusters$cluster1, 
               c("r1", "r3"))
})



