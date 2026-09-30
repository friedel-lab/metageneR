# test_that("binwise_wilcox agrees with manual wilcox.test and p.adjust", {
#   set.seed(200)
#   a <- matrix(rnorm(200), nrow = 20, dimnames = list(paste0("gene", 1:20), paste0("b", 1:10)))
#   b <- matrix(rnorm(200), nrow = 20, dimnames = list(paste0("gene", 1:20), paste0("b", 1:10)))
#   res <- binwise_wilcox(a, b, p_adjust = "bonferroni")
#   
#   manual_p <- sapply(1:10, function(p) 
#     wilcox.test(a[, p], b[, p], paired = TRUE, exact = FALSE)$p.value)
#   
#   expect_equal(res$praw, manual_p)
#   expect_equal(res$padj, p.adjust(manual_p, method = "bonferroni"))
# })
# 
# test_that("binwise_wilcox pairs by rowname, not roworder", {# very important for PAIRED tests
#   set.seed(200)
#   a <- matrix(rnorm(200), nrow = 20, dimnames = list(paste0("gene", 1:20), paste0("b", 1:10)))
#   b <- matrix(rnorm(200), nrow = 20, dimnames = list(paste0("gene", 1:20), paste0("b", 1:10)))
#   b_shuffled <- b[sample(rownames(b)), , drop = FALSE]
#   expect_equal(binwise_wilcox(a, b), binwise_wilcox(a, b_shuffled))
# })
# 
# test_that("binwise_wilcox handles broken input", {
#   a <- matrix(1, nrow=20, ncol = 5, dimnames = list(paste0("gene", 1:20), paste0("b", 1:5)))
#   expect_equal(binwise_wilcox(a, a)$padj, rep(1, 5))
#   b <- a
#   rownames(b) <- paste0("tr", 1:20)
#   expect_error(binwise_wilcox(a, b), "no common rownames")
# })
# 
# # tests as proposed by claude for clustering, adding own tests, too
# # helper: aggregated-style binMatrix as produced by load_metagene_data()
# make_bm <- function(cov) {
#   binMatrixConstructor(cov = cov, libsize = 0, binLength = rep("100:2,500:6,100:2", nrow(cov)),
#                        attributes = list(file = NULL, norm.libsize = TRUE, norm.binlength = TRUE,
#                                          norm.sumShape = FALSE, merged = TRUE, norm.maxShape = FALSE, ratio = FALSE))
# }
# 
# early_shape <- c(2, 6, 9, 6, 2, 1, 1, 1, 1, 1)   # peak at bin 3
# late_shape  <- rev(early_shape)                  # peak at bin 8
# 
# # n noisy copies of a shape, each at a coverage level (a scalar or a sampler)
# shape_rows <- function(shape, n, prefix, level = function() stats::runif(1, 1, 100)) {
#   if(is.numeric(level)) { lv <- level; level <- function() lv }
#   m <- t(replicate(n, (shape + stats::rnorm(length(shape), 0, 0.3)) * level()))
#   m[m < 0] <- 0
#   dimnames(m) <- list(paste0(prefix, seq_len(n)), paste0("b", seq_along(shape)))
#   m
# }
# 
# test_that("cluster_metagene recovers planted shapes, drops zero rows, partitions the rest", {
#   skip_if_not_installed("fastcluster")
#   skip_if_not_installed("parallelDist")
#   set.seed(7)
#   cov <- rbind(shape_rows(early_shape, 35, "early"), shape_rows(late_shape, 25, "late"),
#                matrix(0, 3, 10, dimnames = list(paste0("zero", 1:3), paste0("b", 1:10))))
#   res <- suppressMessages(cluster_metagene(make_bm(cov), k = 2))
#   
#   expect_setequal(res$clusters$cluster1, paste0("early", 1:35))
#   expect_setequal(res$clusters$cluster2, paste0("late", 1:25))
#   expect_setequal(res$dropped, paste0("zero", 1:3))
#   expect_setequal(unlist(res$clusters), setdiff(rownames(cov), res$dropped))
#   expect_equal(dim(res$centers$binMatrix), c(2L, 10L))
#   expect_equal(which.max(res$centers$binMatrix["cluster1", ]), c(b3 = 3L))
#   expect_equal(which.max(res$centers$binMatrix["cluster2", ]), c(b8 = 8L))
#   expect_s3_class(res$tree, "hclust")
#   expect_setequal(res$tree$labels, unlist(res$clusters))
#   
#   by_max <- suppressMessages(cluster_metagene(make_bm(cov), k = 2, normBy = "max"))
#   expect_equal(lapply(by_max$clusters, sort), lapply(res$clusters, sort))
# })
# 
# test_that("cluster_metagene: normBy = 'none' splits by coverage level", {
#   skip_if_not_installed("fastcluster")
#   skip_if_not_installed("parallelDist")
#   set.seed(3)
#   cov <- rbind(shape_rows(early_shape, 20, "hi", level = 100), shape_rows(early_shape, 15, "lo", level = 1))
#   by_level <- suppressMessages(cluster_metagene(make_bm(cov), k = 2, normBy = "none"))
#   expect_setequal(by_level$clusters$cluster1, paste0("hi", 1:20))
#   expect_setequal(by_level$clusters$cluster2, paste0("lo", 1:15))
# })
# 
# test_that("cluster_metagene clusters conditions jointly on shared features", {
#   skip_if_not_installed("fastcluster")
#   skip_if_not_installed("parallelDist")
#   set.seed(11)
#   cov <- rbind(shape_rows(early_shape, 35, "early"), shape_rows(late_shape, 25, "late"))
#   # a feature silent in A but active in B; one silent in both
#   cov_a <- rbind(cov, induced = 0, silent = 0)
#   cov_b <- rbind(cov, induced = shape_rows(early_shape, 1, "x")[1, ], silent = 0)
#   data <- list(A = make_bm(cov_a), B = make_bm(cov_b))
#   
#   expect_message(res <- cluster_metagene(data, k = 2), "1 features with zero coverage")
#   expect_true("induced" %in% res$clusters$cluster1)              # kept, joins the early-peak cluster
#   expect_equal(res$dropped, "silent")
#   expect_named(res$centers, c("A", "B"))
#   expect_equal(dim(res$centers$B), c(2L, 10L))
#   
#   # conditions argument restricts and validates
#   sub <- suppressMessages(cluster_metagene(data, k = 2, conditions = "A"))
#   expect_named(sub$centers, "A")
#   expect_error(cluster_metagene(data, k = 2, conditions = "C"), "Conditions not in metagene data")
#   expect_error(cluster_metagene(list(A = make_bm(cov), B = make_bm(cov[, 1:9])), k = 2), "different features or bins")
#   expect_error(cluster_metagene(list(A = make_bm(cov), B = make_bm(cov[-1, ])), k = 2), "different features or bins")
# })
# 
# test_that("cluster_metagene keeps the level change between conditions (joint scaling)", {
#   skip_if_not_installed("fastcluster")
#   skip_if_not_installed("parallelDist")
#   set.seed(23)
#   same <- shape_rows(early_shape, 20, "same", level = 10)
#   up   <- shape_rows(early_shape, 15, "up", level = 10)
#   data <- list(A = make_bm(rbind(same, up)), B = make_bm(rbind(same, up * 10)))   # same shape everywhere, "up" is 10x in B
#   res <- suppressMessages(cluster_metagene(data, k = 2))
#   expect_setequal(res$clusters$cluster1, paste0("same", 1:20))
#   expect_setequal(res$clusters$cluster2, paste0("up", 1:15))
#   expect_error(cluster_metagene(list(A = make_bm(same), A = make_bm(same)), k = 2), "duplicate or empty condition names")
# })
# 
# test_that("cluster_metagene rejects bad k and bad values", {
#   skip_if_not_installed("fastcluster")
#   skip_if_not_installed("parallelDist")
#   set.seed(5)
#   cov <- rbind(shape_rows(early_shape, 10, "early"), shape_rows(late_shape, 10, "late"))
#   bm <- make_bm(cov)
#   expect_error(cluster_metagene(bm, k = 1), "<k> must be")
#   expect_error(cluster_metagene(bm, k = 2.5), "<k> must be")
#   expect_error(cluster_metagene(bm, k = Inf), "<k> must be")
#   expect_error(cluster_metagene(bm, k = 20), "features left to cluster")
#   neg <- cov; neg[1, 1] <- -1
#   expect_error(cluster_metagene(make_bm(neg), k = 2), "negative or non-finite")
# })
# 
# 
# # test for heatmap as proposed by claude
# # adding fixtures
# plotting_dir <- "out_plot"
# test_that("heatmap_binMatrix draws one band per id set", {
#   skip_if_not_installed("ComplexHeatmap")
#   skip_if_not_installed("circlize")
#   data <- load_metagene_data(example_run, condition_mapper = example_cond_mapper)
#   ids <- rownames(data[[1]]@cov)
#   id_sets <- list(top = ids[1:100], rest = c(ids[101:300], "not_an_id"))
#   
#   out_pdf <- file.path(plotting_dir, "heatmap_bands.pdf")
#   unlink(out_pdf)
#   expect_message(heatmap_binMatrix(out_pdf, metagene_data = data, id_sets = id_sets), "top = 100/100, rest = 200/201")
#   expect_true(file.exists(out_pdf))
#   
#   scratch <- file.path(plotting_dir, "heatmap_bands_fail.pdf")
#   expect_error(heatmap_binMatrix(scratch, metagene_data = data, id_sets = list(a = ids[1:10], b = ids[5:20])), "overlap")
#   expect_error(heatmap_binMatrix(scratch, metagene_data = data, id_sets = list(ids[1:10])), "unique names")
#   expect_error(heatmap_binMatrix(scratch, metagene_data = data, id_sets = list(a = ids[1:10], a = ids[11:20])), "unique names")
#   expect_error(heatmap_binMatrix(scratch, metagene_data = data, id_sets = list(a = ids[1:10], b = "not_an_id")), "None of the ids")
#   expect_false(file.exists(scratch))   # bands are validated before the PDF is opened
# })