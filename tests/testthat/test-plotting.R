# overview
# what to check:
# what wrong inputs can one give? does each one give a clear error?
# what does the method leave behind - return value, files, messages <- this can be tested
# is there an input i know the correct version of? if not, use 'snapshot'

# plot_metagene_from_binmatrix -> internal
## ... works (eg normByShapeSum not default or apply, is result the same)
## 
# args_for_metagene_plot
## prints the params - can i check this?
# plot_metagene_experiment
## data loading: metagene_data is loaded correctly OR is provided, respective error messages if not
## check config -> does the error appear?
## pairs are constructed correctly (manual list vs plot_pairs?) 
## axis_labels construction - rather test the metagene_axis_labels method?
## plotting: pairwise gives wilcox - can we check this somehow?
## libsize normalization is skipped
# plot_metagene_from_json
## subsetting retains all ids as wished: all in subset, not others, errors on empty resulting binmat
## different binMatrix_names in config than in the rds result in a error
## aggregate functions are recovered correctly
# plot_metagene_clusters
## first part should be same as plot_metagene_experiment, do i have to test that again?
## id sets check triggers error if empty
## idk how to check that the plotting worked

# using example_run from helper-example_run.R
md <- load_metagene_data(example_run, condition_mapper = example_cond_mapper)

plot_dir <- file.path(tempdir(), "test_plotting")
unlink(plot_dir, recursive = TRUE)
dir.create(plot_dir)

# plot_metagene_experiment
test_that("plot_metagene_experiment rejects wrong data settings", {
  expect_error(plot_metagene_experiment(plot_dir, file_tag = "test"), 
               "Provide either run_dir or metagene_data.")
  expect_error(plot_metagene_experiment(plot_dir, file_tag = "test", 
                                        run_dir = example_run, metagene_data = md), 
               "Provide either run_dir or metagene_data, not both.")
  md_noconf <- md
  attr(md_noconf, "config") <- NULL
  expect_error(plot_metagene_experiment(plot_dir, file_tag = "test", metagene_data = md_noconf), 
               "metagene_data has no config attribute")
})


test_that("plot_metagene_experiment: plot pairs and wilcox behaviour", {
  plot_metagene_experiment(plot_dir = file.path(plot_dir, "plot_all"), file_tag = "test", 
                           metagene_data = md, plot_pairs = "all")
  
  expect_equal(length(list.files(file.path(plot_dir, "plot_all"), pattern = "\\.pdf$")), 4)
  expect_equal(unlist(lapply(list.files(file.path(plot_dir, "plot_all"), pattern = "\\.json$", full.names = TRUE), 
                      function(json_file) jsonlite::read_json(json_file, simplifyVector = TRUE)$performWilcoxTest)), 
               c(FALSE, rep(TRUE, 3)))
  
  plot_metagene_experiment(plot_dir = file.path(plot_dir, "plot_noWilcox"), file_tag = "test", 
                           metagene_data = md, plot_pairs = "all", performWilcoxTest = FALSE)
  expect_equal(unlist(lapply(list.files(file.path(plot_dir, "plot_noWilcox"), pattern = ".json", full.names = TRUE), 
                             function(json_file) jsonlite::read_json(json_file, simplifyVector = TRUE)$performWilcoxTest)), 
               c(rep(FALSE, 4)))
  expect_error(plot_metagene_experiment(plot_dir = file.path(plot_dir, "plot_allWilcox"), file_tag = "test", 
                           metagene_data = md, plot_pairs = "all", performWilcoxTest = TRUE), 
               "needs exactly two conditions")
  
  plot_metagene_experiment(plot_dir = file.path(plot_dir, "plot_pairs"), file_tag = "test", 
                           metagene_data = md, plot_pairs = list(c("DMSO", "FP 25 min")))
  expect_equal(list.files(file.path(plot_dir, "plot_pairs"), pattern = "\\.pdf$"), 
               c("metagene_all_test.pdf", "metagene_test_DMSO_vs_FP_25_min.pdf"))
  
  expect_error(plot_metagene_experiment(plot_dir, file_tag = "test", 
                                        metagene_data = md, plot_pairs = list(c("random", "FP 25 min"))), 
               "contains unknown condition")
  expect_error(plot_metagene_experiment(plot_dir, file_tag = "test", 
                                        metagene_data = md, plot_pairs = list(c("random"))), 
               "elements at index")
})


# plot_metagene_from_json

## generate input
plot_metagene_experiment(plot_dir = file.path(plot_dir, "plot_for_config"), file_tag = "test", 
                         metagene_data = md, plot_pairs = "all")
config_path <- file.path(plot_dir, "plot_for_config", "all_test.json")
config_text <- jsonlite::read_json(config_path, simplifyVector = TRUE)
config_text$binMatrixList_names <- NULL
config_binmatNamesNull_path <- tempfile(fileext = ".json")
jsonlite::write_json(config_text, config_binmatNamesNull_path, auto_unbox = TRUE)
config_binmatNamesDifferent_path <- tempfile(fileext = ".json")
config_text$binMatrixList_names <- c("DMSO", "other_cond", "FP 25 min")
jsonlite::write_json(config_text, config_binmatNamesDifferent_path, auto_unbox = TRUE)


test_that("plot_metagene_from_json throws errors on wrong input", {
  expect_error(plot_metagene_from_json(plot_dir, file_tag = NULL, path_to_binMatrixList = "test"), 
               "RDS object not found")
  expect_error(plot_metagene_from_json(plot_dir, file_tag = NULL, path_to_binMatrixList = example_run), 
               "Not an RDS file")
  expect_error(plot_metagene_from_json(plot_dir, file_tag = NULL, 
                                       path_to_binMatrixList = file.path(example_run, "matrix_aggr_with_mean.Rds"), 
                                       json_file = file.path(example_run, "random.json")), 
               "JSON file not found")
  expect_error(plot_metagene_from_json(plot_dir, file_tag = NULL, path_to_binMatrixList = file.path(example_run, "matrix_aggr_with_mean.Rds"), 
                                       json_file = config_path, ids_to_subset = c("test1", "test2")), 
               "of the requested ids in")
  expect_error(plot_metagene_from_json(plot_dir, file_tag = NULL, path_to_binMatrixList = file.path(example_run, "matrix_aggr_with_mean.Rds"), 
                                       json_file = config_binmatNamesNull_path), 
               "not have binMatrixList_names")
  expect_error(plot_metagene_from_json(plot_dir, file_tag = NULL, path_to_binMatrixList = file.path(example_run, "matrix_aggr_with_mean.Rds"), 
                                       json_file = config_binmatNamesDifferent_path), 
               "not comply with RDS")
  
})

config_aggrFun_path <- tempfile(fileext = ".json")
config_text$aggregateFun <- "function(x) mean(x, trim = 0.1)"
config_text$binMatrixList_names <- c("DMSO", "FP 12.5 min", "FP 25 min")
jsonlite::write_json(config_text, config_aggrFun_path, auto_unbox = TRUE)

config_aggrFunBroken_path <- tempfile(fileext = ".json")
config_text$aggregateFun <- "this function is a scam"
jsonlite::write_json(config_text, config_aggrFunBroken_path, auto_unbox = TRUE)

test_that("plot_metagene_from_json aggregateFun can be passed, replotting changes nothing except file_tag", {
  expect_message(plot_metagene_from_json(file.path(plot_dir, "plot_json"), file_tag = "funParams", path_to_binMatrixList = file.path(example_run, "matrix_aggr_with_mean.Rds"), 
                          json_file = config_aggrFun_path), 
               "restored from text")
  expect_error(plot_metagene_from_json(file.path(plot_dir, "plot_json"), file_tag = "funParams_broken", path_to_binMatrixList = file.path(example_run, "matrix_aggr_with_mean.Rds"), 
                          json_file = config_aggrFunBroken_path), 
               "neither the name of a function")
  # aggregateFun over JSON content
  expect_no_error(plot_metagene_from_json(file.path(plot_dir, "plot_json"), file_tag = "funParams_overwrite", path_to_binMatrixList = file.path(example_run, "matrix_aggr_with_mean.Rds"), 
                                       json_file = config_aggrFunBroken_path, 
                                       aggregateFun = function(x) mean(x, trim = 0.1)))
  
  expect_no_error(plot_metagene_from_json(file.path(plot_dir, "plot_json"), file_tag = "smoothed", path_to_binMatrixList = file.path(example_run, "matrix_aggr_with_mean.Rds"), 
                                       json_file = config_path, smooth = smooth))
  
  
  # testing median too, replotting changes nothing but the file_tag 
  plot_metagene_experiment(file.path(plot_dir, "plot_json"), "median", 
                           metagene_data = md, aggregateFun = "median")
  plot_metagene_from_json(file.path(plot_dir, "plot_json"), file_tag = "replot_median", 
                          path_to_binMatrixList = file.path(example_run, "matrix_aggr_with_mean.Rds"), 
                          json_file = file.path(plot_dir, "plot_json", "all_median.json"))
  
  og_config <- jsonlite::read_json(file.path(plot_dir, "plot_json", "all_median.json"), simplifyVector = TRUE)
  og_config$file_tag <- "replot_median" # set to new name, everything else should be exactly the same
  expect_equal(og_config, jsonlite::read_json(file.path(plot_dir, "plot_json", "replot_median.json"), simplifyVector = TRUE))
})

test_that("plot_metagene_clusters errors on bad inputs and uses sets correctly", {
  # first few tests same as for plot_metagene_experiemnt bc it has the same logic
  expect_error(plot_metagene_clusters(plot_dir, file_tag = "clusterTest", id_sets = list(set1 = c(), set2 = c())), 
               "Provide either run_dir or metagene_data.")
  expect_error(plot_metagene_clusters(plot_dir, file_tag = "clusterTest", id_sets = list(set1 = c(), set2 = c()),
                                        run_dir = example_run, metagene_data = md), 
               "Provide either run_dir or metagene_data, not both.")
  md_noconf <- md
  attr(md_noconf, "config") <- NULL
  expect_error(plot_metagene_clusters(plot_dir, file_tag = "clusterTest", id_sets = list(set1 = c(), set2 = c()),
                                      metagene_data = md_noconf), 
               "metagene_data has no config attribute")
  
  # check ids (no duplicates, numbers are correct)
  real_ids <- c("0610010K14Rik-NM_145758", "1600012H06Rik-NM_001083881", "1700008K24Rik-NR_038144", 
                "Septin8-NM_001361968", "Lsr-NM_001164184", "Ecsit-NM_001253897")
  constructed_sets <- list(set1 = c(real_ids[1:4], "random", "idx"), 
                           set2 = c(real_ids[5:6], real_ids[6], "duplicate", "idxx"))
  expect_message(plot_metagene_clusters(file.path(plot_dir, "clustering"), file_tag = "two_sets", metagene_data = md, 
                         id_sets = constructed_sets), 
                 "set2 has 2 of 4 ids in the data")
  # check that the plot exists
  expect_true(file.exists(file.path(plot_dir, "clustering", "metagene_clusters_two_sets.pdf")))
  
  expect_error(plot_metagene_clusters(file.path(plot_dir, "clustering"), file_tag = "sets", metagene_data = md, 
                                      id_sets = list(set1 = c("Septin8", "Ecsit"))), 
               "none of the ids")
})

test_that("args_for_metagene_plot prints only wanted args", {
  out <- capture.output(args_for_metagene_plot())
  expect_true(any(grepl("^normByShapeSum :", out)))
  expect_false(any(grepl("^binMatrixList : ", out)))
  
  expect_error(args_for_metagene_plot("leg"), "Not a plotting argument: leg.")
  
  out <- capture.output(args_for_metagene_plot("legendPos"))
  expect_true(any(grepl("^legendPos :", out)))
  expect_false(any(grepl("^legendInset : ", out)))
}) 

# create dir
loading_dir <- file.path(tempdir(), "test_loading")
unlink(loading_dir, recursive = TRUE)
dir.create(loading_dir)
# prep input
dir.create(file.path(loading_dir, "no_cov"))
file.copy(file.path(example_run, "config.json"), file.path(loading_dir, "no_cov"))

test_that("load_metagene_data checks for input and subsetting", {
  # directories
  expect_error(load_metagene_data("random_dir"), "dir does not exist")
  expect_error(load_metagene_data(loading_dir), "config.json does not exist")
  expect_error(load_metagene_data(file.path(loading_dir, "no_cov")), "No coverage files found")
  # mapper
  mapper_corrupt <- data.frame()
  expect_error(load_metagene_data(example_run, condition_mapper = mapper_corrupt), "required columns")
  mapper_corrupt_samples <- example_cond_mapper
  mapper_corrupt_samples$display_name <- "anysample"
  expect_error(load_metagene_data(example_run, condition_mapper = mapper_corrupt_samples), 
               "conditions not found")
  # subsetting
  expect_error(load_metagene_data(example_run, example_cond_mapper, ids_to_subset = c("id1", "id2")), 
               "None of the requested ids in")
  
})

test_that("load_metagene_data loads the full data", {
  md_check <- load_metagene_data(example_run, example_cond_mapper)
  expect_equal(names(md_check), example_cond_mapper$display_name)
  expect_false(is.null(attr(md_check, "config")))
  expect_false(is.null(attr(md_check, "condition_mapper")))
  md_subset <- load_metagene_data(example_run, example_cond_mapper, ids_to_subset = 
                                    c("0610010K14Rik-NM_145758", "1700010I02Rik-NR_040587", "anyid"))
  expect_setequal(rownames(md_subset[[1]]@cov), c("0610010K14Rik-NM_145758", "1700010I02Rik-NR_040587"))
})

test_that("load_metagene_data can skip/run library size normalization", {
  data_noLib <- load_metagene_data(example_run, condition_mapper = example_cond_mapper, 
                                   overwrite_rds_objects = TRUE, normByLibSize = FALSE)
  data_Lib <- load_metagene_data(example_run, condition_mapper = example_cond_mapper, 
                                   overwrite_rds_objects = TRUE, normByLibSize = TRUE)
  expect_true(file.exists(file.path(example_run, "matrix_aggr_with_mean_nolibnorm.Rds")))
  libsize_dmso <- read.table(file.path(example_run, "out", "DMSO_Plus.sum.tsv"), header = TRUE)[[1]]
  expect_equal(data_noLib$DMSO@cov * (10^9/libsize_dmso), data_Lib$DMSO@cov)
})


# get_metagene_profiles
test_that("get_metagene_profiles handling wrong input", {
  expect_error(get_metagene_profiles(), "Provide either")
  expect_error(get_metagene_profiles(run_dir = "test", metagene_data = list()), "not both")
  # rest of the data loading is handled by load_metagene_data
})

test_that("get_metagene_profiles output and formatting", {
  # shape calculation
  meta_wide <- get_metagene_profiles(metagene_data = md)
  expect_setequal(colnames(meta_wide), c("bin", names(md)))
  expect_equal(meta_wide$DMSO, unname(colMeans(md$DMSO@cov)))
  meta_long <- get_metagene_profiles(metagene_data = md, format = "long")
  expect_equal(meta_long$value[meta_long$condition == "DMSO"], meta_wide$DMSO)
  expect_equal(get_metagene_profiles(metagene_data = md, aggregateFun = "median")$DMSO, 
               unname(apply(md$DMSO@cov, 2, median)))
})


# heatmap_binMatrix
hm_dir <- file.path(plot_dir, "heatmap_tests")
test_that("heatmap_binMatrix catches wrong inputs", {
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")
  expect_error(heatmap_binMatrix("test.pdf"), "Provide either")
  expect_error(heatmap_binMatrix(file.path(hm_dir, "test.pdf"), run_dir = "test", metagene_data = list()), 
               "not both")
  # all possible id_sets
  expect_error(heatmap_binMatrix(file.path(hm_dir, "test.pdf"), metagene_data = md, 
                                 id_sets = c("id1", "id2")), 
               "must be a list of character vectors")
  expect_error(heatmap_binMatrix(file.path(hm_dir, "test.pdf"), metagene_data = md, 
                                 id_sets = list()), 
               "must be a list of character vectors")
  expect_error(heatmap_binMatrix(file.path(hm_dir, "test.pdf"), metagene_data = md, 
                                 id_sets = list(c("id1", "id2"), c("a", "b"))), 
               "must be a list of character vectors")
  expect_error(heatmap_binMatrix(file.path(hm_dir, "test.pdf"), metagene_data = md, 
                                 id_sets = list(nameA = c("id1", "id2"), nameA = c("a", "b"))), 
               "must be a list of character vectors")
  expect_error(heatmap_binMatrix(file.path(hm_dir, "test.pdf"), metagene_data = md, 
                                 id_sets = list(nameA = c("id1", "id2"), nameB = c(NA, "gene"))), 
               "contain NA")
  expect_error(heatmap_binMatrix(file.path(hm_dir, "test.pdf"), metagene_data = md, 
                                 id_sets = list(nameA = c("id1", "id2"), nameB = c("gene"))), 
               "None of the ids of")
})

test_that("heatmap_binMatrix generates output and filters correctly", {
  skip_if_not_installed("ComplexHeatmap")
  skip_if_not_installed("circlize")
  out_hm <- heatmap_binMatrix(file.path(hm_dir, "test.pdf"), metagene_data = md, 
                    id_sets = list(groupA = c("0610010K14Rik-NM_145758", "0610043K17Rik-NR_040640", "0610043K17Rik-NR_040640"), 
                                   groupB = c("Accs-NM_001290782")))
  expect_equal(out_hm, file.path(hm_dir, "test.pdf"))
  expect_true(file.exists(out_hm))
  expect_message(heatmap_binMatrix(file.path(hm_dir, "test.pdf"), metagene_data = md, 
                                   id_sets = list(groupA = c("0610010K14Rik-NM_145758", "0610043K17Rik-NR_040640", "0610043K17Rik-NR_040640"), 
                                                  groupB = c("Accs-NM_001290782"))), 
                 "groupA = 2/2, groupB = 1/1") # subsetting works
  expect_error(heatmap_binMatrix(file.path(hm_dir, "test.pdf"), metagene_data = md, 
                                   id_sets = list(groupA = c("0610010K14Rik-NM_145758", "0610043K17Rik-NR_040640"), 
                                                  groupB = c("0610010K14Rik-NM_145758"))), 
                 "can only be in one list")
})

test_that("metagene_axis_labels derives labels from the binning config", {
  cfg <- list(bin_genome = list(bins = 5, fixedBinSizeUpstream = "100:10", fixedBinSizeDownstream = "100:10"))
  
  # full binned length shown: kb labels outside, body starts/ends without 0%/100%
  full <- metagene_axis_labels(cfg, "TSS", "TTS", NULL, NULL, NULL, NULL)
  expect_equal(full$labels, c("", "20%", "40%", "60%", "80%", ""))
  expect_equal(full$fixedLabelsStart, c("-1kb", "-0.5kb", "TSS"))
  expect_equal(full$fixedLabelsEnd, c("TTS", "0.5kb", "1kb"))
  expect_equal(full$fixedLabelsStartTotalBins, 10L)
  expect_equal(full$fixedLabelsEndTotalBins, 10L)
  
  # upstream region shorter than binned: ticks extend into the body, 0% label kept
  part <- metagene_axis_labels(cfg, "TSS", "TTS", NULL, NULL, 500, NULL)
  expect_equal(part$labels, c("0%", "20%", "40%", "60%", "80%", ""))
  expect_equal(part$fixedLabelsStart, c("-500", "TSS", "500"))
  expect_equal(part$fixedLabelsEnd, full$fixedLabelsEnd)
  down <- metagene_axis_labels(cfg, "TSS", "TTS", NULL, NULL, NULL, 500)
  expect_equal(down$labels, c("", "20%", "40%", "60%", "80%", "100%"))
  expect_equal(down$fixedLabelsEnd, c("-500", "TTS", "500"))
  
  # user labels pass through, no fixed bins gives full body labels and no fixed labels
  own <- metagene_axis_labels(cfg, "TSS", "TTS", NULL, NULL, NULL, NULL, fixedLabelsStart = c("a", "b"))
  expect_equal(own$fixedLabelsStart, c("a", "b"))
  none <- metagene_axis_labels(list(bin_genome = list(bins = 3)), "TSS", "TTS", NULL, NULL, NULL, NULL)
  expect_equal(none$labels, c("0%", "33%", "66%", "100%"))
  expect_null(none$fixedLabelsStart)
  expect_equal(none$fixedLabelsStartTotalBins, 0)
  
  expect_error(metagene_axis_labels(cfg, "TSS", "TTS", NULL, NULL, 2000, NULL), 
               "upstream_bp must be <= fixed upstream")
})


test_that("fun_name finds names of package functions, primitives and S4 generics, none for user functions", {
  expect_equal(fun_name(mean), "mean")
  expect_equal(fun_name(stats::median), "median")
  expect_equal(fun_name(stats::smooth), "smooth")
  expect_equal(fun_name(sum), "sum")
  expect_equal(fun_name("median"), "median")
  expect_error(fun_name(c("mean", "median")), "single string")
  expect_null(fun_name(function(x) mean(x, trim = 0.1)))
  # an S4 generic, as IRanges/BiocGenerics put on the search path for median and mean
  expect_equal(fun_name(methods::show), "show")
  expect_equal(getFuncName(methods::show), "show")
  # session variables in user code are reported when the JSON is written
  tr <- 0.1
  expect_warning(fun_text(function(x) mean(x, trim = tr), "aggregateFun"), "tr")
})

test_that("modifyArgs keeps NULL", {
  og <- list(paramA = 3, paramB = "test", paramC = "x")
  expect_equal(modifyArgs(og, list(paramA = "new", paramB = NULL)), 
               list(paramA = "new", paramB = NULL, paramC = "x"))
})
