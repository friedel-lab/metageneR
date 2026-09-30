
true_rds <- "data/example_run_aggr_with_mean.Rds"
produced_rds <- file.path(example_run, "matrix_aggr_with_mean.Rds")

plotting_dir <- "out_plot"

test_that("Plotting", {
  plot_metagene_experiment(plot_dir = plotting_dir, run_dir = example_run,
                           plot_prefix = "example", title = "example",
                           condition_mapper= example_cond_mapper, legendPos = "top", 
                           normByShapeSum = FALSE, normByShapeMax = FALSE, overwrite_rds_objects=T)
  expect_equal(readRDS(produced_rds),
               readRDS(true_rds))
})

# new tests for labels and clustering as proposed by claude
# adding others later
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
  
  expect_error(metagene_axis_labels(cfg, "TSS", "TTS", NULL, NULL, 2000, NULL), "must be <= upstreamLength")
})

test_that("plot_metagene_clusters writes one PDF with a panel per id set", {
  data <- load_metagene_data(example_run, condition_mapper = example_cond_mapper)
  ids <- rownames(data[[1]]@cov)
  half <- seq_len(length(ids) %/% 2)
  id_sets <- list(first_half = ids[half], second_half = ids[-half])
  
  out_pdf <- file.path(plotting_dir, "metagene_clusters_halves.pdf")
  unlink(out_pdf)
  expect_message(plot_metagene_clusters(plotting_dir, "halves", id_sets, metagene_data = data), "first_half: ")
  expect_true(file.exists(out_pdf))
  
  expect_error(plot_metagene_clusters(plotting_dir, "x", list(ids[half]), metagene_data = data), "named list")
  expect_error(plot_metagene_clusters(plotting_dir, "x", list(none = c("not_an_id")), metagene_data = data), "None of the ids")
  expect_warning(plot_metagene_clusters(plotting_dir, "halves", id_sets, metagene_data = data, palette = "black"), "Ignoring arguments")
})