# helpers
make_tmp <- function(label) {
  d <- file.path(tempdir(), paste0("bin_genome_smoke_", label))
  unlink(d, recursive = TRUE)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}

write_gz <- function(lines, file) {
  outfile <- gzfile(file, "w")
  writeLines(lines, outfile)
  close(outfile)
}

# bt_genomecov
# bw_to_bedgraph
# bed_to_bedgraph
# abs_bedgraph
# decompress_bedgraph_gz
# strip_bedgraph_header


# bt_genomecov
test_that("bt_genomecov works", {
  bedtools_path <- Sys.which("bedtools")
  if (bedtools_path == "") testthat::skip("bedtools not found on PATH")
  bamfile <- system.file("extdata", "ex1.bam", package = "Rsamtools")
  reference <- data.table::fread(file.path("out_ref", "bedtools", "ex1.bedgraph"), header = FALSE)
  tmp <- make_tmp("genomecov")
  # returns coverage as data table
  expect_equal(bt_genomecov(bamfile), reference)
  expect_equal(bt_genomecov(bamfile, stranded = 1), 
               list(pos = data.table::fread(file.path("out_ref", "bedtools", "ex1_pos.bedgraph"), header = FALSE), 
                    neg = data.table::fread(file.path("out_ref", "bedtools", "ex1_neg.bedgraph"), header = FALSE)))
  # .bedgraph extension is stripped
  out <- bt_genomecov(bamfile, output_file = file.path(tmp, "ex1.bedgraph"))
  expect_equal(out, file.path(tmp, "ex1.bedgraph"))
  expect_equal(data.table::fread(out, header = FALSE), reference)
  # error on run with missing genome file
  expect_error(bt_genomecov("reads.bed"), "genome")
})

# bw_to_bedgraph
# argument checks only, they fire before the executable is called
test_that("bw_to_bedgraph checks its arguments", {
  expect_error(bw_to_bedgraph("signal.bedgraph"))
  expect_error(bw_to_bedgraph("signal.bw", start = 0), "chrom")
})


# bed_to_bedgraph
test_that("bed_to_bedgraph works", {
  tmp <- make_tmp("bed")
  bed <- file.path(tmp, "in.bed")
  
  # split by strand, sorted, touching intervals are no overlap, overlap across strands is fine
  writeLines(c("chr1\t10\t20\ta\t5\t+", "chr1\t0\t10\tb\t2\t+", "chr1\t5\t15\tc\t7\t-"), bed)
  res <- bed_to_bedgraph(bed)
  expect_equal(res$pos$start, c(0, 10))
  expect_equal(res$pos$score, c(2, 5))
  expect_equal(res$neg$score, 7)
  
  # writes the same result to two files
  out <- bed_to_bedgraph(bed, output_file = file.path(tmp, "out.bedgraph"))
  expect_equal(out, file.path(tmp, c("out_pos.bedgraph", "out_neg.bedgraph")))
  cols <- c("chr", "start", "end", "score")
  expect_equal(data.table::fread(out[1], header = FALSE, col.names = cols), res$pos)
  expect_equal(data.table::fread(out[2], header = FALSE, col.names = cols), res$neg)
  
  # error on overlap within a strand
  writeLines(c("chr1\t0\t10\ta\t1\t+", "chr1\t5\t15\tb\t1\t+"), bed)
  expect_error(bed_to_bedgraph(bed), "overlapping")
  
  # error on bad strand or score column
  writeLines(c("chr1\t0\t10\ta\t1\t+", "chr1\t10\t20\tb\t1\t."), bed)
  expect_error(bed_to_bedgraph(bed), "Strand")
  writeLines(c("chr1\t0\t10\ta\tx\t+", "chr1\t10\t20\tb\ty\t-"), bed)
  expect_error(bed_to_bedgraph(bed), "Score")
})


# abs_bedgraph
test_that("abs_bedgraph works", {
  tmp <- make_tmp("abs")
  input <- file.path(tmp, "in.bedgraph")
  
  # run fails on wrong/empty input
  expect_error(abs_bedgraph(input), "does not exist")
  writeLines("chr1\t0\t10\tx", input)
  expect_error(abs_bedgraph(input), "not a bedgraph")
  writeLines("chr1\t0\t10\t3\tanotherCol", input)
  expect_error(abs_bedgraph(input), "not a bedgraph")
  
  # mixed values generate error
  writeLines(c("chr1\t0\t10\t-3", "chr1\t10\t20\t5", "chr2\t0\t10\t-1"), input)
  expect_error(abs_bedgraph(input), "has positive and negative")
  
  # score column is changed, everything else is untouched
  writeLines(c("chr1\t0\t10\t-3", "chr1\t10\t20\t-5", "chr2\t0\t10\t-1"), input)
  res <- abs_bedgraph(input)
  expect_equal(res[[4]], c(3, 5, 1))
  expect_equal(res[, 1:3], data.table::fread(input, header = FALSE)[, 1:3])
  
  # same result written to file
  out <- abs_bedgraph(input, output_file = file.path(tmp, "out.bedgraph"))
  expect_equal(out, file.path(tmp, "out.bedgraph"))
  expect_equal(data.table::fread(out, header = FALSE), res)
  
  # file without negative values stays unchanged
  writeLines(c("chr1\t0\t10\t3", "chr1\t10\t20\t5"), input)
  expect_equal(abs_bedgraph(input), data.table::fread(input, header = FALSE))
  out <- abs_bedgraph(input, output_file = file.path(tmp, "out_nochange"))
  expect_equal(readLines(out), readLines(input))
})


# decompress_bedgraph_gz
test_that("decompress_bedgraph_gz works", {
  in_dir <- make_tmp("gz_in")
  out_dir <- file.path(make_tmp("gz"), "out")
  lines_a <- c("chr1\t0\t10\t1", "chr1\t10\t20\t2")
  write_gz(lines_a, file.path(in_dir, "a.bedgraph.gz"))
  write_gz("chr2\t0\t10\t4", file.path(in_dir, "b.bedgraph.gz"))
  write_gz("not a bedgraph", file.path(in_dir, "other.txt.gz"))
  
  # only .bedgraph.gz files, output folder is created
  out <- decompress_bedgraph_gz(in_dir, out_dir)
  expect_equal(out, file.path(out_dir, c("a.bedgraph", "b.bedgraph")))
  expect_equal(readLines(out[1]), lines_a)
  
  # existing output is not overwritten
  writeLines("changed", out[1])
  decompress_bedgraph_gz(in_dir, out_dir)
  expect_equal(readLines(out[1]), "changed")
  
  # grep_pattern filters, default output is in place
  out <- decompress_bedgraph_gz(in_dir, grep_pattern = "^a")
  expect_equal(out, file.path(in_dir, "a.bedgraph"))
  expect_false(file.exists(file.path(in_dir, "b.bedgraph")))
  
  # nothing to do
  expect_equal(decompress_bedgraph_gz(make_tmp("gz_empty")), character())
})


# strip_bedgraph_header
test_that("strip_bedgraph_header works", {
  tmp <- make_tmp("strip")
  input <- file.path(tmp, "in.bedgraph")
  data_lines <- c("chr1\t0\t10\t1", "chr1\t10\t20\t2", "chr1\t20\t30\t3")
  
  # header lines removed, same result written to file
  writeLines(c("# comment", "track type=bedGraph", "browser position chr1", data_lines), input)
  res <- strip_bedgraph_header(input)
  expect_equal(res[[4]], c(1, 2, 3))
  out <- strip_bedgraph_header(input, output_file = file.path(tmp, "out.bedgraph"))
  expect_equal(out, file.path(tmp, "out.bedgraph"))
  expect_equal(readLines(out), data_lines)
  
  # file without header stays unchanged
  writeLines(data_lines, input)
  out <- strip_bedgraph_header(input, output_file = file.path(tmp, "out_nochange"))
  expect_equal(readLines(out), readLines(input))
  
  # error on file with header lines only
  writeLines(c("# comment", "track type=bedGraph"), input)
  expect_error(strip_bedgraph_header(input), "No data lines")
})
