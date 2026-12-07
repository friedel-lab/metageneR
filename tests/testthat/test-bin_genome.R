# Settings

main_folder <- system.file("extdata", "example_input", package = "metageneR")
inputDir <- file.path(main_folder, "bedgraphs")
inputDirUnstranded <- file.path(main_folder, "bedgraphs_unstranded")
annotation <- file.path(main_folder, "annotation.bed")
outDir <- file.path(tempdir(), "smoke")
refDir <- "out_ref/smoke"

# redirecting cache to a tmp dir 
# validate_seqnames writes to cache and tests would leave a trace :(
withr::local_envvar(R_USER_CACHE_DIR = file.path(tempdir(), "cache"), .local_envir = teardown_env())

make_tmp <- function(label) {
  d <- file.path(tempdir(), paste0("smoke_", label))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}

compare_dirs <- function(refDir, outDir) {
  ref_files <- list.files(file.path(refDir, "out"), full.names = FALSE)
  for (name in ref_files) {
    expect_equal(
      data.table::fread(file.path(outDir, "out", name)),
      data.table::fread(file.path(refDir, "out", name)),
      info = paste("Mismatch in file:", name)
    )
  }
}

generic_binGenome <- function(input_dir, strand = 1, output_dir = tempfile("out_"), label = "checks", ...) {
  suppressMessages(bin_genome(input_dir = input_dir, strand = strand, annotation = annotation, 
                              output_dir = output_dir, bins = 200, fixedBinSizeUpstream = "50:60", fixedBinSizeDownstream = "50:80", 
                              cores = 8, 
                              tmpDir = make_tmp(label), ...)) # set tmpDir to avoid java writing to system default
}

generate_fake_files <- function(files, chrName = "chr15", otherLines = NULL){
  curdir <- tempfile("fake_input_")
  dir.create(curdir)
  for(f in files) {
    if(!is.null(otherLines)) {
      writeLines(otherLines, file.path(curdir, f))
    } else {
      writeLines(paste0(chrName, "\t0\t10\t2"), file.path(curdir, f))
    }
    
  }
  return(curdir)
}

generate_fake_bedgraph <- function(chrName = "chr15", otherLines = NULL){
  file <- tempfile(chrName, fileext = ".bedgraph")
  if(!is.null(otherLines)) {
    write(otherLines, file)
  } else {
    write(paste0(chrName, "\t0\t10\t2"), file)
  }
  return(file)
}

generate_fake_bigwig <- function(scores, chrName = "chr1", fileName = "sample.bw") {
  curdir <- tempfile("fake_bw_")
  dir.create(curdir)
  starts <- (seq_along(scores) - 1) * 10 + 1
  gr <- GenomicRanges::GRanges(paste0(chrName, ":", starts, "-", starts + 9), score = scores,
                               seqlengths = setNames(1000, chrName))
  rtracklayer::export.bw(gr, file.path(curdir, fileName))
  return(curdir)
}

# tests overview

# set_binGenome_path
## executable: can be set, error on missing file or sh/jar

# bin_genome
## args parsed correctly (ignore file checks, focus on strand, strand pattern, grep pattern)
## folders generated/overwritten (check if existing dir gives the overwriting warning)
## config called with correct content?
## files are processed correctly, .bedgraph filter works, .gz + normal gives normal, .gz alone gives error
## strand handling (1 -> first word is pos, -1 -> reverse, 0 -> all files in group; check if files respect strand names)
## returns output dir

# too_small_warns_by_sample
# validate_seqnames
# (clear_validation_cache)

################################################################################

################################################################################
# set_binGenome_path
test_that("shipped genomeBinner.jar found, missing jar or wrong type give error", {
  expect_no_error(set_binGenome_path(system.file("binGenome_environment", "genomeBinner.jar", package = "metageneR")))
  expect_error(set_binGenome_path(system.file("binGenome_environment", "notthejar.jar", package = "metageneR")), "Invalid binGenome.sh path")
  txtfile <- tempfile("testjar", fileext = ".txt")
  file.create(txtfile)
  expect_error(set_binGenome_path(txtfile), "file should be a shell executable")
})

################################################################################
# bin_genome

## args parsed correctly (ignore file checks, focus on strand, strand pattern, grep pattern)
test_that("args (strand, strand_pattern, grep_pattern) are validated", {
  expect_error(generic_binGenome(inputDir, strand = 2), "argument for strand")
  expect_error(generic_binGenome(inputDir, strand = "cat"), "argument for strand") # "1" would work
  expect_no_error(generic_binGenome(inputDir, strand = "1"))
  expect_error(generic_binGenome(inputDir, strand_pattern = "pos"), "format for strand_pattern")
  expect_error(generic_binGenome(inputDir, grep_pattern = "catsAndDogs"), "No bedgraph files")
  expect_error(generic_binGenome(inputDir, grep_pattern = "pos"), "files match 'neg'")
})

## folders generated/overwritten (check if existing dir gives the overwriting warning)
test_that("existing output_dir generates warning when overwriting", {
  out <- tempfile("out_")
  dir.create(out)
  expect_warning(
    expect_error(generic_binGenome(input_dir = inputDir, output_dir = out, grep_pattern = "catsAndDogs"), "No bedgraph files"), 
    "Overwriting the output directory")
})


## config called with correct content?
## returns output dir
## directly also testing stranded = 1
test_that("bin_genome with strand = 1 (regular stranded) AND config is written, output_dir is returned", {
  outDirStrand1 <- paste0(outDir, "_strand1")
  expect_equal(generic_binGenome(inputDir, strand = 1, output_dir = outDirStrand1, label = "strand1"), outDirStrand1)
  compare_dirs("out_ref/smoke_strand1", outDirStrand1)
  
  corr_conf <- jsonlite::read_json(file.path(outDirStrand1, "config.json"))$bin_genome
  expect_equal(corr_conf$strand, 1)
  expect_equal(corr_conf$bins, 200)
  expect_equal(corr_conf$strand_pattern, "pos/neg")
  expect_equal(corr_conf$fixedBinSizeUpstream, "50:60")
  expect_equal(corr_conf$fixedBinSizeDownstream, "50:80")
  expect_equal(corr_conf$cores, 8)
})

## -> rest of the strand handling 
## strand handling (1 -> first word is pos, -1 -> reverse, 0 -> all files in group; check if files respect strand names)

test_that("bin_genome with strand = -1 (reverse-stranded)", {
  outDirStrandM1 <- paste0(outDir, "_strandm1")
  expect_no_error(generic_binGenome(inputDir, strand = -1, output_dir = outDirStrandM1, label = "strandm1"))
  compare_dirs(refDir, outDirStrandM1)
})

test_that("bin_genome with strand = 0 (unstranded", {
  outDirStrand0 <- paste0(outDir, "_strand0")
  expect_no_error(generic_binGenome(inputDirUnstranded, strand = 0, output_dir = outDirStrand0, label = "strand0"))
  compare_dirs("out_ref/smoke_strand0", outDirStrand0)
})

test_that("strandedness and filenames do not collide", {
  expect_error(generic_binGenome(generate_fake_files(c("s1_pos_neg.bedgraph", "s2_neg.bedgraph")), label = "both_sides"), "match both sides")
  expect_error(generic_binGenome(generate_fake_files(c("s1_pos.bedgraph")), label = "only_pos"), "match 'neg'")
  expect_warning(expect_error(generic_binGenome(generate_fake_files(c("s1_pos.bedgraph", "unstranded.bedgraph")), label = "ignoring_nonmatch"), "match 'neg'"), 
                 "files matching neither")
})

## files are processed correctly, .bedgraph filter works, .gz + normal gives normal, .gz alone gives error
test_that(".bedgraph filter works", {
  extended_inputDir <- tempfile("input_")
  dir.create(extended_inputDir)
  file.copy(list.files(inputDir, full.names = TRUE), extended_inputDir)
  file.create(file.path(extended_inputDir, c("someTrash.txt", "jonkers_DMSO_pos.bedgraph.gz")))
  outDirExt <- paste0(outDir, "_extended")
  expect_no_error(generic_binGenome(extended_inputDir, strand = 1, output_dir = outDirExt, label = "ext"))
  compare_dirs("out_ref/smoke_strand1", outDirExt)
})
test_that(".gz and uncompressed side by side", {
  expect_error(generic_binGenome(generate_fake_files(c("s1_pos.bedgraph.gz", "s1_neg.bedgraph")), label = "missing_partner"), 
               "uncompressed counterpart")
  expect_no_error(generic_binGenome(generate_fake_files(c("s1_pos.bedgraph.gz", "s1_pos.bedgraph", "s1_neg.bedgraph")), label = "both_present"))
})

test_that(".bigwigs are processed, too", {
  expect_no_error(generic_binGenome(generate_fake_bigwig(c(3, 4, 10)), strand = 0))
  expect_error(generic_binGenome(generate_fake_bigwig(c(-3, 7)), strand = 0), 
               "contains negative values")
})

################################################################################
# too_small_warns_by_sample
log_pos_neg <- "[INFO] started with '/x/s1_pos.bedgraph'\n[WARN] region g1 too small\n[WARN] region g2 too small\n[INFO] started with '/x/s1_neg.bedgraph'\n[WARN] region g1 too small\n[INFO] started with '/x/s2_pos.bedgraph'\n[INFO] finished"
test_that("too_small_warns_by_sample parses correctly on unstreanded + stranded", {
  expect_equal(as.numeric(too_small_warns_by_sample(log_pos_neg, 0, c("pos", "neg"))), c(2, 1, 0))
  expect_equal(as.numeric(too_small_warns_by_sample(log_pos_neg, 1, c("pos", "neg"))), c(3, 0))
  log_plus_minus <- gsub("_pos", "_Plus", gsub("_neg", "_Minus", log_pos_neg))
  expect_equal(as.numeric(too_small_warns_by_sample(log_plus_minus, 1, c("Plus", "Minus"))), c(3, 0))
})

################################################################################
# validate_seqnames

# logger reading messages
loggerValiSeq <- function() {
  env <- new.env()
  env$lines <- character()
  env$log <- function(..., type = "message", close = FALSE) {
    if (!close) env$lines <- c(env$lines, paste0(type, ": ", ...))
  }
  env
}

testing_anno <- tempfile("anno_", fileext = ".bed")
write("chr1\t0\t100\tg1\t0\t+", testing_anno)

test_that("validate_seqnames warns about missing chrs", {
  logger_obj <- loggerValiSeq()
  validate_seqnames(testing_anno, c(generate_fake_bedgraph("chr1"), generate_fake_bedgraph("chr15")), logger_obj$log)
  warnings <- grep("^warning:", logger_obj$lines, value = TRUE)
  expect_length(warnings, 1)
  expect_match(warnings, "Missing: chr15")
  expect_true(any(grepl("counts per chromosome", logger_obj$lines)))
})

test_that("validate_seqnames does not produce false positives", {
  logger_obj <- loggerValiSeq()
  validate_seqnames(testing_anno, c(generate_fake_bedgraph("chr1")), logger_obj$log)
  expect_false(any(grepl("Missing", logger_obj$lines)))
})

test_that("validate_seqnames errors on mixed/negative scores column", {
  logger_obj <- loggerValiSeq()
  expect_error(validate_seqnames(testing_anno, c(generate_fake_bedgraph(chrName = "chr1", otherLines = c("chr1\t0\t10\t-2"))), logger_obj$log), 
  "coverage must not be negative")
  
})


testing_anno_path <- generate_fake_files(c("anno_chr1.bed"))
