.bedtools_env <- new.env(parent = emptyenv())
.bedtools_env$bedtools_path <- "bedtools" # default, used if in PATH

.bw_env <- new.env(parent = emptyenv())
.bw_env$bwtobg_path <- "bigWigToBedGraph" # default, used if in PATH

#' Which conversion function to use for which input
#'
#' Prints which function converts which input format into a bedgraph.
#'
#' @returns \code{NULL}, invisibly.
#' @seealso \code{\link{bt_genomecov}}, \code{\link{bed_to_bedgraph}},
#'   \code{\link{bw_to_bedgraph}}, \code{\link{decompress_bedgraph_gz}},
#'   \code{\link{strip_bedgraph_header}}, \code{\link{abs_bedgraph}}
#' @export
#'
#' @examples
#' conversion_bg_overview()
conversion_bg_overview <- function() {
  cat(
    "If you have ...",
    " BAM                                          -> bt_genomecov() (needs bedtools)",
    " BED/GFF/VCF with overlapping entries (reads) -> bt_genomecov() with a genome file",
    " BED (6 columns) non-overlapping, with score  -> bed_to_bedgraph()",
    " bigWig                                       -> bw_to_bedgraph() (needs bigWigToBedGraph)",
    " bedgraph.gz                                  -> decompress_bedgraph_gz()",
    " bedgraph with track/browser/# header lines   -> strip_bedgraph_header()",
    " bedgraph with negative minus-strand values   -> abs_bedgraph()",
    " bedgraph with both strands                   -> split by sign as shown in examples of abs_bedgraph()",
    "", 
    "Remember to set the path to bedtools/bigWigToBedGraph executables if necessary.",
    sep = "\n"
  )
  invisible(NULL)
}

#' Set the path to the bedtools executable.
#' 
#' @param path Path to the bedtools executable.
#'
#' @return Returns the path invisibly on successful execution.
#' @export
set_bedtools_path <- function(path) {
  if (!file.exists(path)) stop("Invalid bedtools path: ", path)
  .bedtools_env$bedtools_path <- normalizePath(path)
  invisible(path)
}


#' Generate a bedgraph from BAM or BED|GFF|VCF
#' 
#' Executes the following command:
#'  bedtools genomecov -ibam input -bg (-strand strand) > output_file or bedtools genomecov -i input -g genome (-strand strand) > output_file.
#' Creates or returns coverage file based on BAM or BED|GFF|VCF.
#'
#' @param input Path to BAM or BED|GFF|VCF file.
#' @param output_file path to output file. If not set, the data is returned as a data.table
#' @param stranded logical. Should output be split into strand-specific two files?
#' Uses -strand argument of genomecov.
#' Default is FALSE.
#' @param genome path to genome file. required for non-BAM input, defaults to NULL
#'
#' @details
#' If no bedtools path is given, the executable called is "bedtools" per default and runs if it is in the PATH.
#'
#' A possible .bedgraph extension of `output_file` will be stripped, in the end a .bedgraph extension is added to the file anyways.
#' If stranded = TRUE, it generates two output files suffixed with "_pos" and "_neg".
#'
#' @return If output file given, its path or a vector of paths (if stranded) is returned.
#' Otherwise, a data table of the result captured from the command, or
#' if stranded, a list of two data tables: (pos, neg).
#' @export
#'
#'
#' @examples
#' \dontrun{
#'   set_bedtools_path("/usr/bin/bedtools")
#'   bt_genomecov("bamfile.bam", "output.bedgraph", stranded = TRUE)
#' }
bt_genomecov <- function(input, output_file = NULL, stranded = FALSE, genome = NULL) {
  
  params <- as.list(environment())

  # ================ Config and Logs  ================
  #write_config("bt_genomecov", params)
  #revert_sink <- start_log("bt_genomecov", params) # starts the log and returns a function to revert the sink on exit
  #if (!is.null(revert_sink)) on.exit(revert_sink(), add = T)
  # ================================

  # 0: not stranded, 1: regular, -1: reverse stranded

  # stranded = FALSE: not stranded
  # stranded = TRUE: strand-specific output (split into + and -) -> two files

  bedtools <- .bedtools_env$bedtools_path
  if (Sys.which(bedtools)=="") stop("bedtools not found: '", bedtools, "'. Install it or set its location with set_bedtools_path().")
  if(grepl("\\.bam$", input, ignore.case = TRUE)) {
    in_param <- c("-ibam", input)
  } else {
    if(is.null(genome)) stop("genome file -g required for non-BAM input")
    in_param <- c("-i", input, "-g", genome)
  }
  base_args <- c("genomecov", in_param, "-bg")

  # Set strand mapping if given
  strand_map <- c(pos = "+", neg = "-")

  if (!is.null(output_file)) {
    output_file <- sub("\\.bedgraph$", "", output_file)
    dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)

    # if stranded -> split the result into strands
    if (stranded) {

      for (s in names(strand_map)) {
        args <- c(base_args, "-strand", strand_map[[s]])
        file <- paste0(output_file, "_", s, ".bedgraph")
        processx::run(bedtools, args, stdout = file, echo_cmd = T)
      }
    }

    # if not stranded do one call
    else {
      processx::run(bedtools, base_args, stdout = paste0(output_file, ".bedgraph"), echo_cmd = T)
    }

    # return output paths
    if(stranded) {
      return(invisible(paste0(output_file, "_", names(strand_map), ".bedgraph")))
    }
    return(invisible(paste0(output_file, ".bedgraph")))
  }

  # No output file -> return data in R
  if (stranded) {
    result <- lapply(strand_map, function(s) {
      args <- c(base_args, "-strand", s)
      res <- processx::run(bedtools, args)
      data.table::fread(res$stdout)
    })
    names(result) <- names(strand_map)
    return(result)
  }

  res <- processx::run(bedtools, base_args)
  return(data.table::fread(res$stdout))
}


#' Set the path to the bigWigToBedGraph executable
#' 
#' @param path Path to the bigWigToBedGraph executable.
#'
#' @return Returns the path invisibly on successful execution.
#' @export
set_bigwigtobedgraph_path <- function(path) {
  if (!file.exists(path)) stop("Invalid bigWigToBedGraph path: ", path)
  .bw_env$bwtobg_path <- normalizePath(path)
  invisible(path)
}


#' Generate a bedgraph from BigWig
#' 
#' Executes the following command:
#'  bigWigToBedGraph input.bw output.bedgraph
#' Creates or returns bedgraph from BigWig file.
#'
#' @param input Path to BigWig (.bw) file.
#' @param output_file Path to output bedgraph file. If NULL, result returned as data.table.
#' @param chrom Character. Restrict output to given chromosome. Default NULL (all chromosomes).
#' @param start Integer. Start position (0-based) for region restriction. Requires chrom. Default NULL.
#' @param end Integer. End position for region restriction. Requires chrom. Default NULL.
#'
#' @details
#' If no executable path is set, calls "bigWigToBedGraph" and requires it to be in PATH.
#'
#' A possible .bedgraph extension of `output_file` will be stripped, in the end ".bedgraph" is appended anyways.
#'
#' @return If output_file given, its path is returned invisibly.
#' Otherwise, a data.table of the bedgraph result.
#' @export
#'
#' @examples
#' \dontrun{
#'   set_bigwigtobedgraph_path("/usr/local/bin/bigWigToBedGraph")
#'   bw_to_bedgraph("signal.bw", "output.bedgraph")
#'   bw_to_bedgraph("signal.bw", "output.bedgraph", chrom = "chr1", start = 0, end = 1000000)
#' }
bw_to_bedgraph <- function(input, output_file = NULL, chrom = NULL, start = NULL, end = NULL) {
  stopifnot(grepl("\\.(bw|bigwig)$", input, ignore.case = TRUE))

  if (!is.null(start) || !is.null(end)) {
    if (is.null(chrom)) stop("chrom required when start or end given")
  }

  exe <- .bw_env$bwtobg_path
  if (Sys.which(exe)=="") stop("bigWigToBedGraph not found: '", exe, "'. Install it or set its location with set_bigwigtobedgraph_path().")

  build_args <- function(out) {
    args <- input
    if (!is.null(chrom)) args <- c(args, paste0("-chrom=", chrom))
    if (!is.null(start)) args <- c(args, paste0("-start=", format(start, scientific = FALSE)))
    if (!is.null(end))   args <- c(args, paste0("-end=", format(end, scientific = FALSE)))
    c(args, out)
  }

  if (!is.null(output_file)) {
    output_file <- sub("\\.bedgraph$", "", output_file)
    dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
    out <- paste0(output_file, ".bedgraph")
    processx::run(exe, build_args(out), echo_cmd = TRUE)
    return(invisible(out))
  }

  tmp <- tempfile(fileext = ".bedgraph")
  on.exit(unlink(tmp), add = TRUE)
  processx::run(exe, build_args(tmp), echo_cmd = TRUE)
  data.table::fread(tmp)
}


#' Generate a bedgraph from a 6 column BED
#' 
#' Splits a BED with 6 columns (chr, start, end, name, score, strand) with non-overlapping intervals into one bedgraph file per strand.
#' The score from column 5 becomes the bedgraph value. 
#' Easy workaround using neither bedtools nor a genome file.
#' 
#' @param input_file Path to bed file with 6 columns. 
#' @param output_file Path to output file, "_pos.bedgraph" and "_neg.bedgraph" are appended. 
#'  Default NULL: the result is returned as a list of two data.tables pos and neg.
#' 
#' @details
#' Intervals on the same strand must not overlap!
#' Strand column 6 must have values + and -.
#' Score column must be numeric.
#' For overlapping intervals use \code{\link{bt_genomecov}}
#' 
#' @return If \code{output_file} is given, the two output paths are returned invisibly. 
#' Otherwise, a list of two data.tables pos and neg is returned.
#' 
#' @export
#' 
#' @examples
#' \dontrun{
#'   bed_to_bedgraph("regions.bed", "out/regions.bedgraph")
#'   bed_to_bedgraph("regions.bed", "out/regions")
#' }
bed_to_bedgraph <- function(input_file, output_file = NULL) {
  dt <- data.table::fread(input_file, header = FALSE, select = c(1:3, 5:6),
                          col.names = c("chr", "start", "end", "score", "strand"))
  if (!all(dt$strand %in% c("+", "-"))) stop("Strand column (6) must be '+' or '-' in ", input_file)
  if (!is.numeric(dt$score)) stop("Score column (5) is not numeric in ", input_file)
  
  # checking for overlaps --> not allowed here, only possible bt genomecov
  data.table::setorderv(dt, c("strand", "chr", "start"))
  same_group <- dt$chr == data.table::shift(dt$chr) & dt$strand == data.table::shift(dt$strand)
  n_overlap <- sum(same_group & dt$start < data.table::shift(dt$end), na.rm = TRUE)
  if (n_overlap > 0) stop(n_overlap, " overlapping interval(s) in ", input_file, "; use bt_genomecov() instead")
  
  strand_map <- c(pos = "+", neg = "-")
  result <- lapply(strand_map, function(s) dt[dt$strand == s, c("chr", "start", "end", "score"), with = FALSE])
  if (is.null(output_file)) return(result)
  
  output_file <- sub("\\.bedgraph$", "", output_file)
  dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
  out <- paste0(output_file, "_", names(strand_map), ".bedgraph")
  for (i in seq_along(out)) data.table::fwrite(result[[i]], out[i], sep = "\t", col.names = FALSE)
  invisible(out)
}


#' Converts negative bedgraph values positive
#' 
#' Apply to minus-strand bedgraphs to remove the sign, such that the file can be binned with \code{\link{bin_genome}()}.
#' Only apply to bedgraphs where the minus sign indicates the minus strand (not e.g. on ratios or difference tracks)!! 
#'
#' @param input Path to a `.bedgraph` file (any extension for bedgraph works).
#' @param output_file Path for the output `.bedgraph` file.
#'   If NULL, returns the result as a data.table.
#'
#' @details
#' Only the fourth (score) column is modified. 
#' The whole file is read to memory so make sure you have the capacity for this.
#' 
#' A file with mixed positive and negative values stops with an error as pure conversion would mess with the background of your files.
#' * A file holding both strands (plus strand positive, minus strand negative) has to
#'   be split by sign first, see the examples. Rows with 0 carry no coverage and are dropped.
#' * Ratio or difference tracks (e.g. log2 sample/input, ChIP minus input) are not
#'   coverage: a negative value means "less than the control", and making it positive
#'   would turn depletion into enrichment. These files cannot be used as coverage.
#'
#' @return If `output_file` is given, its path invisibly. Otherwise a data.table.
#' @export
#'
#' @examples
#' \dontrun{
#'   abs_bedgraph("signal_neg.bedgraph", "signal_abs.bedgraph")
#'
#'   # a file with both strands: split by sign, then make the minus strand positive
#'   bg <- data.table::fread("sample_both.bedgraph", header = FALSE)
#'   data.table::fwrite(bg[V4 > 0], "sample_pos.bedgraph", sep = "\t", col.names = FALSE)
#'   data.table::fwrite(bg[V4 < 0], "sample_neg.bedgraph", sep = "\t", col.names = FALSE)
#'   abs_bedgraph("sample_neg.bedgraph", "sample_neg.bedgraph")
#' }
abs_bedgraph <- function(input, output_file = NULL) {
  if (!file.exists(input)) stop("[abs_bedgraph] File does not exist: ", input)
  dt <- data.table::fread(input, header = FALSE)
  # check for format
  if(ncol(dt) != 4 || !is.numeric(dt[[4]])) {
    stop("[abs_bedgraph] ", basename(input), 
         " is not a bedgraph. Expected 4 columns chr, start, end and numeric score column.")
  }
  # check for mixed values
  scores <- dt[[4]]
  if(any(scores > 0, na.rm = TRUE) && any(scores < 0, na.rm = TRUE)) {
    stop("[abs_bedgraph] ", basename(input), " has positive and negative values. If it contains coverage from both strands, split the file by sign first.", 
         " If the values are ratios or differences, this file can't be used for binning!")
  } 

  neg_count <- sum(dt[[4]] < 0, na.rm = TRUE)
  if (neg_count == 0) {
    message("[abs_bedgraph] No negative values in ", basename(input))
  } else {
    message("[abs_bedgraph] Converting ", neg_count, " negative value(s) to positive in ", basename(input))
    data.table::set(dt, j = 4L, value = abs(scores))
  }
  
  # generate output
  if (is.null(output_file)) {
    return(dt)
  }
  
  output_file <- sub("\\.bedgraph$", "", output_file, ignore.case = TRUE)
  out <- paste0(output_file, ".bedgraph")
  dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  data.table::fwrite(dt, out, sep = "\t", col.names = FALSE)
  invisible(out)
  
}


#' Decompress bedgraph.gz files
#'
#' @param input_dir Path to the folder containing .bedgraph.gz files.
#' @param output_dir Path to the folder where the decompressed .bedgraph files will be saved.
#'                   If NULL (default), decompresses in input_dir.
#' @param grep_pattern Optional. Filter for a grep pattern in files. perl is TRUE.
#' 
#' @details
#' Requires a Unix shell with `gunzip`.
#' 
#'
#' @return Invisibly, a vector of decompressed file paths.
#' @export
decompress_bedgraph_gz <- function(input_dir, output_dir = NULL, grep_pattern = NULL) {
  if (!dir.exists(input_dir)) {
    stop("input_dir does not exist: ", input_dir)
  }
  
  # Default: decompress in place
  if (is.null(output_dir)) {
    output_dir <- input_dir
  } else if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  all_files <- list.files(input_dir)
  if (!is.null(grep_pattern)) {
    all_files <- grep(grep_pattern, all_files, perl = TRUE, value = TRUE)
  }
  
  # Find .bedgraph.gz files
  gz_files <- grep("\\.(bedgraph|bg)\\.gz$", all_files, value = TRUE, ignore.case = TRUE)
  
  if (length(gz_files) == 0) {
    message("No .bedgraph.gz or .bg.gz files found.")
    return(invisible(character()))
  }
  
  decompressed_paths <- character()
  
  for (gz_file in gz_files) {
    uncompressed_file <- sub("\\.gz$", "", gz_file)
    full_gz_path <- file.path(input_dir, gz_file)
    full_uncompressed_path <- file.path(output_dir, uncompressed_file)
    
    if (!file.exists(full_uncompressed_path)) {
      message("Decompressing ", gz_file, " to ", output_dir)
      processx::run("gunzip", c("-c", full_gz_path), stdout = full_uncompressed_path)
    } else {
      message("Skipping ", uncompressed_file, " (already exists - remove from ", output_dir, " to repeat decompression)")
    }
    
    decompressed_paths <- c(decompressed_paths, full_uncompressed_path)
  }
  
  invisible(decompressed_paths)
}




#' Remove leading comment or header lines from a bedgraph file
#'
#' @param input Path to a `.bedgraph` file.
#' @param output_file Path for the output `.bedgraph` file.
#'   If NULL, returns the cleaned result as a data.table.
#'
#' @details
#' Requires a Unix shell with `tail`.
#' Lines at the start of the file beginning with `#`, `track`, or `browser`
#' are considered header/comment lines and are skipped. Their content is printed
#' as an informational message. A file connection reads only the leading lines and
#' stops at the first data line. When `output_file` is given, `tail -n +k` streams
#' the remainder directly to disk without loading the file into R memory.
#'
#' @return If `output_file` is given, its path invisibly. Otherwise a data.table.
#' @export
#'
#' @examples
#' \dontrun{
#'   strip_bedgraph_header("signal_with_header.bedgraph", "signal_clean.bedgraph")
#' }
strip_bedgraph_header <- function(input, output_file = NULL) {
  stopifnot(endsWith(input, ".bedgraph"))
  con <- file(input, "r")
  on.exit(close(con), add = TRUE)
  header_lines <- character()
  found_data <- FALSE
  repeat {
    line <- readLines(con, n = 1, warn = FALSE)
    if (length(line) == 0) break
    if (grepl("^\\s*(#|track|browser)", line)) {
      header_lines <- c(header_lines, line)
    } else {
      found_data <- TRUE
      break
    }
  }
  if (!found_data) stop("No data lines found in ", input)
  n_skipped <- length(header_lines)
  if (n_skipped > 0) {
    message("[strip_bedgraph_header] Skipping ", n_skipped, " header line(s) in ", basename(input), ":\n",
            paste(" ", header_lines, collapse = "\n"))
  } else {
    message("[strip_bedgraph_header] No header lines found in ", basename(input))
  }

  if (!is.null(output_file)) {
    output_file <- sub("\\.bedgraph$", "", output_file)
    out <- paste0(output_file, ".bedgraph")
    dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
    processx::run("tail", c("-n", paste0("+", n_skipped + 1), input), stdout = out)
    return(invisible(out))
  }

  data.table::fread(input, skip = n_skipped, header = FALSE)
}

