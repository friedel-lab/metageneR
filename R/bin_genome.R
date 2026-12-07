.binGenome_env <- new.env(parent = emptyenv())
.binGenome_env$binGenome_path <- NULL # NULL = use the genomeBinner.jar shipped with the package


#' Set the path to the genomeBinner executable 
#' 
#' @param path Path to a binGenome.sh executable or a genomeBinner jar file.
#'  Only needed to override the default, the genomeBinner.jar shipped with the package.
#'
#' @return Invisibly returns the path on successful execution.
#' @export
set_binGenome_path <- function(path) {
  if (!file.exists(path)) stop("Invalid binGenome.sh path: ", path)
  if (!endsWith(path, ".sh") && !endsWith(path, ".jar")) stop("The file should be a shell executable (.sh) or a jar file (.jar).")
  .binGenome_env$binGenome_path <- normalizePath(path)
  invisible(path)
}

#' Quantify coverage for bins across annotated features
#' 
#' Runs the genomeBinner watchdog module base (jar is shipped with the package, set another path with \code{\link{set_binGenome_path}()}) 
#' on every bedgraph in the `input_dir` (if matching the `grep_pattern`) and prints the binMatrices to `output_dir/out`.
#'
#' @param input_dir A character string, path to the folder containing bedgraph or bigwig files.
#' @param strand An integer in c(-1, 0, 1), specify if and how the strandedness
#' of coverage files should be considered.
#' 0: no filter | 1: regular stranded | -1: reverse stranded.
#' if `strand != 0`, it groups files by applying grep according to the `strand_pattern`.
#' @param annotation A character string, path to annotation file in BED format e.g. from \code{\link{make_windows}()}.
#' @param output_dir A character string, output folder. Is created if missing, holds `config.json`, `log.txt` and the results in `out/`. 
#'  If it already exists, you asked whether to overwrite it or receive a warning in non-interactive sessions.
#' @param bins An integer, number of bins to bin the gene body.
#' @param strand_pattern A character string, identifiers for positive and negative strand to match
#' in the names of bedgraph files, separated by '/'. Matched literally.
#' First element corresponds to positive and second to negative. Default is "pos/neg".
#' @param grep_pattern A character string, regex pattern (perl) to select bedgraphs by name.
#' @param fixedBinSizeUpstream,fixedBinSizeDownstream A character string, format: "binsize:binnumber".
#'  Specifies the regions up/downstream of the gene body for binning. Default `NULL`. 
#' used for binning the upstream or downstream regions, respectively. 
#' @param bedgraphNames,annotationNames A character string, names for the bedgraph and annotation files, comma-separated
#' @param cores An integer, number of threads to use. Default: max(1, parallel::detectCores() - 2)
#' @param normalize Logical. If `TRUE`, an additional per-gene normalized version is written. \code{\link{load_metagene_data}()} skips these by default.
#' @param tmpDir A character string, path to a tmp directory. If NULL (default), java temp dir is used. Set a tempDir if the default is too small or not writable
#'
#' @returns Returns the `output_dir` invisibly.
#'
#' @details
#' For binning, files with .bedgraph/.bg or .bigwig/.bw extension in the `input_dir` are considered.
#' The function filters the files by a bedgraph/bigwig file ending, hence grep_pattern does not have to include the extension.
#' If your data does not have the correct format, consider one of our conversion methods (\code{\link{conversion_bg_overview}()}).
#' Bedgraphs with negative values can not be used for binning, see \code{\link{abs_bedgraph}()} for files with negative coverage values for the minus strand. 
#'
#' The `strand_pattern` is used literally, so user should not escape regex metacharacters.
#' For example, by strand_pattern = "+/-", plus is matched literally without any problem.
#'
#' Jar file's output is saved to the `out/` directory inside `output_dir`.
#'
#' Since user quotas might be restricted on clusters, the jar file might often
#' crash due to low space. This is why it might help to set `tmpDir` to a directory where there is more allowance.
#'
#' @export
bin_genome <- function(input_dir, strand, annotation, output_dir, bins,
                       strand_pattern = "pos/neg", grep_pattern = NULL,
                       fixedBinSizeUpstream = NULL, fixedBinSizeDownstream = NULL,
                       bedgraphNames = NULL, annotationNames = NULL,
                       cores = NULL, normalize = FALSE, tmpDir = NULL) {
  if (is.null(.binGenome_env$binGenome_path)) {
    .binGenome_env$binGenome_path <- system.file("binGenome_environment", "genomeBinner.jar", package = "metageneR", mustWork = TRUE)
  }
  message(paste("Using programme:", .binGenome_env$binGenome_path))

  if (endsWith(.binGenome_env$binGenome_path, ".jar") && is.null(tmpDir)) {
    message("No tmpDir set, the Java default temp directory is used. Set tmpDir if it is small or not writable.")
  }

  # Argument checks
  if (!dir.exists(input_dir)) {
    stop("input_dir does not exist: ", input_dir)
  }
  if (!file.exists(annotation)) {
    stop("annotation file does not exist: ", annotation)
  }
  if (missing(bins)) {
    stop("You must provide `bins`")
  }
  # 0: not stranded, 1: regular, -1: reverse stranded
  if (!(strand %in% c(-1, 0, 1))) {
    stop(paste("Unrecognized argument for strand:", strand,
               "\nShould be one of c(-1, 0, 1)"))
  }
  if (!grepl("^[^/]+/[^/]+$", strand_pattern)) {
    stop(paste("Wrong format for strand_pattern argument: ", strand_pattern,
               "\nShould be two words separated by exactly one '/'."))
  }

  # Create the output directory if it doesn't exist
  if (output_dir != "." && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  } else if (dir.exists(output_dir)) {
    if (interactive() && !identical(Sys.getenv("TESTTHAT"), "true")) { # ksip interactive state when testing!
      should_overwrite <- askYesNo("Output directory exists. Should its content be overwritten?",
                                   prompts = getOption("askYesNo", gettext(c("yes", "no", "Cancel"))))
      if (is.na(should_overwrite) || !should_overwrite) stop("Aborting...")
    } else {
      warning("Overwriting the output directory: ", output_dir)
    }
  }

  # if cores not given, automatically detect
  if (is.null(cores)) {
    cores <- max(1, parallel::detectCores() - 2)
  }
  params <- as.list(environment())

  # =========== Config and Logs  ===========
  write_config("bin_genome", path = file.path(output_dir, "config.json"), params)
  # create logger function
  logger <- create_logger("bin_genome", params, log_file = file.path(output_dir, "log.txt"))
  on.exit(logger(close = TRUE), add = T)
  # ================================

  all_files <- list.files(input_dir)
  if (!is.null(grep_pattern)) {
    all_files <- grep(grep_pattern, all_files, perl = TRUE, value = TRUE)
  }

  # Process files: for each .gz file, check if uncompressed counterpart exists
  files <- character()
  for (f in all_files) {
    if (grepl("\\.(bedgraph|bg)\\.gz$", f, ignore.case = TRUE)) {
      base_name <- sub("\\.gz$", "", f, ignore.case = TRUE)
      if (!file.exists(file.path(input_dir, base_name))) {
        stop("Found .bedgraph.gz file '", f, "' but its uncompressed counterpart '", base_name,
             "' does not exist. Please decompress it first using decompress_bedgraph_gz() function.")
      }
    } else if (grepl("\\.(bedgraph|bg|bw|bigwig)$", f, ignore.case = TRUE)) {
      files <- c(files, f)
    }
  }
  
  # error if both bedgraphs and bigwigs are present in a folder - which files should be used then?
  base_names <- sub("\\.(bedgraph|bg|bw|bigwig)$", "", files, ignore.case = TRUE)
  if (anyDuplicated(base_names)) {
    dups <- unique(base_names[duplicated(base_names)])
    stop("Multiple input files map to the same sample name: ", paste(files[base_names %in% dups], collapse = ", "),
         ". Remove duplicates or rename the files.")
  }

  if (length(files) == 0) {
    stop("No bedgraph files (.bedgraph, .bg, .bigwig, .bw) found in ", input_dir, 
         ". Use methods from this package to convert your coverage files to .bedgraph format!")
  }

  # ensure chr_name/seq_name in BED and BEDGRAPH is the same
  validate_seqnames(annotation, file.path(input_dir, files), logger)

  # If stranded, group files
  pos <- neg <- bedgraph <- bedgraphPos <- bedgraphNeg <- NULL
  strand_words <- strsplit(strand_pattern, "/", fixed = TRUE)[[1]]
  if (strand != 0) {
    if (strand == -1) {
      pos <- strand_words[2]
      neg <- strand_words[1]
    } else if (strand == 1) {
      pos <- strand_words[1]
      neg <- strand_words[2]
    }
    is_pos <- grepl(pos, files, fixed = TRUE)
    is_neg <- grepl(neg, files, fixed = TRUE)
    if (any(is_pos & is_neg)) {
      stop("Files match both sides of strand_pattern '", strand_pattern, "': ",
           paste(files[is_pos & is_neg], collapse = ", "))
    }
    if (any(!is_pos & !is_neg)) {
      warning("Ignoring files matching neither side of strand_pattern '", strand_pattern, "': ",
              paste(files[!is_pos & !is_neg], collapse = ", "))
    }
    if (!any(is_pos)) stop("No files match '", pos, "', the plus-strand side of strand_pattern")
    if (!any(is_neg)) stop("No files match '", neg, "', the minus-strand side of strand_pattern")
    bedgraphPos <- paste(file.path(input_dir, files[is_pos]), collapse = ",")
    bedgraphNeg <- paste(file.path(input_dir, files[is_neg]), collapse = ",")
  } else {
    bedgraph <- paste(file.path(input_dir, files), collapse = ",")
  }


  # save arguments in a named list, NULL is okay
  opts <- list(
    "--annotation" = annotation,
    "--bedgraph" = bedgraph,
    "--bedgraphNeg" = bedgraphNeg,
    "--bedgraphPos" = bedgraphPos,
    "--outputDir" = file.path(output_dir, "out"),
    "--bins" = bins,
    "--fixedBinSizeUpstream" = fixedBinSizeUpstream,
    "--fixedBinSizeDownstream" = fixedBinSizeDownstream,
    "--bedgraphNames" = bedgraphNames,
    "--annotationNames" = annotationNames,
    "--cores" = cores,
    "--tmpDir" = tmpDir
    )

  # flatten -> c("--flag", "val", ...) and remove the NULL args
  args <- unlist(Map(
    function(flag, val) {
      if (!is.null(val)) c(flag, as.character(val)) else NULL
      }, names(opts), opts), use.names = FALSE)
  # add normalize if given
  if (normalize) {
    args <- c(args, "--normalize")
  }

  executable <- .binGenome_env$binGenome_path
  # Handle jar file case: 1) change executable 2) specify -Djava.io.tmpdir
  if (endsWith(executable, ".jar")) {
    executable <- "java"
    args <- c("-jar", .binGenome_env$binGenome_path, args)
    if (!is.null(tmpDir)) args <- c(paste0("-Djava.io.tmpdir=", tmpDir), args)
  }

  # Run process
  console_output <- processx::run(
    command = executable,
    args = args,
    echo = FALSE,
    echo_cmd = TRUE,
    stdout_line_callback = function(line, proc) logger(line, type = "message"),
    stderr_line_callback = function(line, proc) logger(line, type = "warning")
    # line callbacks write clutters the line beginnings with [warning] but is fine...
    # below code will not work due to some weird error, maybe cos stderr too long?..
  )

  # if (console_output$status != 0) {
  #   message <- paste(sprintf("processx::run failed with status %d", console_output$status),
  #                    "Stderr:", console_output$stderr,
  #                    "Stdout:", console_output$stdout, collapse = "\n")
  #   logger(message, type = "error")
  # }

  warns <- too_small_warns_by_sample(console_output$stdout, strand, strand_words)
  if (length(warns) != 0) {
    logger("Too small regions found:")
    for (sample in names(warns)) {
      logger(sprintf("  %s: %d", sample, warns[[sample]]))
    }
  }

  invisible(output_dir)
}

### HELPERS ===============

too_small_warns_by_sample <- function(console_output, strand, strand_words) {
  sample <- NULL
  log_by_sample <- list() # list will be named with samples/files
  log_lines <- strsplit(console_output, split = "\n")[[1]]

  for (line in log_lines) {
    # Start of a new file
    if (grepl("^\\[INFO\\] started with.*\\.(bedgraph|bg|bw|bigwig)'", line, ignore.case = TRUE)) {
      # Extract filename from path
      path_match <- regmatches(line, regexpr("'[^']+\\.(bedgraph|bg|bw|bigwig)'", line, ignore.case = TRUE))
      sample <- gsub(".*\\/|\\.(bedgraph|bg|bw|bigwig)'", "", path_match, ignore.case = TRUE)  # strip path and extension
      log_by_sample[[sample]] <- character()
    } else if (!is.null(sample)) { # Group the logs under current filename
      log_by_sample[[sample]] <- c(log_by_sample[[sample]], line)
    }
  }

  # log_by_sample is a list of vectors of lines
  too_smalls_by_sample <- sapply(log_by_sample,
                                 function(lines) {
                                   sum(base::grepl("\\[WARN\\].*too small", lines))
                                   })

  # if stranded merge neg and pos (one is actually always 0 but to be sure)
  if (strand != 0) {
    for (w in strand_words) {
      names(too_smalls_by_sample) <- sub(w, "", names(too_smalls_by_sample), fixed = TRUE)
    }   
    too_smalls_by_sample <- tapply(too_smalls_by_sample, names(too_smalls_by_sample), sum)
  }
  return(too_smalls_by_sample)
}

get_first_column <- function(file) {
  #if (endsWith(file, ".gz")) {
  #  cmd <- paste0("zcat ", shQuote(file), " | cut -f1 | uniq")
  #} else {
  #  cmd <- paste0("cut -f1 ", shQuote(file), " | uniq")
  #}
  #return(system(cmd, intern = TRUE))
  unique(data.table::fread(file, select = 1, colClasses = c("character"), 
                           showProgress = TRUE)[[1]])
}

seqname_count_overview <- function(validation_data, anno_seqnames) {
  file_labels <- basename(sapply(validation_data, `[[`, "file"))
  header <- paste(c("seqname", file_labels), collapse = "\t")
  rows <- vapply(anno_seqnames, function(chr) {
    counts <- vapply(validation_data, function(res) {
      v <- res$counts[chr]
      if (is.na(v)) 0L else as.integer(v)
    }, integer(1))
    paste(c(chr, counts), collapse = "\t")
  }, character(1))
  paste(c(header, rows), collapse = "\n")
}

# checking seqnames and that the file does not contain negative coverage values
validate_seqnames <- function(annotation, bedgraph_files, logger) {
  # cache for previously validated input combinations
  cache_dir <- tools::R_user_dir("metageneR", which = "cache")

  # Create the directory if it doesn't exist yet
  if (!dir.exists(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE)
  }

  input_signature <- list(
    annot_path = annotation,
    annot_mtime = file.info(annotation)$mtime,
    bg_paths   = sort(bedgraph_files),
    bg_mtimes  = file.info(bedgraph_files)$mtime
  )
  key <- digest::digest(input_signature)
  cache_file <- file.path(cache_dir, paste0(key, ".rds"))

  # reprinting messages without reading cols again
  if (file.exists(cache_file)) {
    cached <- readRDS(cache_file)

    # Invalidate old cache format that lacks counts
    if (!is.list(cached) || is.null(cached$version) || cached$version < 3L) {
      file.remove(cache_file)
    } else {
      logger("[validation seqnames] Skipping check, using cached results.")
      validation_data <- cached$results

      for (res in validation_data) {
        if (!res$is_valid) {
          logger(
            "[validation seqnames] [cached] Not all sequence names in ", res$file, " are present in the annotation.\n",
            "Missing: ", paste(res$missing, collapse = ", "), "\n",
            "Continuing with annotation names...",
            type = "warning"
          )
        }
      }

      logger("[validation seqnames] Row counts per chromosome:\n",
             seqname_count_overview(validation_data, cached$anno_seqnames))
      return(invisible(TRUE))
    }
  }

  # --- VALIDATION LOGIC: COMPUTE AND SAVE ---
  anno_first_col <- get_first_column(annotation)
  results_to_cache <- list()

  for (bedgraph in bedgraph_files) {
    
    is_bigwig <- grepl("\\.(bw|bigwig)$", bedgraph, ignore.case = TRUE)
    if(is_bigwig) {
      logger("[validation seqnames] Reading chromosome names from bigwig:", bedgraph)
      bw_info <- rtracklayer::seqinfo(rtracklayer::BigWigFile(bedgraph))
      bg_first_col <- names(bw_info)
      bg_counts <- structure(rep(1L, length(bg_first_col)), names = bg_first_col)
      # lowest value per chromosome, taken from the summary stored in the bigWig
      bw_min <- min(sapply(rtracklayer::summary(rtracklayer::BigWigFile(bedgraph), size = 1, type = "min"),
                           function(g) g$score), na.rm = TRUE)
      if (bw_min < 0) {
        stop("[bin_genome] ", basename(bedgraph), " contains negative values (lowest: ", bw_min,
             ") but coverage must not be negative. If - indicates the minus strand, convert the file with bw_to_bedgraph() and then abs_bedgraph().")
      }
    } else {
      logger("[validation seqnames] Reading the first column of ", bedgraph)
      bg <- data.table::fread(bedgraph, select = c(1, 4), colClasses = list(character = 1),
                              showProgress = FALSE)
      # checking for negative values and throw error
      n_neg <- sum(bg[[2]] < 0, na.rm = TRUE) # counting negative entries
      if(n_neg > 0) {
        stop("[bin_genome] ", basename(bedgraph), " contains ", n_neg, 
             " negative values but coverage must not be negative. If - indicates the minus strand, please split the file into plus and minus strand and convert with abs_bedgraph() first. ")
      } 
      bg_col1 <- bg[[1]]
      bg_first_col <- unique(bg_col1)
      bg_counts    <- table(bg_col1)
    }
    
    missing <- setdiff(bg_first_col, anno_first_col)
    is_valid <- length(missing) == 0

    # Store the state for this specific file
    results_to_cache[[bedgraph]] <- list(
      file     = bedgraph,
      is_valid = is_valid,
      missing  = missing,
      counts   = bg_counts
    )

    if (!is_valid) {
      logger(
        "Not all sequence names in the BEDgraph files are present in the annotation.\n",
        "Missing: ", paste(missing, collapse = ", "), "\n",
        "Continuing with annotation names...",
        type = "warning"
      )
    }
  }

  logger("[validation seqnames] Row counts per chromosome:\n",
         seqname_count_overview(results_to_cache, anno_first_col))
  saveRDS(list(version = 3L, anno_seqnames = anno_first_col, results = results_to_cache),
          file = cache_file)
}

#' Clear the seqname validation cache
#'
#' Deletes all cached results of seqname (chomosome) checks generated by \code{bin_genome()}.
#' The cache is keyed by file paths and modification times, so changed files are checked
#' again automatically. Clearing is only needed if a file changed but kept its old
#' modification time (e.g. copied with `cp -p` or `rsync -a`), or to empty the cache folder
#' `tools::R_user_dir("metageneR", "cache")`.
#' 
#' @returns Invisibly returns the number of cache files deleted.
#' @export
clear_validation_cache <- function() {
  cache_dir <- tools::R_user_dir("metageneR", which = "cache")
  if (!dir.exists(cache_dir)) {
    message("No cache directory found: ", cache_dir)
    return(invisible(0L))
  }
  cache_files <- list.files(cache_dir, pattern = "\\.rds$", full.names = TRUE)
  if (length(cache_files) == 0) {
    message("Cache is already empty: ", cache_dir)
    return(invisible(0L))
  }
  file.remove(cache_files)
  message("Removed ", length(cache_files), " cache file(s) from ", cache_dir)
  invisible(length(cache_files))
}
