#' Metagene plot
#'
#' @rdname plotting
#' @description
#' Basic plot drawing function wrapped from binGenome plotting library
#'
#' @param plot_dir A character string. Where to save PDF output.
#' @param file_tag A character string to name the output as `metagene_<file_tag>.pdf` and `<file_tag>.json`
#' Currently "metagene_" is automatically added as prefix.
#' @param binMatrixList List of binMatrix instances.
#' @param pvThresholdsVec A vector of numeric between 0 and 1 to use
#' as p-value thresholds in defaultPvalueColorTransformer for Wilcoxon test.
#' @keywords internal
plot_metagene_from_binmatrix <- function(plot_dir, file_tag, binMatrixList, pvThresholdsVec = c(0.05, 10^-3, 10^-5), ...) {
  # Check if binMatrixList is named -> necessary since used in the legend
  if (is.null(names(binMatrixList))) stop("binMatrixList should be a named list!")

  # Default arguments
  defaults <- list(
    labels = NULL,
    minYA = 0
  )

  # Unite formal and dot arguments into list
  dots <- list(...)

  pdf_width  <- if (!is.null(dots$width))  dots$width  else 14
  pdf_height <- if (!is.null(dots$height)) dots$height else 7
  pdf_pointsize <- if(!is.null(dots$pointsize)) dots$pointsize else 12
  dots$width  <- NULL
  dots$height <- NULL
  dots$pointsize <- NULL

  # Keep the relevant arguments for wrapped plot function and warn for unused
  all_arguments <- names(formals(plotGroup))
  extra_args <- setdiff(names(dots), all_arguments)
  if (length(extra_args) > 0) {
    warning("Ignoring unused arguments passed to plot_metagene: ", paste(extra_args, collapse = ", "))
  }
  dots <- dots[names(dots) %in% all_arguments]

  # Update arguments by the user's valid arguments
  defaults <- modifyArgs(defaults, dots)

  # Final arguments the call wrapped function
  final_args <- c(mget("binMatrixList", envir = environment()), defaults)
  
  # Convert functions passed as strings back to functions (most flexible way to set eg aggregateFun)
  for(arg in c("aggregateFun", "smooth")) {
    if(is.character(final_args[[arg]])) {
      final_args[[arg]] <- text_to_fun(final_args[[arg]], arg)
    }
  }

  pdf(paste0(plot_dir, "/metagene_", file_tag, ".pdf"), width = pdf_width, height = pdf_height, pointsize = pdf_pointsize)
  on.exit(dev.off(), add = TRUE)

  # plotting.R:51, replacing the if/else
  n_is_two <- length(binMatrixList) == 2
  if (is.null(final_args$performWilcoxTest)) final_args$performWilcoxTest <- n_is_two
  if (final_args$performWilcoxTest && !n_is_two) stop("performWilcoxTest = TRUE needs exactly two conditions.")
  if (final_args$performWilcoxTest) {
    final_args$wilcoxTestPVTransformFUN <- function(x) defaultPvalueColorTransformer(x, pvThresholds = pvThresholdsVec)
  }

  args_to_write <- final_args[names(final_args) != "binMatrixList"]
  args_to_write$wilcoxTestPVTransformFUN <- NULL
  args_to_write$pvThresholdsVec <- pvThresholdsVec
  is_fun <- vapply(args_to_write, is.function, logical(1))
  args_to_write[is_fun] <- Map(fun_text, args_to_write[is_fun], names(args_to_write[is_fun]))#lapply(args_to_write[is_fun], getFuncName)
  args_to_write$file_tag <- file_tag
  args_to_write$binMatrixList_names <- names(binMatrixList)
  jsonlite::write_json(args_to_write,
                       file.path(plot_dir, paste0(file_tag, ".json")),
                       pretty = TRUE, auto_unbox = TRUE)

  print_args <- args_to_write
  print_args$binMatrixList <- ""
  do.call(plotGroup, final_args)
}

#' Show parameter options for metagene plotting
#' @rdname plotting
#' @param arg Optional character vector of argument names. If given, only arguments with an exact match are printed.
#'
#' @returns Returns no value. Prints the parameters.
#' @export
args_for_metagene_plot <- function(arg = NULL) {
  pkg_path <- find.package("metageneR")
  db <- if (dir.exists(file.path(pkg_path, "man"))) tools::Rd_db(dir = pkg_path) else tools::Rd_db("metageneR")
  rd <- db[["plotGroup.Rd"]]
  if (is.null(rd)) stop("[args_for_metagene_plot] help page of plotGroup not found.")

  # find the \arguments section
  arg_sections <- rd[sapply(rd, function(x) attr(x, "Rd_tag") == "\\arguments")]
  if (length(arg_sections) == 0) stop("[args_for_metagene_plot] plotGroup help page has no arguments section.")

  items <- arg_sections[[1]]

  # keep only \item elements with a non-empty name
  items <- Filter(function(arg) attr(arg, "Rd_tag") == "\\item" && length(arg[[1]]) > 0, items)

  # skip the params specified by wrapper (eg binmatrix)
  wapper_set <- c("binMatrixList", "labels", "title", "palette", "shapeLineType", "wilcoxTestPVTransformFUN",
                  "fixedLabelsStartTotalBins", "fixedLabelsEndTotalBins")
  items <- Filter(function(arg) !(paste(unlist(arg[[1]]), collapse = "") %in% wapper_set), items)
  # keep only the requested args
  if (!is.null(arg)) {
    arg_names <- vapply(items, function(x) paste(unlist(x[[1]]), collapse = ""), character(1))
    unknown <- setdiff(arg, arg_names)
    if (length(unknown) > 0) {
      stop("[args_for_metagene_plot] Not a plotting argument: ", paste(unknown, collapse = ", "),
           ". Call args_for_metagene_plot() for the full list.")
    }
    items <- items[arg_names %in% arg]
  }

  extract_rd_text <- function(node) {
    if (is.character(node)) return(node)
    if (identical(attr(node, "Rd_tag"), "\\preformatted")) {
      content <- paste(sapply(node, extract_rd_text), collapse = "")
      return(sub("^\n+", "", content))
    }
    paste(sapply(node, extract_rd_text), collapse = "")
  }

  # print remaining args
  for (arg in items) {
    name <- paste(unlist(arg[[1]]), collapse = "")
    desc <- paste(sapply(arg[-1], extract_rd_text), collapse = "")
    desc <- trimws(desc)
    cat(name, ":", desc, "\n")
  }
}

#' Metagene plot for all conditions + optionally pairwise comparisons
#'
#' Generates a metagene plot with all conditions and optionally pairwise metagene plots if `plot_pairs` is set to all/specific pairs.
#' Plotting pairs is parallelized with multithreading via `threads` (not supported in RStudio).
#' Loading the data from `run_dir` triggers aggregation of replicates with `aggr_rep_FUN`, the results are cached in
#' run_dir as `matrix_aggr_with_<function>.Rds` (optionally `_nolibnorm.Rds` with normByLibSize = FALSE).
#' Subsequent calls use this Rds object rather than reaggregating, which can be achieved with `overwrite_rds_objects = TRUE`- 
#' If `ids_to_subset` or `gsub_name` is set, nothing is cached. 

#'
#' @param plot_dir Where to save PDF outputs of plotting
#' @param file_tag A character string used as an identifier for the output. 
#'  Appends to the file name: `metagene_<file_tag>_<comparisons>.pdf` for single comparisons, `metagene_all_<file_tag>.pdf` for all samples in one plot plus a .json for each pdf.
#'  This is also the default \code{title}
#' @param plot_prefix Deprecated, use \code{file_tag}. 
#' @param run_dir The run folder where binning took place.
#' The folder should have a 'config.json' file where the parameters for bin_genome live.
#' Default place for coverage files is 'out/' but if it does not exist, the function will look for coverage files in the run_dir itself.
#' @param title A character string for the title of the plot.
#' @param metagene_data Output of \code{\link{load_metagene_data}}. Alternative to \code{run_dir}.
#'  When provided, \code{condition_mapper}, \code{aggr_rep_FUN}, \code{ids_to_subset},
#'  \code{gsub_name}, \code{overwrite_rds_objects}, \code{cov_files_to_ignore} and
#'  \code{normByLibSize} are ignored; set them in \code{load_metagene_data()} instead.
#' @param condition_mapper A data frame with columns "grep_name", "display_name", "color" (optional) and "linetype" (optional)
#' Used to match conditions with line colors, line types, and names to display in the legend.
#' If `NULL` (default), conditions are auto-detected either from an existing RDS or coverage (.sum.tsv) files of the run folder,
#' and default colors are assigned automatically.
#' This can also be used to specify a subset of conditions to plot. See details.
#' @param aggr_rep_FUN A closure. Function to aggregate the replicates of a sample.
#' @param region_start_label,region_end_label A character string for labels of the region start and end.
#' Default is "TSS" and "TTS", respectively.
#' `region_start_label` is also used as the label for the bin if binning was done with a single bin for the gene body.
#' @param start_ticks,end_ticks An integer. Number of ticks to use for start and end labels if auto-generating (when fixedLabelsStart and fixedLabelsEnd not provided).
#' If `NULL` (default), a suitable default is chosen to evenly divide the upstream and downstream bins, respectively.
#' If the specified value does not evenly divide the bins, the closest integer that evenly divides the bins will be used.
#' @param ids_to_subset A character vector of IDs to filter the regions.
#' @param gsub_name A character string to remove from the filename after parsing. Use for cleaner names in the plot.
#' @param threads Number of threads to use for data loading from \code{run_dir} and for pairwise plotting.
#'  Beware of memory as each thread may hold its own copy of the data!
#'  Not supported in RStudio, run sequentially there. 
#' @param overwrite_rds_objects Logical. Should the cached RDS object be overwritten?
#' If `FALSE`, the RDS objects are read, if they exist, to collect the binMatrix objects
#' or are created, if they do not.
#' Default is `FALSE`.
#' @param plot_pairs Controls pairwise comparisons. Use `"all"` to plot all pairwise combinations,
#' or a list of 2-element character vectors to specify explicit pairs
#' (e.g. `list(c("WT", "KO"), c("WT", "DKO"))`). Each element must match a `display_name` in
#' the condition_mapper (equivalently, a name in the subsetted RDS object).
#' If not provided (default), no pairwise plots are generated.
#' @param upstream_bp,downstream_bp Numeric. Lengths in base pairs for the upstream and downstream regions to be shown in the plot, respectively.
#' This is useful if the feature's real upstream and downstream regions differ from the ones specified in the binning procedure.
#' If `NULL` (default), the full upstream/downstream length from the binning config is used automatically.
#' Ignored if `fixedLabelsStart` and `fixedLabelsEnd` are provided, respectively.
#' @param cov_files_to_ignore A regex string passed to `grep(..., invert = TRUE)` to exclude matching coverage files from being read.
#' Default is `".norm.coverage.tsv"` to skip normalized coverage files when raw and normalized files coexist in the coverage folder.
#' Set to `NULL` to disable filtering.
#' @param normByLibSize Logical. Normalize each replicate by its library size when loading from `run_dir`, see \code{\link{load_metagene_data}}. 
#'  Set to FALSE for bedgraphs that are already scaled (e.g. by spike-in factors). Is ignored when using `metagene_data`. 
#'  Default \code{TRUE}.
#' @param normByShapeSum Logical. Normalize by shape sum (intensity). Default \code{FALSE}.
#' @param normByShapeMax Logical. Normalize by shape max. Default \code{FALSE}.
#' @param aggregateFun Function to aggregate each bin across features. Default \code{mean}.
#'  Pass \code{mean}, \code{median} or your own function, e.g. \code{function(x) mean(x, trim = 0.1)}. The name in quotes works, too. 
#'  The y-axis label is derived automatically for \code{mean} and \code{median}, for any other function a generic label is used. Pass \code{ylab} to set a custom label.
#'  See \code{\link{plot_metagene_from_json}} for which methods can be restored in the JSON. 
#' @param pvThresholdsVec Numeric vector of p-value thresholds for colors of the wilcoxon strip (for 2 conditions only)
#' @param ... Further arguments for plotting.
#' Call `args_for_metagene_plot()` to see the options.
#'
#' @details The function relies on the structure of the run directory and the config file to understand where the coverage files are and how to plot.
#' The `run_dir` should have a `config.json` file where the parameters for bin_genome live.
#' The default place for coverage files is `out/` but if it does not exist, the function will look for coverage files in the `run_dir` itself.
#'
#' The list of grouped binMatrix objects (that is cached by saving as RDS) contains the aggregates across replicates.
#' The names of this list correspond to the `display_name` in the `condition_mapper`.
#' Subsetting is done by the display name using an exact match (no grep or regex), to avoid susbtring matches and allow for use of special characters.
#'
#' condition_mapper is automatically generated if not provided by the user.
#' For this purpose, the basename of `.sum.tsv` files in the coverage folder are used to extract the unique condition names.
#'
#' Both at the annotation step and the binning step, upstream and downstream regions are defined:
#' `upstream,downstream` parameters in `make_windows()` and fixedBinSize parameters in `bin_genome()`.
#' This allows the start and end label regions in the plot to extend into the gene body.
#' For this purpose, binning is done by longer fixed bin sizes than the "real" upstream and downstream regions specified for the annotation.
#' Alternatively, the plotting parameters `fixedLabelsStart` and `fixedLabelsEnd` specify
#' the labels for upstream and downstream (see `args_for_metagene_plot()` for more details).
#' The last element of fixedLabelsStart and the first element of fixedLabelsEnd overwrite the region_start_label and region_end_label, respectively.
#'
#' @returns No return value. Creates plots in the `plot_dir`.
#'
#' @export
plot_metagene_experiment <- function(plot_dir, file_tag, run_dir = NULL, title = file_tag,
                                     metagene_data = NULL, 
                                     condition_mapper = NULL, aggr_rep_FUN = mean,
                                     region_start_label = "TSS", region_end_label = "TTS",
                                     start_ticks = NULL, end_ticks = NULL,
                                     ids_to_subset = NULL, gsub_name = NULL,
                                     threads = 1,
                                     overwrite_rds_objects = FALSE,
                                     plot_pairs = NULL, upstream_bp = NULL, downstream_bp = NULL,
                                     cov_files_to_ignore = ".norm.coverage.tsv",
                                     normByLibSize = TRUE, normByShapeSum = FALSE, normByShapeMax = FALSE,
                                     aggregateFun = mean,
                                     pvThresholdsVec = c(0.05, 10^-3, 10^-5),
                                     ..., 
                                     plot_prefix = NULL # deprecated
                                     ) {
  # check deprecated args
  if(!is.null(plot_prefix)) {
    warning("[plot_metagene_experiment] plot_prefix is deprecated, use file_tag instead.")
    if(missing(file_tag)) file_tag <- plot_prefix
  }
  
  # check arguments
  if(is.null(run_dir) && is.null(metagene_data)) stop("Provide either run_dir or metagene_data.")
  if(!is.null(run_dir) && !is.null(metagene_data)) stop("Provide either run_dir or metagene_data, not both.")
  if(!dir.exists(plot_dir)) dir.create(plot_dir)
  
  # load data
  if(is.null(metagene_data)) {
    metagene_data <- load_metagene_data(
      run_dir = run_dir, condition_mapper = condition_mapper, aggr_rep_FUN = aggr_rep_FUN,
      ids_to_subset = ids_to_subset, gsub_name = gsub_name, threads = threads, normByLibSize = normByLibSize,
      overwrite_rds_objects = overwrite_rds_objects, cov_files_to_ignore = cov_files_to_ignore
    )
  }
  grouped <- metagene_data
  config <- attr(metagene_data, "config")
  condition_mapper <- attr(metagene_data, "condition_mapper")
  condition_greps <- condition_mapper[["grep_name"]]
  
  if(is.null(config)) stop("metagene_data has no config attribute. Was it created by load_metagene_data()?")
  
  # validate plot_pairs
  if(!is.null(plot_pairs)) {
    if(identical(plot_pairs, "all")) {
      message("[plot_metagene_experiment] comparing all pairs")
    } else if(is.list(plot_pairs)) {
      bad <- which(!vapply(plot_pairs, function(p) is.character(p) && length(p) == 2L, logical(1)))
      if(length(bad) > 0) stop("[plot_metagene_experiment] plot_pairs elements at index", 
                               paste(bad, collapse = ", "), " are not 2-element character vectors.")
    } else {
      stop("[plot_metagene_experiment] plot_pairs must be NULL, all, or a list of 2-element character vectors.")
    }
  }
  
  if(is.list(plot_pairs)) {
    valid_names <- condition_mapper$display_name
    for(i in seq_along(plot_pairs)) {
      unknown <- setdiff(plot_pairs[[i]], valid_names)
      if(length(unknown) > 0) stop("[plot_metagene_experiment] plot_pairs[[", i, "]] contains unknown condition(s): ", 
                                   paste(unknown, collapse = ", "), ".\n Please use ", paste(valid_names, collapse = ", "))
    }
  }
  
  dotArgs <- list(...)
  if (any(c("binMatrixList", "labels", "title", "normByBinlength", 
            "palette", "shapeLineType", "wilcoxTestPVTransformFUN") %in% names(dotArgs))) {
    warning("[plot_metagene_experiment] Arguments binMatrixList, labels, and title as well as normByBinlength cannot be set via ... Ignoring.\npalette and shapeLineType can be passed via condition_mapper, wilcoxTestPVTransformFUN via pvThresholdsVec")
    dotArgs <- dotArgs[!names(dotArgs) %in% c("binMatrixList", "labels", "title", "normByBinlength", 
                                              "palette", "shapeLineType", "wilcoxTestPVTransformFUN")]
  }
  
  message("[plot_metagene_experiment] Started processing with annotation: ", file_tag)
  message("[plot_metagene_experiment] Using the following conditions: ", paste(condition_mapper$display_name, collapse = ", "))

  # === label settings ===
  if (any(c("fixedLabelsStartTotalBins", "fixedLabelsEndTotalBins") %in% names(dotArgs))) {
    warning("[plot_metagene_experiment] You provided `fixedLabelsStartTotalBins` or `fixedLabelsEndTotalBins` which is going to be ignored, since it is only read from the config.")
  }
  axis_labels <- metagene_axis_labels(config, region_start_label, region_end_label, start_ticks, end_ticks,
                                      upstream_bp, downstream_bp, dotArgs[["fixedLabelsStart"]], dotArgs[["fixedLabelsEnd"]])

  # === Plotting ===
  message("[plot_metagene_experiment] Plotting with condition_mapper: ")
  print(condition_mapper)

  # Update dotArgs with computed local variables so they override user-provided values
  dotArgs <- modifyArgs(dotArgs, c(axis_labels, list(
    title = title,
    normByShapeSum = normByShapeSum,
    normByShapeMax = normByShapeMax,
    aggregateFun = aggregateFun,
    pvThresholdsVec = pvThresholdsVec
  )))

  # Pairwise plotting if wanted
  if (!is.null(plot_pairs)) {
    if (identical(plot_pairs, "all")) {
      # sanity check that there are actually more than two conds
      if(length(condition_greps) < 2) {
        warning("[plot_metagene_experiment] plot_pairs = 'all' needs at least 2 conditions, skipping pairwise plots")
      } else {
        pairs_matrix <- combn(condition_greps, 2)
        pairs_list <- lapply(seq_len(ncol(pairs_matrix)), function(i) {
          greps <- pairs_matrix[, i]
          idx <- match(greps, condition_mapper$grep_name)
          condition_mapper$display_name[idx]
        })
      }
    } else {
      pairs_list <- plot_pairs
    }

    message("[plot_metagene_experiment] Pairwise plotting in threads: ", threads)
    parallel_applier(seq_along(pairs_list), function(comparison_index) {
      display_names <- pairs_list[[comparison_index]]

      color_idx <- match(display_names, condition_mapper$display_name)
      colors <- condition_mapper$color[color_idx]
      linetypes <- condition_mapper$linetype[color_idx]

      message("[plot_metagene_experiment] Drawing plot for ", paste(display_names, collapse = ", "),
              " with color(s) ", paste(colors, collapse = ", "), ".")

      pairwise_comparison <- grouped[display_names]

      do.call(plot_metagene_from_binmatrix, c(list(
        plot_dir = plot_dir,
        file_tag = paste0(file_tag, "_", paste0(gsub(" ", "_", display_names), collapse = "_vs_")),
        binMatrixList = pairwise_comparison,
        palette = colors,
        shapeLineType = linetypes
      ), dotArgs))

      return(paste(display_names, collapse = "_vs_"))
    }, cores = threads, preschedule = TRUE)
  }

  # Plot all genes:
  do.call(plot_metagene_from_binmatrix, c(list(
    plot_dir = plot_dir,
    file_tag = paste0("all_", file_tag),
    binMatrixList = grouped,
    palette = condition_mapper$color,
    shapeLineType = condition_mapper$linetype
  ), dotArgs))
}


#' Re-plot using parameters in json
#'
#' This function enables re-plotting of a metagene plot by using parameters given in a JSON file 
#' and by specifying parameters to overwrite those in the JSON.
#' The JSON file should have an attribute called binMatrixList_names, which indicates the conditions to be compared.
#' The data is taken from the RDS cache of aggregated binmatrices at `path_to_binMatrixList`.
#'
#' @param plot_dir Folder in which to save the plot pdf.
#' @param file_tag File identifier. The output is named `metagene_<file_tag>.pdf` and `<file_tag>.json`
#'    Set to \code{NULL} if the file_tag stored in the JSON file should be used. This overwrites the original plot and JSON if `plot_dir` is the same as for the original.
#' @param path_to_binMatrixList Path to the RDS object of aggregated binMatrices
#'    that has been created by \code{\link{load_metagene_data}()} (also invoked via the plotting functions, not for runs with `ids_to_subset` or `gsub_name`).
#' @param json_file Path to the JSON file with a list of parameters to use in plotting. 
#'    Note: Parameters for \code{aggregateFun} or \code{smooth} are stored as text. 
#'      Functions from a package like median or smooth can be rebuilt from the JSON, 
#'      other functions like \code{function(x) mean(x, trim = tr)} with tr being a value in your session
#'      might fail when re-plotting. Pass the function via \code{aggregateFun = } or \code{smooth = } again
#'      to be safe. 
#' @param ids_to_subset A character vector of feature IDs. Only these features are plotted.
#'    Default `NULL` (all features).
#' @param ... Parameters that overwrite those in the JSON: the plotting arguments listed by
#'    \code{\link{args_for_metagene_plot}()}, `pvThresholdsVec`, and `width`, `height`, `pointsize`
#'    of the PDF. Other arguments of \code{plot_metagene_experiment()} (e.g. `condition_mapper`,
#'    `region_start_label`) have no effect here and are ignored with a warning.
#'
#' @returns No return value. Creates the PDF and JSON in `plot_dir`.
#' @export
plot_metagene_from_json <- function(plot_dir, file_tag, path_to_binMatrixList, json_file, ids_to_subset = NULL, ...) {
  # Argument validity
  if (!file.exists(path_to_binMatrixList)) stop("Path to the binMatrix RDS object not found: ", path_to_binMatrixList)
  if (!grepl("\\.(R|r)ds$", path_to_binMatrixList)) stop("Not an RDS file: ", path_to_binMatrixList)
  if (!file.exists(json_file)) stop("JSON file not found: ", json_file)
  if(!dir.exists(plot_dir)) dir.create(plot_dir)
  
  # Read RDS object created by plot_metagene_experiment
  message("Reading RDS object: ", path_to_binMatrixList)
  grouped <- readRDS(path_to_binMatrixList)

  if (!is.null(ids_to_subset)) {
    # filterByIDs works on binMatrix
    # since grouped has conditions with *aggregated* bin matrices,
    # iterate over conditions
    grouped <- lapply(grouped, filterByIDs, filterIDs = ids_to_subset)
    gc() # lower memory overhead
  }
  
  # subsetting stats (how many rows from binmatrix are saved, how many ids from subsetting vector are actually used)
  if(!is.null(ids_to_subset)) {
    nr_requested <- length(unique(ids_to_subset))
    ids_kept <- rownames(grouped[[1]]@cov)
    nr_missing <- length(setdiff(unique(ids_to_subset), ids_kept))
    if(length(ids_kept) == 0) stop("[plot_metagene_from_json] None of the requested ids in <ids_to_subset> are in the binMatrices, check format.")
    message("[plot_metagene_from_json] ", nr_requested, " ids_to_subset -> ", length(ids_kept), " ids kept in binMatrices + ", nr_missing, " ids not present in the data")
  }

  # Parse parameters from JSON
  plot_parameters <- jsonlite::read_json(json_file, simplifyVector = TRUE)
  # Convert {} parameters back to NULL
  plot_parameters <- lapply(plot_parameters, function(p) if (is.list(p) && length(p) == 0) NULL else p)
  # Fetch file_tag from the json if not given and exists in json
  if (is.null(file_tag) && "file_tag" %in% names(plot_parameters)) { 
    file_tag <- plot_parameters$file_tag
  }

  # Check if the names of RDS match with names specified in the JSON
  if (!("binMatrixList_names" %in% names(plot_parameters))) stop("JSON file does not have binMatrixList_names attribute!")
  binMatrixList_names <- plot_parameters$binMatrixList_names
  if (!all(binMatrixList_names %in% names(grouped))) stop("binMatrixList_names of JSON file does not comply with RDS binMatrixList. The RDS object has names: ", paste(names(grouped), sep = ", "))
  pairwise_comparison <- grouped[binMatrixList_names]

  # remove names attribute unnecessary for plotting
  plot_parameters$binMatrixList_names <- NULL
  plot_parameters$file_tag <- NULL

  # === Overwrite Parameters with Dots === #
  dots <- list(...)
  plot_parameters <- modifyArgs(plot_parameters, dots)
  
  all_args <- c(list(plot_dir = plot_dir, file_tag = file_tag, binMatrixList = pairwise_comparison),
                plot_parameters)

  do.call(plot_metagene_from_binmatrix, all_args)
}

#' metagene plots per feature cluster
#' 
#' generates a pdf with one metagene panel per id set. Metagene panels contain all given conditions and have the same y axis. 
#' Panel titles are the names of \code{id_sets} and the nr of features in each cluster. 
#' Other behavior is like \code{\link{plot_metagene_experiment}}, refer to this documentation for more information.
#' 
#' @inheritParams plot_metagene_experiment
#' @param file_tag Character string to name the output. The file is named \code{"metagene_clusters_<file_tag>.pdf"}.
#' @param id_sets Named list of character vectors containing feature ids, possible source \code{$clusters} from \code{\link{cluster_metagene}}
#' @param pvThresholdsVec Numeric vector of p-value thresholds for colors of the wilcoxon strip (for 2 conditions only)
#' @param ... Further plotting arguments, see \code{args_for_metagene_plot()}. \code{width} and \code{height} set the PDF size (default 14 x 4 per panel, pass
#'  \code{height} for many sets). Panel titles are the names of \code{id_sets}; \code{title} is not supported. The legend is drawn in the
#'  first panel and the x-axis in the last one; pass \code{showLegend}/\code{showXLab} (one value per panel)
#'  to change that.
#' @export
plot_metagene_clusters <- function(plot_dir, file_tag, id_sets, metagene_data = NULL, run_dir = NULL, 
                                   condition_mapper = NULL, aggr_rep_FUN = mean, region_start_label = "TSS", region_end_label = "TTS", 
                                   start_ticks = NULL, end_ticks = NULL, upstream_bp = NULL, downstream_bp = NULL, 
                                   ids_to_subset = NULL, gsub_name = NULL, threads = 1, 
                                   overwrite_rds_objects = FALSE, cov_files_to_ignore = ".norm.coverage.tsv", 
                                   normByLibSize = TRUE, normByShapeSum = FALSE, normByShapeMax = FALSE, aggregateFun = mean, 
                                   pvThresholdsVec = c(0.05, 10^-3, 10^-5), ...) {
  
  # check arguments
  if(is.null(run_dir) && is.null(metagene_data)) stop("Provide either run_dir or metagene_data.")
  if(!is.null(run_dir) && !is.null(metagene_data)) stop("Provide either run_dir or metagene_data, not both.")
  if(!dir.exists(plot_dir)) dir.create(plot_dir)
  
  # load data
  if(is.null(metagene_data)) {
    metagene_data <- load_metagene_data(
      run_dir = run_dir, condition_mapper = condition_mapper, aggr_rep_FUN = aggr_rep_FUN,
      ids_to_subset = ids_to_subset, gsub_name = gsub_name, threads = threads, normByLibSize = normByLibSize,
      overwrite_rds_objects = overwrite_rds_objects, cov_files_to_ignore = cov_files_to_ignore
    )
  }
  config <- attr(metagene_data, "config")
  condition_mapper <- attr(metagene_data, "condition_mapper")
  if(is.null(config)) stop("metagene_data has no config attribute. Was it created by load_metagene_data()?")
  
  ids_present <- rownames(metagene_data[[1]]@cov)
  for(set in names(id_sets)) {
    nr_found <- sum(unique(id_sets[[set]]) %in% ids_present)
    message("[plot_metagene_clusters] ", set, " has ", nr_found, " of ", length(unique(id_sets[[set]])), " ids in the data")
    if(nr_found == 0) stop("[plot_metagene_clusters] none of the ids of set ", set, " are present in the matrix.")
  }
  
  dotArgs <- list(...)
  pdf_width  <- if(!is.null(dotArgs$width))  dotArgs$width  else 14
  pdf_height <- if(!is.null(dotArgs$height)) dotArgs$height else 4 * length(id_sets)
  dotArgs$width  <- NULL
  dotArgs$height <- NULL
  reserved <- c("binMatrixList", "interestLists", "bodyLabels", "fixedLabelsStartTotalBins", "fixedLabelsEndTotalBins",
                "palette", "shapeLineType", "performWilcoxTest", "wilcoxTestPVTransformFUN",
                "normByBinlength", "name", "asIsYlab",
                "metaDataNorm", "isListGeneList", "transGeneMapping", "maxTranscripts", "removeEndings", "psCount", "normName", "applyAggregatedNorm")
  bad_params <- intersect(names(dotArgs), reserved)
  if(length(bad_params) > 0) {
    warning("[plot_metagene_clusters] Ignoring args that are not supported or set from config: ", paste(bad_params, collapse = ","))
    dotArgs <- dotArgs[!names(dotArgs) %in% bad_params]
  }
  
  axis_labels <- metagene_axis_labels(config, region_start_label, region_end_label, start_ticks, end_ticks,
                                      upstream_bp, downstream_bp, dotArgs[["fixedLabelsStart"]], dotArgs[["fixedLabelsEnd"]])
  
  n_panels <- length(id_sets)
  args <- list(showLegend = c(TRUE, rep(FALSE, n_panels - 1)),
               showXLab = c(rep(FALSE, n_panels - 1), TRUE),
               showYLab = TRUE)
  args <- modifyArgs(args, dotArgs)
  args <- modifyArgs(args, list(
    binMatrixList = metagene_data,
    interestLists = id_sets,
    bodyLabels = axis_labels$labels,
    fixedLabelsStart = axis_labels$fixedLabelsStart,
    fixedLabelsStartTotalBins = axis_labels$fixedLabelsStartTotalBins,
    fixedLabelsEnd = axis_labels$fixedLabelsEnd,
    fixedLabelsEndTotalBins = axis_labels$fixedLabelsEndTotalBins,
    palette = condition_mapper$color,
    shapeLineType = condition_mapper$linetype,
    normByShapeSum = normByShapeSum,
    normByShapeMax = normByShapeMax,
    aggregateFun = aggregateFun,
    performWilcoxTest = length(metagene_data) == 2,
    wilcoxTestPVTransformFUN = function(x) defaultPvalueColorTransformer(x, pvThresholds = pvThresholdsVec)
  ))
  
  pdf(file.path(plot_dir, paste0("metagene_clusters_", file_tag, ".pdf")), width = pdf_width, height = pdf_height)
  on.exit(dev.off(), add = TRUE)
  do.call(plotMergedShape, args)
  invisible(NULL) # suppresses ugly print of plotMergedShape
}

#' Load metagene data from a run directory
#'
#' Reads binning results from a run directory, groups replicates by condition,
#' and returns the aggregated data. The result can be passed to
#' \code{\link{plot_metagene_experiment}} or \code{\link{get_metagene_profiles}}
#' to avoid re-loading from disk.
#'
#' @param run_dir The run folder where binning took place.
#'   Must contain a \code{config.json} file.
#' @param condition_mapper A data frame with columns \code{grep_name}, \code{display_name},
#'   and optionally \code{color} and \code{linetype}. If \code{NULL} (default),
#'   conditions are auto-detected from coverage files or a cached RDS.
#' @param aggr_rep_FUN Function to aggregate replicates. Default \code{mean}.
#' @param ids_to_subset Character vector of IDs to filter regions.
#' @param gsub_name Character string to remove from filenames for cleaner names.
#' @param threads Number of threads for parallel processing.
#' @param overwrite_rds_objects Logical. Overwrite cached RDS? Default \code{FALSE}.
#' @param cov_files_to_ignore Regex to exclude coverage files. Default \code{".norm.coverage.tsv"}.
#' @param normByLibSize Logical. Normalize each replicate by its library size (total coverage in the .sum.tsv file) and multiply by 10^9 before aggregating. 
#'  Set to \code{FALSE} for bedgraphs that are already scaled (e.g. by spike-in factors). 
#'  Default \code{TRUE}. Cached in a separate file (\code{matrix_aggr_with_mean_nolibnorm.Rds} for \code{aggr_rep_FUN = mean})
#' @returns A named list of aggregated binMatrix objects (one per condition).
#'   Can be passed as \code{metagene_data} to \code{plot_metagene_experiment}
#'   or \code{get_metagene_profiles}.
#'
#' @export
load_metagene_data <- function(run_dir, condition_mapper = NULL, aggr_rep_FUN = mean, ids_to_subset = NULL, 
                               gsub_name = NULL, threads = 1, overwrite_rds_objects = FALSE, 
                               cov_files_to_ignore = ".norm.coverage.tsv", normByLibSize = TRUE) {
  # sanity checks
  if(!dir.exists(run_dir)) stop("Run dir does not exist: ", run_dir)
  if(!file.exists(file.path(run_dir, "config.json"))) stop("config.json does not exist in run dir")
  
  config <- jsonlite::read_json(file.path(run_dir, "config.json"), simplifyVector = TRUE)
  
  cov_folder <- file.path(run_dir, "out")
  if (!dir.exists(cov_folder)) cov_folder <- run_dir
  
  cov_files <- list.files(path = cov_folder, pattern = "\\.sum\\.tsv$", full.names = FALSE)
  # check if there are coverage files
  if (length(cov_files) == 0) {
    stop("No coverage files found in the coverage folder: ", cov_folder)
  }
  
  # Cached RDS path -> use to auto-generate condition_mapper and for fast reading
  aggr_func <- getFuncName(aggr_rep_FUN)
  rds_object <- file.path(run_dir, paste0("matrix_aggr_with_", aggr_func, if(!normByLibSize) "_nolibnorm", ".Rds"))
  
  if(is.null(condition_mapper)){
    message("[load_metagene_data] Autogenerating condition_mapper.")
    if(file.exists(rds_object)) {
      message("[load_metagene_data] Reading condition names from existing RDS: ", rds_object)
      grouped_temp <- readRDS(rds_object)
      conditions <- names(grouped_temp)
    } else {
      message("[load_metagene_data] Extracting condition names from coverage files in ", cov_folder)
      conditions <- unique(gsub("\\.sum\\.tsv$", "", basename(cov_files)))
      conditions <- sort(conditions)
    }
    condition_mapper <- data.frame(
      grep_name = conditions, 
      color = grDevices::hcl.colors(length(conditions), palette = "Set 2"), 
      linetype = rep(1, length(conditions)), 
      display_name = conditions, 
      stringsAsFactors = FALSE)
  }
  
  # Validate condition_mapper
  required_columns <- c("grep_name", "display_name")
  absent_columns_in_mapper <- setdiff(required_columns, names(condition_mapper))
  
  if(length(absent_columns_in_mapper) > 0)
    stop("condition_mapper data frame does not have the required columns: ", paste(absent_columns_in_mapper, collapse = ", "))
  
  if(!("color" %in% names(condition_mapper))) {
    condition_mapper$color <- grDevices::hcl.colors(nrow(condition_mapper), palette = "Set 2")
  }
  
  if(!("linetype" %in% names(condition_mapper))) {
    condition_mapper$linetype <- rep(1, nrow(condition_mapper))
  }
  
  condition_greps <- condition_mapper[["grep_name"]]
  
  if(!file.exists(rds_object) || overwrite_rds_objects) {
    message("[load_metagene_data] No RDS object found or overwrite-mode on: ", rds_object)
    grouped <- create_binmatrix(cov_folder, condition_greps, condition_mapper, 
                                aggregate_FUN = aggr_rep_FUN, ids_to_subset = ids_to_subset, 
                                gsub_name = gsub_name, ignore = cov_files_to_ignore, cores = threads, 
                                normByLibSize = normByLibSize)
    if (is.null(ids_to_subset) && is.null(gsub_name)) {
      # only saving if run dir is writable
      cached <- tryCatch({ 
        suppressWarnings(saveRDS(grouped, file = rds_object)); TRUE 
        }, error = function(e) FALSE)
      if (cached) {
        message("[load_metagene_data] Cached RDS for next time: ", rds_object)
      } else {
        message("[load_metagene_data] Not caching, run_dir is not writable: ", run_dir)
      }
    } else {
      message("[load_metagene_data] Not caching, data was created with ids_to_subset/gsub_name; the RDS cache must hold the full data.")
    }
  } else {
    message("[load_metagene_data] Reading RDS object: ", rds_object)
    grouped <- readRDS(rds_object)
    
    # Subset RDS based on samples given in $display_name of condition_mapper
    missing_from_rds <- setdiff(condition_mapper$display_name, names(grouped))
    if (length(missing_from_rds) > 0) {
      in_rds_not_requested <- setdiff(names(grouped), condition_mapper$display_name)
      stop("[load_metagene_data] Some requested conditions not found in RDS.\n",
           "    requested but not in RDS: ", paste(missing_from_rds, collapse = ", "), "\n",
           "    In RDS but not requested: ", paste(in_rds_not_requested, collapse = ", "))
    }
    to_drop <- setdiff(names(grouped), condition_mapper$display_name)
    grouped[to_drop] <- NULL
    grouped <- grouped[condition_mapper$display_name]

    if (!is.null(ids_to_subset)) {
      # filterByIDs works on binMatrix
      # since grouped has conditions with *aggregated* bin matrices,
      # iterate over conditions
      grouped <- lapply(grouped, filterByIDs, filterIDs = ids_to_subset)
      gc() # lower memory overhead
    }
  }
  
  # subsetting stats (how many rows from binmatrix are saved, how many ids from subsetting vector are actually used)
  if(!is.null(ids_to_subset)) {
    nr_requested <- length(unique(ids_to_subset))
    ids_kept <- rownames(grouped[[1]]@cov)
    nr_missing <- length(setdiff(unique(ids_to_subset), ids_kept))
    if(length(ids_kept) == 0) stop("[load_metagene_data] None of the requested ids in <ids_to_subset> are in the binMatrices, check format.")
    message("[load_metagene_data] ", nr_requested, " ids_to_subset -> ", length(ids_kept), " ids kept in binMatrices + ", nr_missing, " ids not present in the data")
  }
  
  # add config as hidden metadata
  attr(grouped, "config") <- config
  attr(grouped, "condition_mapper") <- condition_mapper
  return(grouped)
}

#' Extract metagene profiles as a data.frame
#'
#' Returns the aggregated per-bin signal profiles that would be plotted
#' by \code{\link{plot_metagene_experiment}}, as a data.frame for downstream
#' analysis or custom plotting (e.g. with ggplot2).
#'
#' @param run_dir The run folder where binning took place. Provide either
#'   \code{run_dir} or \code{metagene_data}, not both.
#' @param metagene_data Output of \code{\link{load_metagene_data}}. Provide either
#'   this or \code{run_dir}.
#' @param condition_mapper See \code{\link{plot_metagene_experiment}}.
#'   Ignored when \code{metagene_data} is provided.
#' @param aggr_rep_FUN Function to aggregate replicates. Default \code{mean}.
#'   Ignored when \code{metagene_data} is provided.
#' @param ids_to_subset Character vector of IDs to filter regions.
#'   Ignored when \code{metagene_data} is provided.
#' @param gsub_name Character string to remove from filenames.
#'   Ignored when \code{metagene_data} is provided.
#' @param threads Number of threads. Ignored when \code{metagene_data} is provided.
#' @param overwrite_rds_objects Logical. Ignored when \code{metagene_data} is provided.
#' @param cov_files_to_ignore Regex to exclude files. Ignored when \code{metagene_data} is provided.
#' @param normByLibSize Logical. See \code{\link{load_metagene_data}}. Default \code{TRUE}.
#'   Ignored when \code{metagene_data} is provided.
#' @param normByShapeSum Logical. Normalize by shape sum. Default \code{FALSE}.
#' @param normByShapeMax Logical. Normalize by shape max. Default \code{FALSE}.
#' @param aggregateFun Function to aggregate across features per bin. Default \code{mean}.
#' @param format Output format: \code{"wide"} (default, one column per condition)
#'   or \code{"long"} (columns: condition, bin, value).
#'
#' @returns A data.frame. Wide: columns \code{bin}, plus one per condition.
#'   Long: columns \code{condition}, \code{bin}, \code{value}.
#'   Note: Values are coverage per bp aggregated over features (per default scaled as if each sample had 10^9 covered bases)
#'         Data loaded with \code{normByLibSize = FALSE} keeps the scale of the bedgraphs
#'
#' @export
get_metagene_profiles <- function(run_dir = NULL, metagene_data = NULL, condition_mapper = NULL, 
                                  aggr_rep_FUN = mean, ids_to_subset = NULL, gsub_name = NULL, 
                                  threads = 1, overwrite_rds_objects = FALSE, cov_files_to_ignore = ".norm.coverage.tsv", 
                                  normByLibSize = TRUE, normByShapeSum = FALSE, normByShapeMax = FALSE,
                                  aggregateFun = mean, format = c("wide", "long")) {
  format <- match.arg(format)
  if(is.null(run_dir) && is.null(metagene_data)) stop("Provide either run_dir or metagene_data.")
  if(!is.null(run_dir) && !is.null(metagene_data)) stop("Provide either run_dir or metagene_data, not both.")
  
  if(!is.null(run_dir)) {
    metagene_data <- load_metagene_data(run_dir = run_dir, condition_mapper = condition_mapper,
                                        aggr_rep_FUN = aggr_rep_FUN, ids_to_subset = ids_to_subset,
                                        gsub_name = gsub_name, threads = threads,
                                        overwrite_rds_objects = overwrite_rds_objects,
                                        cov_files_to_ignore = cov_files_to_ignore, 
                                        normByLibSize = normByLibSize)
  }
  
  profiles <- lapply(names(metagene_data), function(cond) {
    meta <- getSummedShape(metagene_data[[cond]], normByShapeSum = normByShapeSum, normByShapeMax = normByShapeMax, aggregateFun = aggregateFun)
    meta@attributes[["meta"]]
  })
  names(profiles) <- names(metagene_data)
  
  if(format == "wide") {
    out <- as.data.frame(profiles, check.names = FALSE)
    out <- cbind(bin = seq_len(nrow(out)), out)
  } else {
    n_bins <- length(profiles[[1]])
    out <- data.frame(
      condition = rep(names(profiles), each = n_bins), 
      bin = rep(seq_len(n_bins), times = length(profiles)), 
      value = unlist(profiles, use.names = FALSE), 
      stringsAsFactors = FALSE
    )
  }
  return(out)
}


#' Heatmap of binMatrix conditions
#' 
#' Draws one heatmap of per-feature coverage in each bin per condition into a single pdf.
#' 
#' @param output_pdf Path to the output PDF file.
#' @param metagene_data Output of \code{\link{load_metagene_data}}. Provide
#'   either this or \code{run_dir}.
#' @param run_dir The run folder where binning took place. Forwarded to
#'   \code{\link{load_metagene_data}} together with \code{...}.
#' @param aggr_rep_FUN Function to aggregate replicates. Default \code{mean}.
#' @param ids_to_subset Character vector of IDs to filter regions.
#' @param gsub_name Character string to remove from filenames for cleaner names.
#' @param threads Number of threads for parallel processing.
#' @param overwrite_rds_objects Logical. Overwrite cached RDS? Default \code{FALSE}.
#' @param cov_files_to_ignore Regex to exclude coverage files. Default \code{".norm.coverage.tsv"}.
#' @param normByLibSize Forwarded to \code{\link{load_metagene_data}} when \code{run_dir} is given. Default \code{TRUE}.
#' @param row_order_by How to order rows. One of:
#'   \describe{
#'     \item{\code{"mean"}}{Sort descending by row mean. Fast, O(n log n).
#'       Recommended for large matrices (>5k rows).}
#'     \item{\code{"hclust"}}{Hierarchical clustering (Ward's method) via
#'       \code{fastcluster::hclust()} + \code{parallelDist::parDist()}.
#'       Slow for large matrices (O(n²) memory and time).}
#'     \item{\code{"none"}}{Keep original row order.}
#'   }
#'   Default \code{"mean"}.
#' @param cluster_cores Integer. Number of cores for parallel distance matrix
#'   computation via \code{parallelDist::parDist()}. Only used when
#'   \code{row_order_by = "hclust"}. Default \code{1}.
#' @param id_sets Named list of character vectors containing feature ids (e.g. from \code{\link{cluster_metagene}$clusters}). 
#'  Heatmaps are annotated with these clusters, features not in one of these sets are dropped. 
#'  With \code{id_sets}, rows are ordered by \code{row_order_by} for the first condition, the order is kept for all following conditions. Set \code{"none"} for rows to be ordered exactly as the vectors.
#'  Default \code{NULL}: no subsets used, rows are ordered individually for each condition.
#' @param colors Character vector of at least 2 colors defining the gradient.
#'   Default is a viridis palette (dark purple → yellow), which maps
#'   near-zero values to dark purple rather than white/light colors.
#' @param quantile_range Numeric vector of length 2 in \code{[0, 1]} giving the
#'   lower and upper quantiles used to anchor the color scale. Values outside
#'   this range are clipped to the nearest color. Default \code{c(0.01, 0.99)},
#'   which prevents a few high-coverage outliers from washing out the rest.
#'   Set to \code{c(0, 1)} to use the full min–max range.
#' @param upstream_label,downstream_label Labels for the TSS and TTS boundary
#'   marks drawn above and below the heatmap. Their positions come from the fixed-size
#'   upstream and downstream bins of the binning run (`fixedBinSizeUpstream`/`Downstream`
#'   in \code{\link{bin_genome}()}); a side without fixed bins gets no mark.
#'   Defaults: \code{"TSS"}, \code{"TTS"}.
#' @param legend_name Title of the color legend. Default \code{NULL} derives it from the
#'  normalization state recorded in the binMatrix object, similar to the metagene plots.
#' @param pdf_width,pdf_height PDF dimensions in inches. Defaults: 7 x 10.
#' @param condition_mapper Forwarded to \code{\link{load_metagene_data}} when \code{run_dir} is given.
#'
#' @details
#' One page per condition. Rendering uses \code{ComplexHeatmap} with
#' \code{use_raster = TRUE} and \code{raster_resize_mat = TRUE}. Resolution is reduced 
#' to keep the PDF small for genome-wide matrices. 
#' Color scale is shared across all conditions. Row ordering is applied before
#' passing to \code{ComplexHeatmap} with \code{cluster_rows = FALSE}.
#' The TSS/TTS marks are placed from the fixed up-/downstream bins stored in the binning config
#' and drawn via \code{anno_mark}.
#' With \code{id_sets} rows are grouped into clusters in the order of the list.
#'
#' @returns Invisibly returns \code{output_pdf}.
#' @export
#'
#' @examples
#' \dontrun{
#'   heatmap_binMatrix(
#'     run_dir      = "run/",
#'     output_pdf   = "plots/heatmaps.pdf",
#'     row_order_by = "mean"
#'   )
#' }
heatmap_binMatrix <- function(output_pdf, run_dir = NULL, metagene_data = NULL,
                              condition_mapper = NULL, aggr_rep_FUN = mean, ids_to_subset = NULL, 
                              gsub_name = NULL, threads = 1, overwrite_rds_objects = FALSE, 
                              cov_files_to_ignore = ".norm.coverage.tsv",
                              normByLibSize = TRUE,
                              row_order_by = c("mean", "hclust", "none"),
                              cluster_cores = 1L,
                              id_sets = NULL,
                              colors = NULL,
                              quantile_range = c(0.01, 0.99),
                              upstream_label = "TSS", downstream_label = "TTS",
                              legend_name = NULL,
                              pdf_width = 7, pdf_height = 10) {
  row_order_by <- match.arg(row_order_by)
  
  # check arguments
  if(is.null(run_dir) && is.null(metagene_data)) stop("Provide either run_dir or metagene_data.")
  if(!is.null(run_dir) && !is.null(metagene_data)) stop("Provide either run_dir or metagene_data, not both.")
  
  # load data
  if(is.null(metagene_data)) {
    metagene_data <- load_metagene_data(
      run_dir = run_dir, condition_mapper = condition_mapper, aggr_rep_FUN = aggr_rep_FUN,
      ids_to_subset = ids_to_subset, gsub_name = gsub_name, threads = threads,
      overwrite_rds_objects = overwrite_rds_objects, cov_files_to_ignore = cov_files_to_ignore, 
      normByLibSize = normByLibSize
    )
  }
  
  # validate id sets if set
  if(!is.null(id_sets)) {
    if (!is.list(id_sets) || length(id_sets) == 0 || is.null(names(id_sets)) || any(names(id_sets) == "") ||
        anyDuplicated(names(id_sets)) || !all(vapply(id_sets, is.character, logical(1))))
      stop("<id_sets> must be a list of character vectors with feature ids and unique names like $clusters from cluster_metagene()")
    if(anyNA(unlist(id_sets))) stop("<id_sets> contain NA")
    if(anyDuplicated(unlist(lapply(id_sets, unique)))) stop("<id_sets> overlap, a feature can only be in one list")
  }
  
  grouped <- metagene_data
  if (!is.list(grouped) || is.null(names(grouped))) stop("metagene_data must be a named list of binMatrix objects (see load_metagene_data()).")
  n <- length(grouped)
  if(n == 0) stop("metagene_data is empty.")
  message("[heatmap_binmatrix] Data has ", n, " condition(s).")
  
  # render title
  if(is.null(legend_name)) {
    binMat1 <- grouped[[1]]
    legend_name <- if(isTRUE(getAttribute(binMat1, "norm.binlength"))) "coverage per bp" else "coverage per bin"
    if(isTRUE(getAttribute(binMat1, "norm.libsize"))) legend_name <- paste0(legend_name, "\n/ library size * \n", 10^9)
    if (isTRUE(getAttribute(binMat1, "norm.maxShape"))) legend_name <- "coverage normed\nby shape max"
    if (isTRUE(getAttribute(binMat1, "norm.sumShape"))) legend_name <- "coverage normed\nby shape sum"
  }
  
  # package checks
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE))
    stop("Package 'ComplexHeatmap' required. Install via: BiocManager::install('ComplexHeatmap')")
  if (!requireNamespace("circlize", quietly = TRUE))
    stop("Package 'circlize' required. Install via: install.packages('circlize')")
  if (row_order_by == "hclust") {
    if (!requireNamespace("fastcluster", quietly = TRUE))
      stop("Package 'fastcluster' required for hclust. Install via: install.packages('fastcluster')")
    if (!requireNamespace("parallelDist", quietly = TRUE))
      stop("Package 'parallelDist' required for hclust. Install via: install.packages('parallelDist')")
  }
  
  if (is.null(colors)) colors <- grDevices::hcl.colors(9, "viridis")
  
  mats <- lapply(grouped, function(bm) bm@cov)
  if(!is.null(id_sets)) {
    keep <- unique(unlist(id_sets))
    mats <- lapply(mats, function(m) m[rownames(m) %in% keep, , drop = FALSE])
    found <- vapply(id_sets, function(ids) sum(unique(ids) %in% rownames(mats[[1]])), integer(1))
    if (any(found == 0)) stop("[heatmap_binMatrix] None of the ids of <id_sets> '", 
                              paste(names(id_sets)[found == 0], collapse = "', '"), "' are in the data, check format.")
  }
  
  # Shared color function across all conditions, clipped to quantile range
  all_vals <- unlist(lapply(mats, as.vector), use.names = FALSE)
  all_vals <- all_vals[is.finite(all_vals)]
  col_limits <- quantile(all_vals, probs = quantile_range)
  message("[heatmap_binMatrix] Color scale clipped to [",
          round(col_limits[1], 3), ", ", round(col_limits[2], 3),
          "] (quantiles ", quantile_range[1], "-", quantile_range[2], ")")
  col_fun  <- circlize::colorRamp2(
    seq(col_limits[1], col_limits[2], length.out = length(colors)),
    colors
  )
  
  # Region boundaries from the fixed up-/downstream bins in the binning config
  boundary_at <- NULL
  boundary_labels <- NULL
  bin_config <- attr(grouped, "config")$bin_genome
  fixed_bins <- function(x) if (length(x) > 0) as.integer(strsplit(as.character(x), ":")[[1]][2]) else 0L
  up_bins   <- fixed_bins(bin_config$fixedBinSizeUpstream)
  down_bins <- fixed_bins(bin_config$fixedBinSizeDownstream)
  body_bins <- ncol(grouped[[1]]@cov) - up_bins - down_bins
  if (up_bins > 0) {
    boundary_at <- c(boundary_at, up_bins)
    boundary_labels <- c(boundary_labels, upstream_label)
  }
  if (down_bins > 0) {
    boundary_at <- c(boundary_at, up_bins + body_bins)
    boundary_labels <- c(boundary_labels, downstream_label)
  }
  message("[heatmap_binMatrix] Region boundaries: ",
          up_bins, " upstream / ", body_bins, " body / ", down_bins, " downstream bins.")
  
  # generate cluster bands
  row_split <- NULL
  if(!is.null(id_sets)) {
    ref <- mats[[1]]
    bands <- lapply(id_sets, function(ids) rownames(order_heatmap_rows(ref[intersect(ids, rownames(ref)), , drop = FALSE], row_order_by, cluster_cores)))
    sizes <- vapply(bands, length, integer(1))
    requested <- vapply(id_sets, function(ids) length(unique(ids)), integer(1))
    message("[heatmap_binMatrix] Heatmap bands (ids found / requested): ", paste0(names(id_sets), " = ", sizes, "/", requested, collapse = ", "),
            "; rows ordered by ", row_order_by, " of ", names(mats)[1])
    band_labels <- paste0(names(id_sets), "\n(n=", sizes, ")")
    row_split <- factor(rep(band_labels, sizes), levels = band_labels)
    row_order <- unlist(bands, use.names = FALSE)
  }
  
  dir.create(dirname(output_pdf), showWarnings = FALSE, recursive = TRUE)
  
  pdf(output_pdf, width = pdf_width, height = pdf_height)
  on.exit(dev.off(), add = TRUE)
  
  for (cond_name in names(mats)) {
    message("[heatmap_binMatrix] Processing condition: ", cond_name)
    mat <- mats[[cond_name]]
    
    if (nrow(mat) == 0L) {
      warning("Condition '", cond_name, "': empty matrix, skipping.")
      next
    }
    
    if(is.null(id_sets)) {
      message("[heatmap_binMatrix] ordering ", nrow(mat), " rows by ", row_order_by, " for: ", cond_name)
      mat <- order_heatmap_rows(mat, row_order_by, cluster_cores)
    } else {
      mat <- mat[row_order, , drop = FALSE]
    }
    
    top_anno <- if (!is.null(boundary_at))
      ComplexHeatmap::HeatmapAnnotation(
        which = "column",
        mark  = ComplexHeatmap::anno_mark(
          at        = boundary_at,
          labels    = boundary_labels,
          side      = "top",
          labels_gp = grid::gpar(fontsize = 9)
        )
      )
    else NULL
    
    bottom_anno <- if (!is.null(boundary_at))
      ComplexHeatmap::HeatmapAnnotation(
        which = "column",
        mark  = ComplexHeatmap::anno_mark(
          at        = boundary_at,
          labels    = boundary_labels,
          side      = "bottom",
          labels_gp = grid::gpar(fontsize = 9)
        )
      )
    else NULL
    
    ht <- ComplexHeatmap::Heatmap(
      mat,
      col                = col_fun,
      na_col             = grDevices::hcl.colors(1, "viridis"),
      name               = legend_name,
      column_title       = cond_name,
      show_row_names     = FALSE,
      show_column_names  = FALSE,
      cluster_rows       = FALSE,
      cluster_columns    = FALSE,
      row_split          = row_split,
      cluster_row_slices = FALSE,
      row_title_rot      = 0,
      row_gap            = grid::unit(2, "mm"),
      top_annotation     = top_anno,
      bottom_annotation  = bottom_anno,
      use_raster         = TRUE,
      raster_resize_mat  = TRUE,
      height             = grid::unit(pdf_height - 2, "inches")
    )
    
    ComplexHeatmap::draw(ht)
    message("[heatmap_binMatrix] Page written for: ", cond_name)
  }
  
  message("[heatmap_binMatrix] Done. PDF saved: ", output_pdf)
  invisible(output_pdf)
}


# ===== HELPERS =====

#' Collect binTables
#'
#' @param folder Path to the directory of coverage files.
#' @param condition A character string to filter the condition/sample.
#' @param annotation A character string to filter the annotation/region.
#' @param gsub_name A character string to remove from the filename after parsing.
#' @param ids_to_subset A character vector to subset regions
#' @param ignore A character string to filter out files. Generally used for .norm files.
#'
#' @returns a list of binTables.
#' @noRd
getBinTable <- function(folder, condition, gsub_name = NULL, ids_to_subset = NULL, ignore = NULL, cores = 1){
  # Does the folder exist?
  if(!dir.exists(folder)) stop("Coverage folder for binTables does not exist! Check: ", folder)

  # filter with condition in the name
  rep_list <- list.files(path = folder,
                         pattern = paste0(condition, ".*\\.coverage\\.tsv"),
                         full.names = T)

  # filter out the files with the name to ignore
  if(!is.null(ignore)) rep_list <- grep(ignore, rep_list, invert = T, value = TRUE)

  # fail if empty
  if (length(rep_list) == 0) {
    stop(sprintf("[getBinTable] No files found for condition '%s'. Check your spelling or folder path.", condition))
  }

  message("[getBinTable] Replicates found for condition '", condition, "': ", paste(basename(rep_list), collapse = ", "))

  # filter sum files as well
  cov_list <- list.files(path = folder,
                         pattern = paste0(condition, ".*\\.sum\\.tsv"),
                         full.names = T)

  # Check that we have matching coverage and sum files
  if (length(rep_list) != length(cov_list)) {
    stop("[getBinTable] Mismatch: found ", length(rep_list), " coverage files but ", length(cov_list),
         " sum files for condition '", condition, "'. ",
         "Coverage files: ", paste(basename(rep_list), collapse = ", "), ". ",
         "Sum files: ", paste(basename(cov_list), collapse = ", "))
  }

  # Create names from coverage file basenames
  cond_names <- if (is.null(gsub_name)) basename(rep_list) else gsub(gsub_name, "", basename(rep_list))

  if(length(cond_names) == 0) stop("[getBinTable] Names of binTables are empty! Did you mistype the condition? Condition: ", condition)

  names(rep_list) <- cond_names
  names(cov_list) <- cond_names

  message(sprintf("[getBinTable] Reading %d bin tables using %d cores...", length(rep_list), cores))

  cond_list <- parallel_applier(cond_names, function(x) {
    message("[getBinTable]     Bin table name: ", x,
            "\n                     Reading replicate ", rep_list[[x]],
            "\n                     with the coverage sum: ", cov_list[[x]])

    res <- readBinTable(rep_list[[x]], cov_list[[x]], ids_to_subset = ids_to_subset)

    gc()
    return(res)
    }, cores = cores)

  # Are bin tables actually empty? (should not happen)
  if(length(cond_list) == 0) stop("List of binTables is found to be empty! Did you mistype the condition? Condition: ", condition)

  names(cond_list) <- cond_names
  return(cond_list)
}



#' Create binMatrix objects
#'
#' Read from the coverage folder,
#' group by conditions and
#' aggregate results using the provided aggregation function.
#'
#' @param cov_folder Coverage folder, where the binning results are
#' @param condition_greps Patterns for each condition (will match coverage file names)
#' @param annotation_grep A character string to filter the annotation/region.
#' @param condition_mapper See plot_metagene_experiment
#' @param aggregate_FUN See plot_metagene_experiment
#' @param normByLibSize See load_metagene_data
#'
#' @returns a list of aggregated binMatrix table results
#' @noRd
create_binmatrix <- function(cov_folder, condition_greps, condition_mapper, aggregate_FUN, normByLibSize = TRUE,
                             ids_to_subset = NULL, gsub_name = NULL, ignore = ".norm.coverage.tsv", cores = 1) {
  # read bin tables from the coverage folder
  message("Cores specified for BinMatrix creation: ", cores)
  bin_tables <- parallel_applier(condition_greps, function(cond_name) {
    res <- getBinTable(folder = cov_folder,
                condition = cond_name,
                ignore = ignore, # TODO: hard-coded ignore
                gsub_name = gsub_name,
                ids_to_subset = ids_to_subset,
                cores = cores)
    gc()
    return(res)
  }, cores = 1) # no parallelism, because this might cause out-of-memory

  # Assign names for named access: bin_tables[[display_name]]
  names(bin_tables) <- condition_mapper$display_name

  gc() # garbage collection to get some space in case of memory shortage

  # summarize each condition using aggregate_FUN on replicates
  grouped <- parallel_applier(bin_tables, function(condition) {
    message("=== Aggregating bin tables for ", paste(names(condition), collapse = ", "))
    groupMatrices(condition, aggregate_FUN, normByLibSize = normByLibSize)
    }, cores = cores)

  gc() # garbage collection to remove bin tables
  return(grouped)
}

parallel_applier <- function(X, FUN, cores = 1, preschedule = TRUE) {
  # in RStudio, open file descriptors surpass the limit, since each child process
  # also clones RStudio's utilities; instead abandon parallelism
  if (Sys.getenv("RSTUDIO") == "1") {
    message("Detected call in RStudio, reverting to sequential execution.")
    cores <- 1
  }
  result <- parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = preschedule)
  errors <- Filter(function(x) inherits(x, "try-error"), result)
  if (length(errors) > 0) {
    stop("Parallel execution failed in ", length(errors), " worker(s): ",
         paste(vapply(errors, conditionMessage, character(1)), collapse = "; "))
  }
  result
}

# instead of modifyList() which ignores parameters with NULL values
modifyArgs <- function(original, overwritingArgs) {
  if (length(overwritingArgs) == 0) return(original)
  for (name in names(overwritingArgs)) {
    val <- overwritingArgs[[name]]
    # recurse when both are lists (and the new value is a list)
    if (is.list(original[[name]]) && is.list(val)) {
      original[[name]] <- modifyArgs(original[[name]], val)
    } else {
      # use single-bracket assignment with a list to preserve NULL as a value
      original[name] <- list(val)
    }
  }
  original
}

# Find valid ticks for a given number of bins and bp length
# Valid ticks are those where:
# 1. (ticks - 1) divides num_bins evenly
# 2. bp_length / ((num_bins / (ticks - 1)) * bin_length) is an integer
findValidTicks <- function(num_bins, bin_length, bp_length) {
  valid_ticks <- c()
  for (i in 1:num_bins) {
    if (num_bins %% i == 0) {
      # i is a valid divisor of num_bins, so ticks = i + 1
      ticks <- i + 1
      # Check if this also divides bp_length evenly
      tick_distance_bp <- (num_bins / i) * bin_length
      if (bp_length %% tick_distance_bp == 0) {
        valid_ticks <- c(valid_ticks, ticks)
      }
    }
  }
  valid_ticks
}

# Get default ticks or adjust user-provided ticks to valid ones
getValidTicks <- function(num_bins, bin_length, bp_length, user_ticks = NULL, param_name = "start_ticks") {
  valid_ticks <- findValidTicks(num_bins, bin_length, bp_length)

  if (length(valid_ticks) == 0) {
    stop("No valid tick values found for ", param_name, ". ",
         "Cannot divide bins (", num_bins, ") and bp_length (", bp_length, ") with bin_length (", bin_length, ") evenly.")
  }

  # If no user ticks provided, return a suitable default
  if (is.null(user_ticks)) {
    # Return the middle divisor for a balanced division
    return(valid_ticks[ceiling(length(valid_ticks) / 2)])
  }

  # Check if user ticks is valid
  if (user_ticks %in% valid_ticks) {
    return(user_ticks)
  }

  # Find the closest valid ticks
  closest_idx <- which.min(abs(valid_ticks - user_ticks))
  closest_ticks <- valid_ticks[closest_idx]

  warning("User-specified ", param_name, " (", user_ticks, ") is not valid for the given configuration. ",
          "Using closest valid value: ", closest_ticks, ". ",
          "Valid options are: ", paste(valid_ticks, collapse = ", "))

  return(closest_ticks)
}

# generate labels for the x axis of metagene plots
metagene_axis_labels <- function(config, region_start_label, region_end_label, start_ticks, end_ticks, 
                                 upstream_bp, downstream_bp, fixedLabelsStart = NULL, fixedLabelsEnd = NULL) {
  geneBodyBins <- config$bin_genome$bins
  if(is.null(geneBodyBins)) stop("[metagene_axis_label] Config has no bins value stored. ")
  if(geneBodyBins == 1) message("[metagene_axis_label] Only one gene body bin detected. region_start_label will be used for its tick label.")
  bodyMiddle <- switch(as.character(geneBodyBins), 
                       "1" = region_start_label, 
                       "2" = 50, 
                       "3" = c(33, 66), 
                       "4" = c(25, 50, 75), c(20, 40, 60, 80))
  # parse fixed bins from config
  fixedBinNumberUpstream <- 0 # # fixed bins (passed directly to plotGroup)
  fixedBinNumberDownstream <- 0
  fixedBinLengthUpstream <- 0
  fixedBinLengthDownstream <- 0
  upstreamLength <- 0
  downstreamLength <- 0
  # generate upstream labels
  if(length(config$bin_genome$fixedBinSizeUpstream) > 0) {
    fixedBinsUpstream <- strsplit(as.character(config$bin_genome$fixedBinSizeUpstream), ":")
    fixedBinLengthUpstream <- as.integer(fixedBinsUpstream[[1]][1])
    fixedBinNumberUpstream <- as.integer(fixedBinsUpstream[[1]][2])
    upstreamLength <- fixedBinLengthUpstream * fixedBinNumberUpstream
    
    start_ticks <- getValidTicks(fixedBinNumberUpstream, fixedBinLengthUpstream, 
                                 ifelse(is.null(upstream_bp), fixedBinNumberUpstream * fixedBinLengthUpstream, upstream_bp), 
                                 start_ticks, "start_ticks")
  }
  # generate downstream labels
  if(length(config$bin_genome$fixedBinSizeDownstream) > 0) {
    fixedBinsDownstream <- strsplit(as.character(config$bin_genome$fixedBinSizeDownstream), ":")
    fixedBinLengthDownstream <- as.integer(fixedBinsDownstream[[1]][1])
    fixedBinNumberDownstream <- as.integer(fixedBinsDownstream[[1]][2])
    downstreamLength <- fixedBinLengthDownstream * fixedBinNumberDownstream
    
    end_ticks <- getValidTicks(fixedBinNumberDownstream, fixedBinLengthDownstream, 
                                 ifelse(is.null(downstream_bp), fixedBinNumberDownstream * fixedBinLengthDownstream, downstream_bp), 
                                 end_ticks, "end_ticks")
  }
  firstBodyLabel <- "0%"
  endBodyLabel <- "100%"
  
  # validate up and downstream_bp (part of fixed regions where TSS/TTS labels are placed)
  if(fixedBinNumberUpstream > 0 && !is.null(upstream_bp) && upstream_bp > upstreamLength) 
    stop("upstream_bp must be <= fixed upstream bins * size from binning")
  if(fixedBinNumberDownstream > 0 && !is.null(downstream_bp) && downstream_bp > downstreamLength) 
    stop("downstream_bp must be <= fixed downstream bins * size from binning")
  
  # autogenerate fixed up/sownstream labels if not set
  # upstream labels
  if (fixedBinNumberUpstream > 0 && is.null(fixedLabelsStart)) {
    # if upstream_bp not given use info from fixedUpstreamBins
    effective_upstream_bp <- if (!is.null(upstream_bp)) upstream_bp else upstreamLength
    if (effective_upstream_bp < upstreamLength) {
      # calc tick dist
      startTickDistanceBins <- fixedBinNumberUpstream / (start_ticks - 1)
      startTickDistanceBp <- startTickDistanceBins * fixedBinLengthUpstream
      startTicksBeforeRegion <- as.integer(effective_upstream_bp / startTickDistanceBp)
      startTicksInRegion <- start_ticks - startTicksBeforeRegion - 1
      
      fixedLabelsStart <- c(
        seq(-effective_upstream_bp, -startTickDistanceBp, length.out = startTicksBeforeRegion),
        region_start_label,
        seq(startTickDistanceBp, upstreamLength - effective_upstream_bp, length.out = startTicksInRegion)
      )
    } else { # not extend into gene body
      firstBodyLabel <- ""
      upstream_kb <- effective_upstream_bp / 1000
      up_by <- upstream_kb / (start_ticks - 1)
      fixedLabelsStart <- c(
        paste0(seq(-upstream_kb, -up_by, by = up_by), "kb"),
        region_start_label)
    }
  }
  # downstream labels
  if (fixedBinNumberDownstream > 0 && is.null(fixedLabelsEnd)) {
    # fall back to full binned downstream length when downstream_bp not supplied
    effective_downstream_bp <- if (!is.null(downstream_bp)) downstream_bp else downstreamLength
    if (effective_downstream_bp < downstreamLength) {
      endTickDistanceBins <- fixedBinNumberDownstream / (end_ticks - 1)
      endTickDistanceBp <- endTickDistanceBins * fixedBinLengthDownstream
      endTicksAfterRegion <- as.integer(effective_downstream_bp / endTickDistanceBp)
      endTicksInRegion <- end_ticks - endTicksAfterRegion - 1
      
      fixedLabelsEnd <- c(
        seq(- (downstreamLength - effective_downstream_bp), -endTickDistanceBp, length.out = endTicksInRegion),
        region_end_label,
        seq(endTickDistanceBp, effective_downstream_bp, length.out = endTicksAfterRegion)
      )
    } else {
      endBodyLabel <- ""
      downstream_kb <- effective_downstream_bp / 1000
      down_by <- downstream_kb / (end_ticks - 1)
      fixedLabelsEnd <- c(region_end_label,
        paste0(seq(down_by, downstream_kb, by = down_by), "kb"))
    }
  }
  
  # body labels
  if(geneBodyBins == 1) {
    bodyLabels <- "" # will be ignored but has to be set
  } else {
    bodyLabels <- c(firstBodyLabel, paste0(bodyMiddle, "%"), endBodyLabel)
  }
  
  list(labels = bodyLabels, fixedLabelsStart = fixedLabelsStart, fixedLabelsStartTotalBins = fixedBinNumberUpstream, 
       fixedLabelsEnd = fixedLabelsEnd, fixedLabelsEndTotalBins = fixedBinNumberDownstream)
}

# Get the name of a function or NULL if it has none
# for aggregateFun labels that are written to and read from JSON
fun_name <- function(f){
  if (is.character(f)) {
    if (length(f) != 1) stop("A function name must be a single string, got: ", paste(f, collapse = ", "))
    return(f)
  }
  if (methods::is(f, "genericFunction")) return(as.character(f@generic))
  if (is.primitive(f)) return(sub('^\\.Primitive\\("(.*)"\\)$', "\\1", deparse(f)))
  env <- environment(f)
  if (is.null(env) || !isNamespace(env)) return(NULL)
  pkg <- getNamespaceName(env)
  for (nm in if (pkg == "base") ls(baseenv()) else getNamespaceExports(env)) {
    if (identical(get0(nm, envir = env, inherits = FALSE), f)) {
      return(if (pkg %in% c("base", "stats")) nm else paste0(pkg, "::", nm))
    }
  }
  NULL
}

# Get function as text for the JSON file
fun_text <- function(f, arg) {
  nm <- fun_name(f)
  # function is passed as is
  if (!is.null(nm)) return(nm)
  # function is a more complex code
  code <- paste(deparse(f), collapse = "\n")
  message("[plot_metagene_from_binmatrix] <", arg, "> has no name, written to the JSON as code: ", code)
  free_vars <- codetools::findGlobals(f, merge = FALSE)$variables
  if (length(free_vars) > 0) {
    warning("[plot_metagene_from_binmatrix] <", arg, "> uses variables from your session (", paste(free_vars, collapse = ", "),
            ") whose values are not stored in the JSON. Re-plotting uses the values these variables have then, or fails if they do not exist.")
  }
  code
}

# Revert text back to function to replot from JSON (inverse of fun_text)
text_to_fun <- function(x, arg) {
  expr <- if (length(x) == 1) tryCatch(parse(text = x, keep.source = FALSE), error = function(e) NULL)
  f <- if (length(expr) == 1) tryCatch(eval(expr[[1]], envir = globalenv()), error = function(e) NULL)
  if (!is.function(f)) {
    stop("[plot_metagene_from_binmatrix] <", arg, "> is text that is neither the name of a function nor function code: ",
         paste(x, collapse = "\n"), "\nPass <", arg, "> as a function.")
  }
  message("[plot_metagene_from_binmatrix] <", arg, "> restored from text: ", x)
  f
}

# For names used in cache files - either the functions name or a hash if the fct has no name
getFuncName <- function(aggr_rep_FUN) {
  nm <- fun_name(aggr_rep_FUN)
  if(!is.null(nm)) return(gsub("::", "_", nm))
  paste0("func_", substr(digest::digest(aggr_rep_FUN), 1, 7))
}

order_heatmap_rows <- function(mat, row_order_by, cluster_cores){
  if(nrow(mat) < 2L || row_order_by == "none") return(mat)
  if(row_order_by == "mean") return(mat[order(rowMeans(mat, na.rm = TRUE), decreasing = TRUE), , drop = FALSE])
  tmp <- mat
  tmp[!is.finite(tmp)] <- 0
  mat[fastcluster::hclust(parallelDist::parDist(tmp, threads = cluster_cores), method = "ward.D2")$order, , drop = FALSE]
}

