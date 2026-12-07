
#' compare metagene profiles of two conditions
#' 
#' This method quantifies per-bin differences between two conditions of an experiment (sample-vs-sample comparisons, for the effect of filtering on a single sample see \code{\link{filtering_impact}})
#' condition-level data returned by \code{\link{load_metagene_data}} is normalized by binlength (and optionally/by default by library size) so values are comparable across conditions by design
#' result magnitudes are data-dependent (compare bins within one binning run rather than across different experiments)
#' @section Choosing a method:
#' \describe{
#'   \item{\code{"difference"}}{Signed per-bin difference of the aggregated
#'     curves (\code{conditions[2] - conditions[1]}), in the units that
#'     \code{\link{plot_metagene_experiment}} draws. Use to locate where the
#'     plotted curves diverge.}
#'   \item{\code{"rmsd"}}{Per-bin root-mean-square difference across features
#'     common to both conditions, paired by feature ID. Use when both
#'     conditions cover the same features and you want the magnitude of
#'     per-feature change.}
#'   \item{\code{"wasserstein"}}{Per-bin Wasserstein (earth mover's) distance
#'     between the distributions of coverage across features. Ignores feature
#'     identity, so it also works when the feature sets differ. Units are
#'     coverage units (the average per-feature shift needed to turn one
#'     distribution into the other); values depend on normalization and
#'     replicate count.}
#'   \item{\code{"wilcoxon"}}{Per-bin paired Wilcoxon signed-rank test across
#'     common features - the same test as the p-value strips of
#'     \code{\link{plot_metagene_experiment}}. \code{value} holds the median
#'     paired difference (\code{conditions[2] - conditions[1]}) and \code{npairs} the number of
#'     non-tied pairs actually informing the test.}
#' }
#'
#' @param metagene_data Output of \code{\link{load_metagene_data}}. Provide
#'   either this or \code{run_dir}.
#' @param run_dir The run folder where binning took place. Forwarded to
#'   \code{\link{load_metagene_data}} together with \code{...}.
#' @param conditions Character vector of length 2 naming the two conditions to
#'   compare. May be omitted when the data holds exactly two conditions.
#' @param method Comparison method, see section below. Default \code{"difference"}.
#' @param normByShapeSum,normByShapeMax Logical. Normalize each feature's shape
#'   before comparing. Defaults match \code{\link{plot_metagene_experiment}}.
#' @param aggregateFun Function aggregating features per bin
#'   (\code{method = "difference"} only). Default \code{mean}.
#' @param p_adjust Multiple-testing correction for \code{method = "wilcoxon"};
#'   any method accepted by \code{\link[stats]{p.adjust}}. Default
#'   \code{"bonferroni"} (matching the plot strips); \code{"BH"} is a less
#'   conservative alternative.
#' @param ... Forwarded to \code{load_metagene_data} when \code{run_dir} is used.
#'
#' @returns A data.frame with one row per bin and a fixed schema: \code{bin},
#'   \code{cond_1}, \code{cond_2}, \code{method}, \code{value}, \code{p},
#'   \code{padj}, \code{npairs}. The last three are \code{NA} except for
#'   \code{method = "wilcoxon"}.
#' 
#' @export
compare_metagene <- function(metagene_data = NULL, run_dir = NULL, conditions = NULL, 
                             method = c("difference", "rmsd", "wasserstein", "wilcoxon"), 
                             normByShapeSum = FALSE, normByShapeMax = FALSE, 
                             aggregateFun = mean, p_adjust = "bonferroni", ...) {
  method <- match.arg(method)
  if(is.null(run_dir) && is.null(metagene_data)) stop("Provide either run_dir or metagene_data")
  if(!is.null(run_dir) && !is.null(metagene_data)) stop("Provide either run_dir or metagene_data, not both.")
  if(!is.null(run_dir)) {
    metagene_data <- load_metagene_data(run_dir = run_dir, ...)
  }
  if(is.null(conditions)) {
    if(length(metagene_data) != 2) stop("can only compare two conditions, specify them via <conditions>. Available conditions: ", paste(names(metagene_data), collapse = ", "))
    conditions <- names(metagene_data)
  }
  if(length(conditions) != 2) stop("conditions must name exactly two conditions")
  missing_conds <- setdiff(conditions, names(metagene_data))
  if(length(missing_conds)>0) stop("Conditions not in metagene data: ", paste(missing_conds, collapse = ", "), 
                                   ". Available conditions: ", paste(names(metagene_data), collapse = ", "))
  message("[compare_metagene] ", conditions[1], " vs. ", conditions[2], ", method: ", method)
  shape_1 <- getSummedShape(metagene_data[[conditions[1]]], normByShapeSum = normByShapeSum, normByShapeMax = normByShapeMax, aggregateFun = aggregateFun)
  shape_2 <- getSummedShape(metagene_data[[conditions[2]]], normByShapeSum = normByShapeSum, normByShapeMax = normByShapeMax, aggregateFun = aggregateFun)
  cov_1 <- shape_1@attributes[["cov"]]
  cov_2 <- shape_2@attributes[["cov"]]
  if(ncol(cov_1) != ncol(cov_2)) stop("bin numbers differ between conditions (", ncol(cov_1), " vs ", ncol(cov_2), ").")
  nr_bins <- ncol(cov_1)
  res <- data.frame(bin = seq_len(nr_bins), cond1 = conditions[1], cond2 = conditions[2], 
                    method = method, p = NA, padj = NA, npairs = NA)
  if(method == "difference") {
    res$value <- shape_2@attributes[["meta"]] - shape_1@attributes[["meta"]]
  } else if(method == "rmsd") {
    paired <- pair_by_rownames(cov_1, cov_2)
    res$value <- sqrt(colMeans((paired$b - paired$a)^2))
  } else if(method == "wasserstein") {
    res$value <- vapply(seq_len(nr_bins), function(i) wasserstein(cov_1[, i], cov_2[, i]), numeric(1))
  } else if(method == "wilcoxon") {
    wilcox_res <- binwise_wilcox(cov_2, cov_1, p_adjust = p_adjust)
    res$value <- wilcox_res$effect
    res$p <- wilcox_res$praw
    res$padj <- wilcox_res$padj
    res$npairs <- wilcox_res$npairs
  }
  return(res)
}


#' Quantify the impact of filtering on a metagene profile
#'
#' Diagnostic report for the before/after comparison of one sample: how
#' strongly (and where) did a processing step change the aggregated metagene
#' curve, and what did the removed features look like? For comparing two
#' different samples see \code{\link{compare_metagene}}.
#'
#' The function detects what kind of change it is looking at:
#' \describe{
#'   \item{\code{"filtering"}}{\code{after} features are a subset of
#'     \code{before} and the kept rows are unchanged. Full report, including
#'     the removed-set profile and the share of signal removed.}
#'   \item{\code{"values_changed"}}{Identical features, different values
#'     (an upstream processing change). Percent-change report only.}
#'   \item{\code{"population_changed"}}{Feature sets differ beyond a subset
#'     relation (e.g. gene-level vs transcript-level annotation). Curve-level
#'     comparison only, since changes cannot be attributed to individual rows.}
#'   \item{\code{"identical"}}{Same features and values, nothing changed. Gives a warning.}
#' }
#'
#' To compare the effect of a plotting normalization instead, call
#' \code{\link{get_metagene_profiles}} twice with different norm settings.
#'
#' @param before,after Outputs of \code{\link{load_metagene_data}} or single binMatrices 
#'  holding the same condition before and after the processing step.
#' @param condition Name of the condition to compare. May be omitted when both
#'   objects hold exactly one condition.
#' @param aggregateFun Function aggregating features per bin. Default \code{mean}.
#' @returns A list with
#'   \describe{
#'     \item{\code{summary}}{\code{comparison_type} (see above); \code{n_before}, \code{n_after}
#'       (number of features); \code{n_removed} and \code{percent_features_removed} (features of
#'       \code{before} missing from \code{after}); \code{percent_signal_removed} (their share of the
#'       total coverage of \code{before}, \code{"filtering"} only, otherwise \code{NA});
#'       \code{largest_percent_change} (signed percent change at the bin that changed most) and
#'       \code{largest_percent_change_atBin} (that bin).}
#'     \item{\code{per_bin}}{data.frame with \code{bin}, \code{curve_before}, \code{curve_after},
#'       \code{percent_changed} (\code{NA} in bins where \code{curve_before} is 0) and
#'       \code{curve_removed} (aggregated profile of the removed features, \code{"filtering"} only,
#'       otherwise \code{NA}).}
#'   }
#' @export
filtering_impact <- function(before, after, condition = NULL, aggregateFun = mean) {
  # check validity of inputs
  
  # is it a single binmatrix or a list of only one binmatrix? -> pass; else fail
  if(inherits(before, "binMatrix")) before <- list(before)
  if(inherits(after, "binMatrix")) after <- list(after)
  is_bm_list <- function(x) is.list(x) && length(x) > 0 && all(vapply(x, inherits, logical(1), what = "binMatrix"))
  if(!is_bm_list(before)) stop("<before> must be a binMatrix or a list of binMatrix objects e.g. generated by load_metagene_data()")
  if(!is_bm_list(after)) stop("<after> must be a binMatrix or a list of binMatrix objects e.g. generated by load_metagene_data()")
  
  # only one condition present or <condition> set? is the condition present in both before/after?
  if(is.null(condition)) {
    if(length(before) != 1) stop("<before> has more than one condition, either subset <before> or provide <condition>")
    if(length(after) != 1) stop("<after> has more than one condition, either subset <after> or provide <condition>")
    binmat_before <- before[[1]]
    binmat_after <- after[[1]]
  } else {
    if(!condition %in% names(before)) stop("<condition> not found in <before>. Available conditions: ", paste(names(before), collapse = ", "))
    if(!condition %in% names(after)) stop("<condition> not found in <after>. Available conditions: ", paste(names(after), collapse = ", "))
    binmat_before <- before[[condition]]
    binmat_after <- after[[condition]]
  }
  # check bin layout, normalization, duplicates
  if(ncol(binmat_before@cov) != ncol(binmat_after@cov)) stop("Matrices are not comparable, bin numbers differ!")
  norm_attributes <- c("norm.libsize", "norm.binlength", "norm.sumShape", "norm.maxShape")
  if(!identical(binmat_before@attributes[norm_attributes], binmat_after@attributes[norm_attributes])) 
    stop("Matrices are not comparable, normalization differs!")
  rows_before <- rownames(binmat_before@cov)
  rows_after <- rownames(binmat_after@cov)
  if(anyDuplicated(rows_before) || anyDuplicated(rows_after)) stop("duplicate rownames detected, comparison would be ambiguous")
  
  # which checks should be done? filtering -> full report, values_changed -> report percentage change, population_changed -> (eg gene vs transcript) curve level comparison
  common_rows <- intersect(rows_before, rows_after)
  is_unchanged <- length(common_rows) > 0 && isTRUE(all.equal(binmat_before@cov[common_rows,], binmat_after@cov[common_rows,]))
  if(setequal(rows_before, rows_after)) {
    if(is_unchanged) {
      comparison_type <- "identical"
      warning("<before> and <after> are identical, nothing changed")
    } else {
      comparison_type <- "values_changed"
    }
  } else if(all(rows_after %in% rows_before) && is_unchanged) {
    comparison_type <- "filtering"
  } else {
    comparison_type <- "population_changed"
    message("Feature sets differ (", round(100*length(common_rows)/max(1, length(rows_before)), 1), "% overlap)")
  }
  
  curve_before <- apply(binmat_before@cov, 2, aggregateFun)
  curve_after <- apply(binmat_after@cov, 2, aggregateFun)
  percent_changed <- ifelse(curve_before == 0, NA, 100*(curve_after - curve_before) / curve_before)
  
  removed <- setdiff(rows_before, rows_after)
  curve_removed <- rep(NA, length(curve_before))
  percent_signal_removed <- NA
  if(comparison_type == "filtering") {
    curve_removed <- apply(binmat_before@cov[removed, , drop = FALSE], 2, aggregateFun)
    percent_signal_removed <- 100* sum(binmat_before@cov[removed, , drop = FALSE])/(sum(binmat_before@cov))
  }
  max_change_bin <- ifelse(all(is.na(percent_changed)), NA, which.max(abs(percent_changed)))
  
  results <- list(summary = list(
    comparison_type = comparison_type, 
    n_before = length(rows_before), 
    n_after = length(rows_after), 
    n_removed = length(removed), 
    percent_features_removed = 100 * length(removed) / length(rows_before), 
    percent_signal_removed = percent_signal_removed, 
    largest_percent_change = ifelse(is.na(max_change_bin), NA, percent_changed[max_change_bin]), 
    largest_percent_change_atBin = max_change_bin
  ), 
  per_bin = data.frame(bin = seq_along(curve_before), 
                       curve_before = curve_before, 
                       curve_after = curve_after, 
                       percent_changed = percent_changed, 
                       curve_removed = curve_removed))
  return(results)
}

#' Detect outlier ids across metagene conditions
#' 
#' Flags features that have extreme coverage by three different criteria: 
#' \describe{
#'  \item{\code{influence}}{ (default) Use this to check whether peaks in the metagene profile are driven by single features. 
#'  The total coverage is split among all features at each bin. Influence of a feature is then defined as 
#'  the largest percentage of coverage the feature has in any bin. \code{threshold = 0.1} flags features that account for more than 10% 
#'  of the signal at some point of the curve, while the average feature accounts for \code{1/n} as printed in the report for reference. }
#'  \item{\code{MAD}}{Use this to check whether a feature has extreme coverage compared to average features in this set. 
#'  Reports a features maximum bin coverage and flags if it is more than \code{threshold = 3} MADs above the median. 
#'  Note: coverage maxima can be right-skewed, increase threshold after inspecting the report. }
#'  \item{\code{quantile}}{Use this to rank cut top features. 
#'  Features are ordered by their maximum bin coverage and flagged if they are above the \code{threshold = 0.99} quantile. }
#' }
#' Returns ID set \code{$keep} for passing \code{ids_to_subset} to \code{load_metagene_data()}, 
#' \code{plot_metagene_experiment()}, \code{get_metagene_profiles()} or \code{plot_metagene_from_json()}
#' to apply the filtering. 
#' 
#' @param binMat A single \code{binMatrix} or a named list of \code{binMatrix} objects as generated from \code{load_metagene_data()}. 
#'  For a list, outlier detection runs per condition and the union of IDs is flagged for removal
#' @param method \code{influence}, \code{MAD}, \code{quantile}
#' @param threshold Numeric scalar with specific meaning per method (see above). 
#'  Defaults: 0.1 for influence (allowed values ]0, 1[), 3 for MAD (allowed values > 0), 0.99 for quantile (allowed values ]0, 1[). 
#'  Pass \code{NA} for report-only mode (nothing is flagged, \code{stats} can be used to choose a threshold).
#' 
#' @returns A list with \code{keep} and \code{remove} (two character vecotrs with feature IDs, remove is the union of flagged features over conditions),
#'  \code{stats} (named list with one named numeric vector of per-feature statistics per condition), 
#'  \code{cutoffs} (named numeric vector with one value per condition), 
#'  \code{method} and \code{threshold}
#' @export
detect_outlier_features <- function(binMat, method = c("influence", "MAD", "quantile"), threshold = NULL){
  method <- match.arg(method)
  
  report_only <- FALSE
  if(is.null(threshold)) {
    threshold <- switch(method, influence = 0.1, MAD = 3, quantile = 0.99)
  } else if(length(threshold) != 1) {
    stop("<threshold> must be a single number or NA for report-only mode.")
  } else if(is.na(threshold)){
    report_only <- TRUE
  } else if(!is.numeric(threshold)) {
    stop("<threshold> must be a single number or NA for report-only mode.")
  } else if(method == "MAD"){
    if(threshold <= 0) stop("<threshold> must be positive.")
  } else if(threshold <= 0 || threshold >= 1) {
    stop("<threshold> must be in ]0, 1[")
  }
  
  if(inherits(binMat, "binMatrix")) binMat <- list(binMatrix = binMat)
  if(!is.list(binMat) || length(binMat) == 0 || !all(vapply(binMat, inherits, logical(1), what = "binMatrix")))
    stop("<binMat> must be a binMatrix or a list of binMatrix objects e.g. generated by load_metagene_data()")
  if(is.null(names(binMat))) names(binMat) <- paste0("condition_", seq_along(binMat))
  if(anyDuplicated(names(binMat)))
    stop("Condition names must be unique: ", paste(names(binMat), collapse = ", "))
  
  cutoffs <- numeric(0)
  stats_list <- list()
  removed <- character(0)
  all_ids <- character(0)
  
  #loop over binmatrices, find values
  for(cond in names(binMat)) {
    # checks
    mat <- binMat[[cond]]@cov
    if(nrow(mat) == 0) stop("BinMatrix for ", cond, " has no rows.")
    if(is.null(rownames(mat))) stop("Coverage matrix for ", cond, " has no rownames.")
    all_ids <- union(all_ids, rownames(mat))
    peak_bin <- NULL
    
    if(method == "influence"){
      if(any(!is.finite(mat))) stop("Coverage matrix for condition ", cond, " contains non-finite values.")
      col_total <- colSums(mat)
      use <- col_total > 0
      if(!any(use)) stop("All bins have 0 total coverage in condition ", cond, ".")
      fractions <- sweep(mat[, use, drop = FALSE], 2, col_total[use], "/") # what is the share of each feature in each bin
      values <- apply(fractions, 1, max)
      peak_bin <- colnames(fractions)[apply(fractions, 1, which.max)]
      cutoff <- if(report_only) NA else threshold
    } else {
      values <- apply(mat, 1, function(val) {
        val <- val[is.finite(val)]
        if(length(val) == 0) NA else max(val)
      })
      if(anyNA(values)) stop(sum(is.na(values)), " rows are NA, remove these first.")
      if(report_only) {
        cutoff <- NA
      } else if(method == "MAD") {
        median_val <- stats::median(values)
        mad_val <- stats::mad(values)
        if(mad_val <= .Machine$double.eps * max(1, abs(median_val))) # check if it is zero but with a safety net!
          stop("MAD of the per-feature maxima is zero, more than half of the features share the same value. ", 
               "Use other method or remove unexpressed features first.")
        cutoff <- median_val + threshold * mad_val
      } else {
        cutoff <- stats::quantile(values, probs = threshold, names = FALSE)
      }
    }
    
    names(values) <- rownames(mat)
    stats_list[[cond]] <- values
    cutoffs[cond] <- cutoff
    
    flagged <- if (report_only) rep(FALSE, nrow(mat)) else values > cutoff
    removed <- union(removed, names(values)[flagged])
    
    if(! report_only && sum(flagged) > 0.5 * length(flagged)) 
      warning("[detect_outlier_features] more than half of the rows for condition ", cond, " are flagged for removal.")
    
    header <- if (report_only)
      sprintf("[detect_outlier_features] %s (%s, report only): top features",
              cond, method)
    else
      sprintf("[detect_outlier_features] %s (%s, threshold = %s): %d / %d features above cutoff = %.4g",
              cond, method, threshold, sum(flagged), nrow(mat), cutoff)
    
    if(method == "influence") {
      header <- paste0(header, sprintf(" (average share 1/n = %.2g)", 1 / nrow(mat)))
    }
    
    top10 <- order(values, decreasing = TRUE)[seq_len(min(10, nrow(mat)))] # top ten or less if matrix only has a few rows
    lines <- if(method == "influence") sprintf("  - %s (share: %.1f%% at bin %s)", names(values)[top10], 100 * values[top10], peak_bin[top10]) 
      else sprintf("  - %s (max coverage: %.4g)", names(values)[top10], values[top10])
    message(paste(c(header, lines), collapse = "\n"))
  }
  kept <- setdiff(all_ids, removed)
  if(length(kept) == 0) stop("All features are flagged as outliers!")
  if(length(binMat) > 1 && !report_only) 
    message("[detect_outlier_features] union across ", length(binMat), " conditions: ", 
            length(removed), " unique ids flagged, ", length(kept), " are kept.")
  list(keep = kept, remove = removed, stats = stats_list, cutoffs = cutoffs, method = method, threshold = threshold)
}

#' cluster features by metagene profiles
#' 
#' Groups features into \code{k} clusters by the shape of their coverage profile. 
#' Each profile is scaled to a sum of 1 with \code{normBy = "sum"} per default (like \code{normByShapeSum = TRUE} for plotting) 
#'  or alternatively to the shape max or not at all (only normalization applied by \code{\link{load_metagene_data}()}).
#' For several conditions given in a list of binMatrices, profiles are scaled together across conditions. 
#' That is, features with a similar coverage distribution across conditions end up in the same cluster regardless of the extent of their coverage. 
#' With \code{normBy  = "none"}, coverage values are used as is and strongly covered features separate from weakly covered. 
#' 
#' Rows are clustered hierarchically with Ward's method on euclidean distances. 
#' 
#' All conditions must contain the same features in the same order, which should be given after one binning run. 
#' Features with zero coverage are dropped for clustering and returned with \code{$no_coverage}
#' 
#' @param binmat A single \code{binMatrix} or a named list of \code{binMatrix} objects 
#'  as generated from \code{\link{load_metagene_data}()}
#' @param k Number of clusters, a single integer >= 2
#' @param conditions Character vector naming conditions of \code{binmat} that should be used. Default NULL
#' @param normBy Normalization applied to the profile of each feature (across all conditions)
#' \describe{
#'  \item{\code{"sum"}}{default, profile sums to 1}
#'  \item{\code{"max"}}{divides the profile by its largest value}
#'  \item{\code{"none"}}{uses the coverage values (which are already normalized by binlength 
#'  (and potentially/by default by lib size) via \code{\link{load_metagene_data}()})}
#' }
#' @param cluster_cores Number of threads for calculating the distance matrix (with \code{parallelDist::parDist()}). 
#'  Default \code{1}.
#' 
#' @returns A list with \code{$clusters}: named list with ID sets, 
#' \code{$tree}: the hclust object obtained from clustering, 
#' \code{$k}: number of clusters, 
#' \code{$no_coverage}: features with zero coverage that are dropped for clustering.
#' @export
#' 
cluster_metagene <- function(binmat, k, conditions = NULL, normBy = c("sum", "max", "none"), cluster_cores = 1){
  # get params, check them
  normBy <- match.arg(normBy)
  if(!is.numeric(k) || length(k) != 1 || !is.finite(k) || k < 2 || k != round(k)) stop("<k> must be a finite number >= 2")
  if(inherits(binmat, "binMatrix")) binmat <- list(condition_1 = binmat)
  if(!is.list(binmat) || length(binmat) == 0 || !all(vapply(binmat, inherits, logical(1), what = "binMatrix"))) 
    stop("<binmat> must be a binMatrix object or a list of binMatrix objects e.g. from load_metagene_data()")
  if(is.null(names(binmat))) names(binmat) <- paste0("condition_", seq_along(binmat))
  if(anyDuplicated(names(binmat)))
    stop("Condition names must be unique: ", paste(names(binmat), collapse = ", "))
  
  if(!is.null(conditions)) {
    conditions <- unique(conditions)
    missing_conds <- setdiff(conditions, names(binmat))
    if(length(missing_conds) > 0) 
      stop("Conditions not in metagene data: ", paste(missing_conds, collapse = ", "), 
           ". Available conditions: ", paste(names(binmat), collapse = ", "))
    binmat <- binmat[conditions]
  }
  
  # check if packages are available
  if(!requireNamespace("fastcluster", quietly = TRUE))
    stop("Package 'fastcluster' required for clustering. Install via: install.packages('fastcluster')")
  if(!requireNamespace("parallelDist", quietly = TRUE))
    stop("Package 'parallelDist' required for clustering. Install via: install.packages('parallelDist')")
  
  # check that features and bins match across conditions
  ref <- binmat[[1]]@cov
  if(is.null(rownames(ref)) || anyDuplicated(rownames(ref))) 
    stop("coverage matrices need unique rownames (featureIDs).")
  for(cond in names(binmat)) {
    cur <- binmat[[cond]]@cov
    if(!identical(rownames(ref), rownames(cur)) || ncol(ref) != ncol(cur)) 
      stop("Binmatrices must have the same feature set and number of bins across conditions.")
    if(any(!is.finite(cur)) || any(cur < 0) ) stop("Binmatrices must contain positive, finite values.")
  }
  nr_bins <- ncol(ref)
  # gather conditions
  full <- do.call(cbind, lapply(binmat, function(binm) binm@cov))
  no_cov_rows <- rownames(full)[rowSums(full) == 0]
  if(length(no_cov_rows)) message("[cluster_metagene] Dropping ", length(no_cov_rows), " with zero coverage in all conditions.")
  full <- full[rowSums(full)>0, , drop = FALSE]
  if(nrow(full) < k) stop("[cluster_metagene] Less than ", k, " features left to cluster.")
  
  # normalization 
  if(normBy == "sum") full <- full / rowSums(full)
  if(normBy == "max") full <- full / apply(full, 1, max)
  
  tree <- fastcluster::hclust(parallelDist::parDist(full, method = "euclidean", threads = cluster_cores), method = "ward.D2") # faster than the heatmap thing
  tree$labels <- rownames(full)
  clusters <- stats::cutree(tree, k = k)
  cluster_list <- split(rownames(full), clusters)
  names(cluster_list) <- paste0("cluster", names(cluster_list))
  
  return(list(clusters = cluster_list, tree = tree, k = k, no_coverage = no_cov_rows))
}



################## HELPERS #####################################################

# vectors represent counts of different features in one bin;
# function quantifies the dissimilarity between count distributions,
# measuring the cost required to transform the signal intensity profile
# of one gene set into the other regardless of row number
wasserstein <- function(v1, v2) {
  if(length(v1) == 0 || length(v2) == 0) stop("cannot compute a wasserstein distance in an empty vector")
  if(anyNA(v1) || anyNA(v2)) stop("NA values were passed to wasserstein() - check the input matrices")
  
  v1 <- sort(v1)
  v2 <- sort(v2)

  n1 <- length(v1)
  n2 <- length(v2)

  # Unique values or breakpoints of both vectors
  all_vals <- sort(unique(c(v1, v2)))

  # calculate eCDF at the breakpoints
  # FindInterval returns how many elements are <= each breakpoint
  cdf1 <- findInterval(all_vals, v1) / n1
  cdf2 <- findInterval(all_vals, v2) / n2

  # calculate area between CDF curves
  diffs <- diff(all_vals)

  # Absolute difference between CDFs at each step
  heights <- abs(cdf1 - cdf2)[-length(all_vals)]

  # Sum of (width * height)
  distance <- sum(diffs * heights)

  return(distance)
}

#align two coverage matrices on common rownames
# errors on duplicates or empty intersections, warns on tiny overlap
pair_by_rownames <- function(cov_a, cov_b) {
  if(anyDuplicated(rownames(cov_a)) || anyDuplicated(rownames(cov_b))) stop("duplicate rownames detected")
  common <- intersect(rownames(cov_a), rownames(cov_b))
  if(length(common) == 0) stop("no common rownames between the two matrices, pairing needs shared features")
  if(length(common) < 10) warning("only few common features, results will be unreliable")
  list(a = cov_a[common, , drop = FALSE], b = cov_b[common, , drop = FALSE])
}

# binwise paired wilcoxon between two coverage matrices paired by rownames
# returns: praw, padj, npairs (non tied pairs) and median paired difference per bin
binwise_wilcox <- function(cov_a, cov_b, p_adjust = "bonferroni") {
  paired <- pair_by_rownames(cov_a, cov_b)
  a <- paired$a
  b <- paired$b
  nbins <- ncol(a)
  praw <- numeric(nbins)
  npairs <- integer(nbins)
  effect <- numeric(nbins)
  for(p in seq_len(nbins)) {
    d <- a[, p] - b[, p]
    npairs[p] <- sum(d != 0)
    effect[p] <- stats::median(d)
    praw[p] <- if(npairs[p] == 0) NaN else stats::wilcox.test(a[, p], b[, p], exact = FALSE, paired = TRUE)$p.val
  }
  padj <- stats::p.adjust(praw, method = p_adjust, n = nbins)
  praw[is.nan(praw)] <- 1 # like in legacy code
  padj[is.nan(padj) | is.na(padj)] <- 1
  data.frame(praw = praw, padj = padj, npairs = npairs, effect = effect)
}

