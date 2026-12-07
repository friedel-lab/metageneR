# metageneR 1.0.0

## Breaking changes

* The argument that names the output files is now `file_tag` on
  `plot_metagene_experiment()`, `plot_metagene_from_json()` and
  `plot_metagene_clusters()` (was `plot_prefix` on the first, `file_name` on
  the other two). `plot_prefix` still works on `plot_metagene_experiment()`
  with a deprecation warning and will be removed in a later version.
* The key in the JSON written next to each plot is now `file_tag` (was
  `filename`). JSON files written by earlier versions no longer supply the
  default for `file_tag = NULL` in `plot_metagene_from_json()`; pass
  `file_tag` explicitly for them.
* The binning output tables are now named `.coverage.tsv` and `.sum.tsv` (they always were
  tab-separated, the old names ended in `.csv`). To load a run binned with an older version,
  rename its files once:
  `f <- list.files("run_dir/out", "\\.csv$", full.names = TRUE); file.rename(f, sub("\\.csv$", ".tsv", f))`

## other
* `get_metagene_profiles(format = "wide")` keeps condition names as given (e.g. `"FP 12.5 min"`, was `"FP.12.5.min"`).
* `bin_genome()` stops before binning when a bedgraph has negative values and points to `abs_bedgraph()` (before: genomeBinner crashed without a usable message, or ran through with wrong coverage for files with mixed signs).
* `abs_bedgraph()` stops on files with both positive and negative values, on files that are not a 4-column bedgraph and on missing files; it accepts any file extension. Decimal values are no longer rounded when writing to a file.
* `plot_metagene_experiment()` has `pvThresholdsVec` as a named argument (was only reachable through `...`).
* `args_for_metagene_plot(arg)` prints only the named arguments. 
* `bin_genome()` accepts bedgraphs as `.bedgraph` or `.bg` in upper or lower case (e.g. `.bedGraph`). Before, such files gave an empty output folder without an error.
* `bin_genome()` also accepts bigwigs as `.bigwig` or `.bw` in upper or lower case (e.g. `.BigWig`).
* genomeBinner updated to 1.2. - accepts bg as input type, fixed library size calculation


# metageneR 0.9.1

* The test suite ships with the package. All test inputs come from public
  data: a slice of the Jonkers et al. 2014 GRO-seq data (GSE48895) in
  `inst/extdata/example_input/`, and the `ex1.bam` example from Rsamtools.
* Vignette rewritten around the three analysis branches visualize, compare
  and curate; the analysis sections run on the shipped example run.
* New `conversion_bg_overview()` prints which function turns which input
  format into a bedgraph.
* `bin_genome()`: a `.bedgraph.gz` file next to its decompressed twin is no
  longer listed twice; a file matching both `strand_pattern` words is an
  error, files matching neither are skipped with a warning, an empty strand
  side is an error.
* `strip_bedgraph_header()` with an output file wrote the last lines of the
  input instead of everything after the header. Fixed.
* `bw_to_bedgraph()` passed the region options in a form `bigWigToBedGraph`
  does not accept. Fixed.
* `detect_outlier_features()` printed its report only for
  `method = "influence"`; now for all methods.
* One help page per bedgraph helper function instead of a shared page.


# metageneR 0.1.0

* First public release.
