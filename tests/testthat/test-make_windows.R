example_gtf <- system.file("extdata", "example.gtf", package = "metageneR")

# Helpers ---
# same as dplyr defactorize in base r
defactorize <- function(df) { df[] <- lapply(df, function(x) if (is.factor(x)) as.character(x) else x); as.data.frame(df) }

# applied on reference
read_annot <- function(file_path) {
  df <- read.delim(file_path, header = F)
  names(df) <- c("seqnames", "start", "end", "name", "score", "strand")
  return(df)
}

# sort rows by name and renumber the row names (instead of dplyr::arrange(name))
sort_by_name <- function(df) {
  df <- df[order(df$name), ]
  rownames(df) <- NULL
  df
}
# ---

test_that("minimal arguments with gtf", {
  expect_equal(make_windows(input_file=example_gtf,
                            upstream = 1000, downstream = 2000) %>% defactorize(),
               read_annot("out_ref/minimal_gtf.bed"))
  expect_equal(make_windows(input_file="data/example.bed",
                            upstream = 1000, downstream = 2000) %>%
                 defactorize() %>%
                 sort_by_name(),
               read_annot("out_ref/example_annotation_1000up_2000down.bed") %>%
                 sort_by_name())
})

test_that("filter wrt feature=\"gene\" biotype=\"lncRNA\"", {
  expect_equal(make_windows(input_file=example_gtf,
                            upstream = 1000, downstream = 2000,
                            filter = filter_gtf_by(type == "gene", gene_biotype == "lncRNA")) %>% defactorize(),
               read_annot("out_ref/example_gtf_gene_lncRNA.bed"))
})

test_that("filter wrt feature=\"gene\" biotype=\"lncRNA, processed_pseudogene\"", {
  expect_equal(make_windows(input_file=example_gtf,
                            upstream = 1000, downstream = 2000,
                            filter = filter_gtf_by(type == "gene",
                                                    gene_biotype %in% c("lncRNA", "processed_pseudogene"))) %>% defactorize(),
               read_annot("out_ref/example_gtf_gene_lncRNA_processed_pseudogene.bed"))
})

test_that("edge case with edge make_windows", {
  expect_equal(make_windows(input_file="data/example_edges.gtf",
                            upstream = 1000, downstream = 2000,
                            filter = filter_gtf_by(type == "gene", gene_biotype == "lncRNA")) %>% defactorize(),
               read_annot("out_ref/example_gtf_gene_lncRNA_edges.bed"))
})

test_that("with position=start", {
  expect_equal(make_windows(input_file=example_gtf,
                            upstream = 1000, downstream = 2000,
                            filter = filter_gtf_by(type == "gene", gene_biotype == "lncRNA"),
                            position = "start") %>% defactorize(),
               read_annot("out_ref/example_gtf_gene_lncRNA_position=start.bed"))
  expect_equal(make_windows(input_file=example_gtf,
                            upstream = 1000, downstream = 2000,
                            filter = filter_gtf_by(type == "gene", gene_biotype == "lncRNA"),
                            position = "end") %>% defactorize(),
               read_annot("out_ref/example_gtf_gene_lncRNA_position=end.bed"))
})

test_that("Writes successfully to the out file", {
  out_file <- file.path(tempdir(), "testfile.bed")
  make_windows(example_gtf, # config of first test
               upstream = 1000, downstream=2000,
               path_to_output = out_file)
  expect_equal(read_annot(out_file),
               read_annot("out_ref/minimal_gtf.bed"))
})

test_that("ID column content is correct", {
  expect_equal(make_windows("data/homo_sapiens_first_hundred.gtf",
                            upstream = 1000, downstream=2000) %>% defactorize(),
               read_annot("out_ref/homo_sapiens_first_hundread_up1000_down2000.bed"))
})

test_that("errors are informative on unknown filter attributes/variables", {
  expect_error(make_windows(example_gtf, filter = filter_gtf_by(typ == "gene")), 
               "Unknown filter variable\\(s\\): typ")
  expect_error(make_windows(example_gtf, filter = filter_gtf_by(typ == "gene")), 
               "Available columns for filtering: ")
  my_genes <- c("ENSG00000228037", "ENSG00000142611")
  expect_no_error(make_windows(example_gtf, filter = filter_gtf_by(gene_id %in% my_genes)))
})

test_that("ids_from_gtf returns the feature names make_windows writes", {
  gtf <- "data/homo_sapiens_first_hundred.gtf"
  f <- filter_gtf_by(type == "transcript")
  expect_setequal(ids_from_gtf(gtf, filter = f),
                  as.character(make_windows(gtf, filter = f)$name))
  # a type without naming rule gives a clear error, a raw column still works
  expect_error(ids_from_gtf(gtf, filter = filter_gtf_by(type == "CDS")), "No feature names")
  expect_true(length(ids_from_gtf(gtf, filter = filter_gtf_by(type == "CDS"), id_column = "gene_id")) > 0)
})
