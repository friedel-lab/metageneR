# generates example base from GSE48895 subset (Jonkers, 2014)

example_run <- file.path(tempdir(), "example_run")
unlink(example_run, recursive = TRUE)
file.copy(system.file("extdata", "example_run", package = "metageneR", mustWork = TRUE),
          tempdir(), recursive = TRUE)

example_run <- file.path(tempdir(), "example_run")
if (!dir.exists(example_run)) {
  file.copy(system.file("extdata", "example_run", package = "metageneR", mustWork = TRUE),
            tempdir(), recursive = TRUE)
}

example_cond_mapper <- data.frame(
  grep_name    = c("DMSO", "12.5minFP", "25minFP"),
  display_name = c("DMSO", "FP 12.5 min", "FP 25 min"),
  color        = c("grey30", "orange", "red3"),
  stringsAsFactors = FALSE
)
