# Build the package data snapshots and CSV exports from causaldata::nhefs.
# Run from the repository root:
#   Rscript data-raw/export_nhefs.R

e <- new.env(parent = emptyenv())
utils::data("nhefs", package = "causaldata", envir = e)
utils::data("nhefs_codebook", package = "causaldata", envir = e)
nhefs <- as.data.frame(e$nhefs)
nhefs_codebook <- as.data.frame(e$nhefs_codebook)

# causaldata stores sex/race/education/exercise/active as factors with numeric
# level labels ("0", "1", ...). Store integer codes so the bundled snapshot is
# clean numeric 0/1 and 1-5 codes, matching the codebook and analysis scripts.
code_vars <- c("sex", "race", "education", "exercise", "active")
for (v in code_vars) {
  if (is.factor(nhefs[[v]])) {
    nhefs[[v]] <- as.numeric(as.character(nhefs[[v]]))
  }
}

dir.create("inst/extdata", recursive = TRUE, showWarnings = FALSE)
dir.create("data", recursive = TRUE, showWarnings = FALSE)

utils::write.csv(nhefs, "inst/extdata/nhefs.csv", row.names = FALSE, na = "")
utils::write.csv(nhefs_codebook, "inst/extdata/nhefs_codebook.csv",
                 row.names = FALSE, na = "")

save(nhefs, file = "data/nhefs.rda", compress = "xz", version = 2)
save(nhefs_codebook, file = "data/nhefs_codebook.rda", compress = "xz", version = 2)

cat("Wrote inst/extdata/nhefs.csv, inst/extdata/nhefs_codebook.csv,",
    "data/nhefs.rda and data/nhefs_codebook.rda\n")