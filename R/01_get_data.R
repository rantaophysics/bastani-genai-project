## =============================================================================
## 01_get_data.R -- download the replication data
##
## The data belong to the authors of Bastani et al. (2025) and are not
## redistributed in this repository. This script downloads final_data.csv from
## their public replication repository at a pinned commit and verifies its
## checksum, so every run of the project uses exactly the same file.
##
## Input : none (needs internet access to github.com)
## Output: data/final_data.csv
## =============================================================================

source(file.path("R", "00_setup.R"))

COMMIT <- "2f63dae1a01d51453826fe07ef5cf6678e339588"
URL    <- paste0("https://raw.githubusercontent.com/obastani/GenAICanHarmLearning/",
                 COMMIT, "/main_regressions/final_data.csv")
MD5    <- "b18821cc53bc6a82a30e23866c92a2c0"

dir.create("data", showWarnings = FALSE)
if (!file.exists(DATA_FILE)) {
  message("Downloading final_data.csv from the authors' repository ...")
  download.file(URL, DATA_FILE, mode = "wb", quiet = TRUE)
}

md5 <- unname(tools::md5sum(DATA_FILE))
if (!identical(md5, MD5)) {
  stop("Checksum mismatch for data/final_data.csv (got ", md5, "). ",
       "Delete the file and rerun, or check the pinned commit.")
}
cat("data/final_data.csv ready (md5", md5, ")\n")
