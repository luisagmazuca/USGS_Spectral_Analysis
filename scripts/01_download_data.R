# ==========================================
# 01 - Dataset inventory
# USGS Spectral Library Version 7
# ==========================================

library(tidyverse)
library(here)

# Find all files in the raw data directory
files <- list.files(
  here("data/raw/ASCIIdata_splib07a/ChapterM_Minerals"),
  recursive = TRUE,
  full.names = TRUE
)

# Create a file inventory
file_inventory <- tibble(
  file_path = files,
  file_name = basename(files),
  extension = tools::file_ext(files)
)

# Count files by extension
file_inventory %>%
  count(extension, sort = TRUE)

# Display first 20 files
head(file_inventory, 20)

# Save inventory
write_csv(
  file_inventory,
  here("results/tables/file_inventory.csv")
)


# ==========================================
# 02 - Inspect spectral files
# ==========================================

# Locate ASCII spectral files
txt_files <- list.files(
  here("data/raw/ASCIIdata_splib07a/ChapterM_Minerals"),
  pattern = "\\.txt$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

# Inspect available filenames
head(basename(txt_files), 20)

# Select the first spectral file
# (we will verify that it is a spectrum)
if (length(txt_files) > 0) {
  
  sample_file <- txt_files[1]
  
  cat("File:", sample_file, "\n")
  
  # Inspect first 15 lines
  readLines(sample_file, n = 15)
}

#This output will be used to determine the correct import method.


# ==========================================
# 03 - Inspect metadata
# ==========================================
#HTMLmetadata

library(rvest)

html_files <- list.files(
  here("data/raw/HTMLmetadata"),
  pattern = "\\.html$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

length(html_files)

# Inspect the first metadata file
if (length(html_files) > 0) {
  
  metadata_file <- html_files[1]
  
  metadata <- read_html(metadata_file)
  
  metadata_text <- html_text2(metadata)
  
  cat(substr(metadata_text, 1, 3000))
}
