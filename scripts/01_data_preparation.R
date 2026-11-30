# ==========================================
# 01 - Dataset inventory
# USGS Spectral Library Version 7
# ==========================================

library(tidyverse)
library(here)

# Find all files in the raw data directory
files <- list.files(
  here("data/raw"),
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
  here("data/raw/"),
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

# =============================================
# 02.5 - Identify files containing individual spectra
# =============================================

headers <- map_chr(
  txt_files,
  function(file) {
    readLines(file, n = 1, warn = FALSE)
  }
)

spectrum_index <- tibble(
  file = txt_files,
  filename = basename(txt_files),
  header = headers
) %>%
  filter(str_detect(header, "Record="))

# Inspect first 20 spectra
print(
  spectrum_index %>%
    select(filename, header) %>%
    slice_head(n = 20),
  n = 20
)

# Find spectra measured using ASD instruments
asd_spectra <- spectrum_index %>%
  filter(
    str_detect(
      header,
      regex("ASDFR|ASDHR|ASDNG")
    )
  )

cat("Number of ASD spectra:", nrow(asd_spectra), "\n")

# Display ASD examples
print(
  asd_spectra %>%
    select(filename, header) %>%
    slice_head(n = 15),
  n = 15
)

# ==========================================
# 03 - Inspect metadata
# ==========================================

library(rvest)

html_files <- list.files(
  here("data/raw/"),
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

# ===================================
# 04 - Search for wavelength files
# ===================================
all_files <- list.files(
  here("data/raw"),
  recursive = TRUE,
  full.names = TRUE
)

wavelength_files <- all_files[
  str_detect(
    basename(all_files),
    regex("wavelength|wavelengths", ignore_case = TRUE)
  )
]

basename(wavelength_files)

# ===================================
# 05 - Inspect the ASD wavelength file
# ===================================

# Locate ASD wavelength file
wavelength_file <- list.files(
  here("data/raw"),
  pattern = "Wavelengths_ASD_0.35",
  recursive = TRUE,
  full.names = TRUE
)

# Check file location
wavelength_file

# Inspect first 15 lines
readLines(wavelength_file[1], n = 15)

#inspect first wavelength file

# Read wavelength values
wavelength <- scan(
  wavelength_file[1],
  what = numeric(),
  skip = 1,
  quiet = TRUE
)

# Basic checks
length(wavelength)
head(wavelength)
tail(wavelength)

range(wavelength, na.rm = TRUE)

# =================================
# 06 - Find corresponding bandpass file
# =================================
# Locate ASD bandpass file
bandpass_file <- list.files(
  here("data/raw"),
  pattern = "Bandpass.*ASDFR",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

# Inspect
basename(bandpass_file)

# Import bandpass values
bandpass <- scan(
  bandpass_file[1],
  what = numeric(),
  skip = 1,
  quiet = TRUE
)

length(bandpass)
head(bandpass)

#Validate the wavelength reference
stopifnot(
  length(wavelength) == 2151,
  all(diff(wavelength) > 0)
)

# ===================================
# 07 - Match wavelengths with the spectrum
# ===================================
sample_file <- asd_spectra$file[1]

header <- readLines(sample_file, n = 1)

reflectance <- scan(
  sample_file,
  what = numeric(),
  skip = 1,
  quiet = TRUE
)

# Replace invalid reflectance values
reflectance[reflectance <= -1e30] <- NA_real_

# Compare channel counts
length(wavelength)
length(bandpass)
length(reflectance)

#Check lengths match
stopifnot(
  length(wavelength) == length(bandpass),
  length(wavelength) == length(reflectance)
)