# ==============================================================================
# Project:  Mass Spectrometry-Detected Monoclonal Gammopathies and Long-Term
#           All-Cause and Cancer Mortality in U.S. Adults (NHANES 1999-2004)
# Script:   R/01_download_nhanes_data.R
# Purpose:  Create project directories and download all official CDC/NCHS
#           NHANES 1999-2004 public-use .xpt files (DEMO, SSMGMS, BMX, LAB18/L40,
#           LAB25/L25, LAB11/L11, SMQ, DIQ, MCQ, BPQ) and NCHS 2019 Linked
#           Mortality Files (.dat).
# ==============================================================================

dir.create("data/raw", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/final_v5", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/final_figures_v5", recursive = TRUE, showWarnings = FALSE)

base_url <- "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public"

files <- c(
  # Phase 1: Demographics, Mass Spectrometry Surplus Serum, and 2019 Linked Mortality
  "SSMGMS_A.xpt"       = paste0(base_url, "/1999/DataFiles/SSMGMS_A.xpt"),
  "SSMGMS_B.xpt"       = paste0(base_url, "/2001/DataFiles/SSMGMS_B.xpt"),
  "SSMGMS_C.xpt"       = paste0(base_url, "/2003/DataFiles/SSMGMS_C.xpt"),
  "DEMO.xpt"           = paste0(base_url, "/1999/DataFiles/DEMO.xpt"),
  "DEMO_B.xpt"         = paste0(base_url, "/2001/DataFiles/DEMO_B.xpt"),
  "DEMO_C.xpt"         = paste0(base_url, "/2003/DataFiles/DEMO_C.xpt"),
  "MORT_1999_2000.dat" = "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_1999_2000_MORT_2019_PUBLIC.dat",
  "MORT_2001_2002.dat" = "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_2001_2002_MORT_2019_PUBLIC.dat",
  "MORT_2003_2004.dat" = "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/NHANES_2003_2004_MORT_2019_PUBLIC.dat",

  # Phase 2: Clinical, laboratory, and questionnaire covariates (1999-2000)
  "BMX.xpt"   = paste0(base_url, "/1999/DataFiles/BMX.xpt"),
  "LAB18.xpt" = paste0(base_url, "/1999/DataFiles/LAB18.xpt"),
  "LAB25.xpt" = paste0(base_url, "/1999/DataFiles/LAB25.xpt"),
  "LAB11.xpt" = paste0(base_url, "/1999/DataFiles/LAB11.xpt"),
  "SMQ.xpt"   = paste0(base_url, "/1999/DataFiles/SMQ.xpt"),
  "DIQ.xpt"   = paste0(base_url, "/1999/DataFiles/DIQ.xpt"),
  "MCQ.xpt"   = paste0(base_url, "/1999/DataFiles/MCQ.xpt"),
  "BPQ.xpt"   = paste0(base_url, "/1999/DataFiles/BPQ.xpt"),

  # 2001-2002
  "BMX_B.xpt" = paste0(base_url, "/2001/DataFiles/BMX_B.xpt"),
  "L40_B.xpt" = paste0(base_url, "/2001/DataFiles/L40_B.xpt"),
  "L25_B.xpt" = paste0(base_url, "/2001/DataFiles/L25_B.xpt"),
  "L11_B.xpt" = paste0(base_url, "/2001/DataFiles/L11_B.xpt"),
  "SMQ_B.xpt" = paste0(base_url, "/2001/DataFiles/SMQ_B.xpt"),
  "DIQ_B.xpt" = paste0(base_url, "/2001/DataFiles/DIQ_B.xpt"),
  "MCQ_B.xpt" = paste0(base_url, "/2001/DataFiles/MCQ_B.xpt"),
  "BPQ_B.xpt" = paste0(base_url, "/2001/DataFiles/BPQ_B.xpt"),

  # 2003-2004
  "BMX_C.xpt" = paste0(base_url, "/2003/DataFiles/BMX_C.xpt"),
  "L40_C.xpt" = paste0(base_url, "/2003/DataFiles/L40_C.xpt"),
  "L25_C.xpt" = paste0(base_url, "/2003/DataFiles/L25_C.xpt"),
  "L11_C.xpt" = paste0(base_url, "/2003/DataFiles/L11_C.xpt"),
  "SMQ_C.xpt" = paste0(base_url, "/2003/DataFiles/SMQ_C.xpt"),
  "DIQ_C.xpt" = paste0(base_url, "/2003/DataFiles/DIQ_C.xpt"),
  "MCQ_C.xpt" = paste0(base_url, "/2003/DataFiles/MCQ_C.xpt"),
  "BPQ_C.xpt" = paste0(base_url, "/2003/DataFiles/BPQ_C.xpt")
)

options(timeout = 300)
for (fname in names(files)) {
  dest <- file.path("data/raw", fname)
  if (!file.exists(dest)) {
    message("Downloading: ", fname)
    download.file(files[[fname]], destfile = dest, mode = "wb", quiet = FALSE)
  } else {
    message("Already exists: ", fname)
  }
}

sizes <- file.info(file.path("data/raw", names(files)))[, "size", drop = FALSE]
print(sizes)
cat("\nTotal files OK (>0 bytes):", sum(!is.na(sizes$size) & sizes$size > 0), "of", length(files), "\n")
