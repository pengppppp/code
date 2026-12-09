#!/usr/bin/env Rscript
# Prepare the analysis-window inputs used by the standard-panel scripts.
# Run from the repository root after 01_parse_dedup.R and 08_enrich_covariates.R.

suppressWarnings(suppressPackageStartupMessages(library(data.table)))
source("R/00_config.R")

demo <- readRDS(file.path(DIR_01, "demo_clean.rds"))
demo[, primaryid := as.character(primaryid)]
ok <- !is.na(demo$qtr_event) &
      grepl("^[0-9]{4}Q[1-4]$", demo$qtr_event) &
      demo$qtr_event >= "2013Q1" & demo$qtr_event <= "2026Q3"
window <- unique(demo[ok, .(primaryid, qtr_event)])

saveRDS(window$primaryid, file.path(DIR_01, "valid_primaryids_vector.rds"))
saveRDS(window, file.path(DIR_01, "demo_window.rds"))

cat(sprintf("Prepared %s primary-window reports in %s\n",
            format(nrow(window), big.mark = ","), DIR_01))
