suppressWarnings(suppressPackageStartupMessages({library(data.table); library(bit64)}))
OUT <- "output/40_all_adc_panel"
drug <- fread(file.path(OUT, "all_adc_suspect_reports.csv"), colClasses = "character")
reac <- fread(file.path(OUT, "all_adc_renal_events.csv"), colClasses = "character")
uni <- fread(file.path(OUT, "adc_universe.csv"))
N <- 6171110
# Reports containing at least one ADC
adc_ids <- unique(drug$primaryid)
# For each drug, background = reports containing another ADC but not this drug
res <- list()
for (k in uni$dkey) {
  ids_k <- unique(drug[drug_key == k, primaryid])
  other_ids <- setdiff(adc_ids, ids_k)
  ev <- reac[primaryid %in% other_ids, .(pt_key, primaryid)]
  pt_n <- ev[, .(c = uniqueN(primaryid)), by = pt_key]
  a <- reac[primaryid %in% ids_k, .(a = uniqueN(primaryid)), by = pt_key]
  b <- length(ids_k)
  grid <- CJ(pt_key = unique(reac$pt_key))
  grid <- merge(grid, a, by = "pt_key", all.x = TRUE); grid[is.na(a), a := 0L]
  grid <- merge(grid, pt_n, by = "pt_key", all.x = TRUE); grid[is.na(c), c := 0L]
  grid[, `:=`(drug_key = k, b = b, d = length(other_ids) - c)]
  grid[, ror := (a + 0.5)*(d + 0.5)/((b - a + 0.5)*(c + 0.5))]
  grid[, se := sqrt(1/(a+0.5)+1/(b-a+0.5)+1/(c+0.5)+1/(d+0.5))]
  grid[, ror_lci := exp(log(ror)-1.96*se)]
  grid[, ror_uci := exp(log(ror)+1.96*se)]
  res[[k]] <- grid
}
out <- rbindlist(res)
fwrite(out, file.path(OUT, "all_adc_pt_signals_other_adc.csv"))
cat("Done", nrow(out), "\n")
