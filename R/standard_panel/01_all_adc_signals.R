suppressWarnings(suppressPackageStartupMessages({library(data.table); library(bit64)}))
source("R/00_config.R")

OUT <- "output/40_all_adc_panel"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
VALID <- readRDS("output/01_clean/valid_primaryids_vector.rds")
VALID <- as.character(VALID)

ALL_DRUGS <- data.table(
  dkey = c("GO","BV","TDM1","IO","POLA","EV","TDXD","SG","BEL","LONC","TV","MIRV","DATODXD","TELI","PIV"),
  generic = c("gemtuzumab ozogamicin","brentuximab vedotin","trastuzumab emtansine","inotuzumab ozogamicin","polatuzumab vedotin","enfortumab vedotin","trastuzumab deruxtecan","sacituzumab govitecan","belantamab mafodotin","loncastuximab tesirine","tisotumab vedotin","mirvetuximab soravtansine","datopotamab deruxtecan","telisotuzumab vedotin","pivekimab sunirine"),
  brand = c("mylotarg","adcetris","kadcyla","besponsa","polivy","padcev","enhertu","trodelvy","blenrep","zynlonta","tivdak","elahere","datroway","emrelis","decnupaz"),
  payload = c("calicheamicin","MMAE","DM1","calicheamicin","MMAE","MMAE","DXd","SN-38","MMAF","PBD","MMAE","DM4","DXd","MMAE","IGN"),
  payload_class = c("calicheamicin","MMAE","DM1","calicheamicin","MMAE","MMAE","topoI","topoI","MMAF","PBD","MMAE","DM4","topoI","MMAE","IGN"),
  target = c("CD33","TNFRSF8","ERBB2","CD22","CD79B","NECTIN4","ERBB2","TACSTD2","BCMA","CD19","F3","FOLR1","TROP2","MET","CD123"),
  indication = c("AML","lymphoma","breast","ALL","lymphoma","urothelial","breast/NSCLC","breast/urothelial","myeloma","lymphoma","cervical","ovarian","breast/NSCLC","NSCLC","BPDCN"),
  approval = c("2017-09","2011-08","2013-02","2017-08","2019-06","2019-12","2019-12","2020-04","2025-10","2021-04","2021-09","2022-11","2025-01","2025-05","2026-05")
)
ALL_DRUGS[, pattern := paste0("\\b(", generic, "|", brand, ")\\b")]

qdirs <- list.dirs("data/raw", recursive = FALSE, full.names = TRUE)
qdirs <- qdirs[grepl("faers_ascii_", basename(qdirs), ignore.case = TRUE)]
qdirs <- qdirs[basename(qdirs) >= "faers_ascii_2013q1"]

find_one <- function(d, stem) {
  p <- list.files(d, pattern = paste0("^", stem, ".*\\.txt$"), full.names = TRUE, ignore.case = TRUE)
  if (length(p)) return(p[1])
  a <- file.path(d, "ASCII")
  if (dir.exists(a)) {
    p <- list.files(a, pattern = paste0("^", stem, ".*\\.txt$"), full.names = TRUE, ignore.case = TRUE)
    if (length(p)) return(p[1])
  }
  NA_character_
}

norm_txt <- function(x) tolower(trimws(gsub("\\s+", " ", as.character(x))))
OLD2NEW <- c(isr = "primaryid", case = "caseid", foll_seq = "caseversion", dsg_drug_seq = "drug_seq")
read_faers <- function(path, cols) {
  hdr_line <- readLines(path, n = 1L, warn = FALSE)
  hdr <- tolower(trimws(strsplit(hdr_line, "$", fixed = TRUE)[[1]]))
  hdr <- ifelse(hdr %in% names(OLD2NEW), OLD2NEW[hdr], hdr)
  idx <- match(cols, hdr)
  idx <- idx[!is.na(idx)]
  read_data <- function(fill) fread(path, sep = "$", header = FALSE, skip = 1L, select = idx, fill = fill, quote = "", na.strings = c("", "NA"), showProgress = FALSE)
  truncated <- FALSE
  x <- withCallingHandlers(read_data(fill = TRUE), warning = function(w) {
    if (grepl("Stopped early", conditionMessage(w), fixed = TRUE)) { truncated <<- TRUE; invokeRestart("muffleWarning") }
  })
  if (truncated) x <- read_data(fill = Inf)
  setnames(x, hdr[idx])
  x
}

cat("[1/3] Extracting suspect-role reports for 15 ADCs\n")
drug_hits <- list()
for (j in seq_along(qdirs)) {
  d <- qdirs[j]
  p <- find_one(d, "DRUG")
  if (is.na(p)) next
  x <- read_faers(p, c("primaryid","role_cod","drugname","prod_ai"))
  for (cc in c("role_cod","drugname","prod_ai")) if (!cc %in% names(x)) x[, (cc) := NA_character_]
  x[, primaryid := as.character(primaryid)]
  x <- x[primaryid %in% VALID & role_cod %in% ROLE_SET]
  if (!nrow(x)) next
  hay <- paste(norm_txt(x$drugname), norm_txt(x$prod_ai))
  x <- x[grepl("vedotin|govitecan|deruxtecan|emtansine|soravtansine|ozogamicin|tesirine|sunirine|mylotarg|besponsa|polivy|padcev|enhertu|trodelvy|blenrep|zynlonta|tivdak|elahere|datroway|emrelis|decnupaz|adcetris|kadcyla", hay)]
  if (!nrow(x)) next
  x[, drug_key := NA_character_]
  nm <- norm_txt(x$drugname); ai <- norm_txt(x$prod_ai)
  for (i in seq_len(nrow(ALL_DRUGS))) {
    w <- is.na(x$drug_key) & (grepl(ALL_DRUGS$pattern[i], nm, ignore.case = TRUE) | grepl(ALL_DRUGS$pattern[i], ai, ignore.case = TRUE))
    x$drug_key[w] <- ALL_DRUGS$dkey[i]
  }
  x <- x[!is.na(drug_key), .(primaryid, role_cod, drugname, prod_ai, drug_key)]
  if (nrow(x)) drug_hits[[j]] <- x
  if (j %% 10 == 0) cat("  quarter", j, "of", length(qdirs), "\n")
}
drug_all <- rbindlist(drug_hits, use.names = TRUE)
drug_all <- unique(drug_all, by = c("primaryid","drug_key"))
# Prefer primary suspect if duplicate roles exist
drug_all <- drug_all[order(primaryid, drug_key, match(role_cod, c("PS","SS")))]
drug_all <- unique(drug_all, by = c("primaryid","drug_key"))
fwrite(drug_all, file.path(OUT, "all_adc_suspect_reports.csv"))

cat("[2/3] Counting renal PTs across the full primary window\n")
renal_keys <- unique(unlist(PT_AXIS))
pt_total <- integer(length(renal_keys)); names(pt_total) <- renal_keys
reac_hits <- list()
sids <- unique(drug_all$primaryid)
for (j in seq_along(qdirs)) {
  d <- qdirs[j]
  p <- find_one(d, "REAC")
  if (is.na(p)) next
  x <- read_faers(p, c("primaryid","pt"))
  x[, primaryid := as.character(primaryid)]
  x <- x[primaryid %in% VALID]
  if (!nrow(x)) next
  x[, pt_key := pt_map(norm_txt(pt))]
  ok <- !is.na(x$pt_key) & x$pt_key %in% renal_keys
  z <- x[ok, .N, by = pt_key]
  if (nrow(z)) pt_total[z$pt_key] <- pt_total[z$pt_key] + z$N
  y <- x[ok & primaryid %in% sids, .(primaryid, pt_key)]
  if (nrow(y)) reac_hits[[j]] <- y
  if (j %% 10 == 0) cat("  quarter", j, "of", length(qdirs), "\n")
}
reac_all <- unique(rbindlist(reac_hits, use.names = TRUE), by = c("primaryid","pt_key"))
fwrite(reac_all, file.path(OUT, "all_adc_renal_events.csv"))

cat("[3/3] Building drug-by-PT disproportionality table\n")
N <- length(VALID)
drug_n <- drug_all[, .(total_suspect_reports = uniqueN(primaryid)), by = drug_key]
a <- reac_all[drug_all, on = "primaryid", allow.cartesian = TRUE][!is.na(pt_key), .(a = uniqueN(primaryid)), by = .(drug_key, pt_key)]
grid <- CJ(drug_key = ALL_DRUGS$dkey, pt_key = renal_keys)
grid <- merge(grid, drug_n, by = "drug_key", all.x = TRUE)
grid <- merge(grid, a, by = c("drug_key","pt_key"), all.x = TRUE)
grid[is.na(a), a := 0L]
grid[, b := total_suspect_reports - a]
grid[, c := pt_total[pt_key] - a]
grid[, d := N - a - b - c]
grid[, ror := (a + 0.5) * (d + 0.5) / ((b + 0.5) * (c + 0.5))]
grid[, se_log_ror := sqrt(1/(a+0.5) + 1/(b+0.5) + 1/(c+0.5) + 1/(d+0.5))]
grid[, ror_lci := exp(log(ror) - 1.96 * se_log_ror)]
grid[, ror_uci := exp(log(ror) + 1.96 * se_log_ror)]
grid[, prr := ((a + 0.5)/(a + b + 1)) / ((c + 0.5)/(c + d + 1))]
grid[, chi2 := (N * (a*d - b*c)^2) / ((a+b)*(c+d)*(a+c)*(b+d))]
grid[, signal := a >= 3 & ror_lci > 1]
grid <- merge(grid, ALL_DRUGS[, .(drug_key, generic, brand, payload, payload_class, target, indication, approval)], by = "drug_key", all.x = TRUE)
fwrite(grid, file.path(OUT, "all_adc_pt_signals.csv"))

axis_map <- data.table(pt_key = names(unlist(PT_AXIS)), axis = rep(names(PT_AXIS), lengths(PT_AXIS)))
axis_counts <- merge(grid[, .(drug_key, pt_key, a, total_suspect_reports)], axis_map, by = "pt_key", all.x = TRUE)
axis_counts <- axis_counts[, .(reports = sum(a), n_pt_with_reports = sum(a > 0)), by = .(drug_key, axis)]
axis_wide <- dcast(axis_counts, drug_key ~ axis, value.var = c("reports","n_pt_with_reports"), fill = 0)
fwrite(axis_wide, file.path(OUT, "all_adc_axis_counts.csv"))
fwrite(ALL_DRUGS, file.path(OUT, "adc_universe.csv"))
cat("Done. N =", N, "suspect report-drug records =", nrow(drug_all), "\n")
print(drug_n[order(-total_suspect_reports)])
