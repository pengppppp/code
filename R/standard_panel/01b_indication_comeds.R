suppressWarnings(suppressPackageStartupMessages({library(data.table); library(bit64)}))
OUT <- "output/40_all_adc_panel"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
drug <- fread(file.path(OUT, "all_adc_suspect_reports.csv"), colClasses = "character")
sids <- unique(drug$primaryid)
qdirs <- list.files("data/raw", pattern = "^faers_ascii_", full.names = TRUE)
qdirs <- qdirs[dir.exists(qdirs) & basename(qdirs) >= "faers_ascii_2013q1"]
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
map_indi <- function(x) {
  x <- norm_txt(x)
  out <- rep("other", length(x))
  rules <- list(
    breast = "breast|mammary",
    urothelial = "urothelial|bladder",
    cervical = "cervical|cervix",
    ovarian = "ovarian|ovary|fallopian|primary peritoneal",
    lung = "lung|pulmonary|non-small cell|nsclc",
    lymphoma = "lymphoma|hodgkin|diffuse large b|b-cell|t-cell",
    myeloma = "myeloma|plasma cell",
    leukemia = "leukaemia|leukemia|aml|all|acute myeloid|acute lymph",
    bpdcn = "blastic plasmacytoid|dendritic cell neoplasm"
  )
  for (k in names(rules)) out[grepl(rules[[k]], x)] <- k
  out[x == "" | is.na(x)] <- "unknown"
  out
}
cat("[1/2] Extracting indication for all candidate ADC reports\n")
indi_hits <- list()
for (j in seq_along(qdirs)) {
  p <- find_one(qdirs[j], "INDI")
  if (is.na(p)) next
  x <- read_faers(p, c("primaryid","indi_pt"))
  x[, primaryid := as.character(primaryid)]
  x <- x[primaryid %in% sids]
  if (!nrow(x)) next
  x <- x[, .(primaryid, indi_raw = indi_pt)]
  x[, indi_group := map_indi(indi_raw)]
  indi_hits[[j]] <- x
}
indi <- unique(rbindlist(indi_hits, use.names = TRUE), by = "primaryid")
fwrite(indi, file.path(OUT, "all_adc_indication.csv"))

cat("[2/2] Extracting co-medication flags from all drug roles\n")
flags <- list(
  ici = "pembrolizumab|nivolumab|ipilimumab|atezolizumab|durvalumab|avelumab|cemiplimab|tremelimumab",
  platinum = "cisplatin|carboplatin|oxaliplatin",
  gemcitabine = "gemcitabine",
  corticosteroid = "dexamethasone|prednisone|prednisolone|methylprednisolone|hydrocortisone|budesonide",
  diabetes = "insulin|metformin|glipizide|gliclazide|sitagliptin|empagliflozin|dapagliflozin|semaglutide|liraglutide",
  nephrotoxic = "vancomycin|gentamicin|tobramycin|amikacin|amphotericin|tenofovir|acyclovir|ciclosporin|tacrolimus|methotrexate",
  volume_loss = "loperamide|ondansetron|polyethylene glycol|bisacodyl|senna|magnesium citrate"
)
med_hits <- list()
for (j in seq_along(qdirs)) {
  p <- find_one(qdirs[j], "DRUG")
  if (is.na(p)) next
  x <- read_faers(p, c("primaryid","drugname","prod_ai"))
  for (cc in c("drugname","prod_ai")) if (!cc %in% names(x)) x[, (cc) := NA_character_]
  x[, primaryid := as.character(primaryid)]
  x <- x[primaryid %in% sids]
  if (!nrow(x)) next
  hay <- paste(norm_txt(x$drugname), norm_txt(x$prod_ai), sep = " ")
  for (k in names(flags)) x[, (k) := as.integer(grepl(flags[[k]], hay))]
  x <- x[, .(primaryid, ici, platinum, gemcitabine, corticosteroid, diabetes, nephrotoxic, volume_loss)]
  x <- x[, lapply(.SD, max), by = primaryid]
  med_hits[[j]] <- x
}
med <- rbindlist(med_hits, use.names = TRUE)
med <- med[, lapply(.SD, max), by = primaryid]
fwrite(med, file.path(OUT, "all_adc_comeds.csv"))
cat("Done. indication reports", nrow(indi), "co-med reports", nrow(med), "\n")
