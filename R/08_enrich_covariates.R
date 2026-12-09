#!/usr/bin/env Rscript
# ============================================================
# 08_enrich_covariates.R — 补提取 DEMO 协变量 + OUTC 结局
# 目的：为 aROR 多因素回归、死亡/严重结局分析提供数据
# 输入: DATA_DIR/<quarter>/ascii/{DEMO,OUTC}*.txt（原始季度文件）
# 输出: OUT_DIR/01_clean/demo_cov.rds, outc_clean.rds, enrich_log.csv
# 设计: 逐季度流式过滤到 demo_clean 的 primaryid，峰值内存可控
# ============================================================
suppressWarnings(suppressMessages({library(data.table); library(bit64)}))
source("R/00_config.R")

DEMO_COLS <- c("primaryid","age","age_cod","gndr_cod","wt","wt_cod",
               "rept_cod","reporter_country","occr_country","occp_cod","e_sub")
OUTC_COLS <- c("primaryid","outc_cod")
OLD2NEW <- c(isr = "primaryid", case = "caseid", foll_seq = "caseversion",
             dsg_drug_seq = "drug_seq",
             # 2019Q1 以后 DEMO 使用 sex；早期文件使用 gndr_cod。
             sex = "gndr_cod")
OUTC_CODE <- c("DE","LT","HO","DS","CA","RI","OT")   # FAERS outcome codes

read_faers <- function(path, cols) {
  hdr0 <- trimws(names(fread(path, nrows = 0, sep = "$", header = TRUE, showProgress = FALSE)))
  hdr <- tolower(hdr0)
  hdr <- ifelse(hdr %in% names(OLD2NEW), OLD2NEW[hdr], hdr)
  idx <- match(cols, hdr); idx <- idx[!is.na(idx)]
  if (!length(idx)) { x <- data.table(matrix(ncol = length(cols), nrow = 0)); setnames(x, cols); return(x) }
  x <- fread(path, sep = "$", header = TRUE, select = idx, fill = TRUE, quote = "",
             na.strings = c("", "NA"), showProgress = FALSE)
  setnames(x, hdr[idx])
  x
}
find_one <- function(dir, prefix) {
  f <- sort(list.files(dir, pattern = paste0("^", prefix, ".*\\.txt$"),
                       ignore.case = TRUE, recursive = TRUE, full.names = TRUE))
  if (length(f) == 0) NA_character_ else f[1]
}
qlabel <- function(p) {
  b <- basename(p); m <- regmatches(b, regexpr("20[0-9]{2}[Qq][1-4]", b))
  if (length(m)) toupper(m) else b
}

demo <- readRDS(file.path(DIR_01, "demo_clean.rds"))
for (.col in "primaryid") if (.col %in% names(demo)) demo[, (.col) := as.character(get(.col))]
demo <- demo[grepl("^[0-9]{4}Q[1-4]$", qtr_event) & qtr_event >= START_QUARTER]
valid <- unique(demo$primaryid)
setattr(valid, "class", NULL)
cat(sprintf("[base] 主分析窗 %s 起，唯一报告 %d\n", START_QUARTER, length(valid)))
rm(demo); gc(verbose = FALSE)

qdirs <- list.dirs(DATA_DIR, recursive = FALSE, full.names = TRUE)
qdirs <- qdirs[!is.na(sapply(qdirs, function(d) find_one(d, "DEMO")))]
qdirs <- qdirs[order(sapply(qdirs, qlabel))]
# 仅主窗内季度需协变量/结局（窗外报告已不在 valid 中）
qdirs <- qdirs[sapply(qdirs, qlabel) >= START_QUARTER]

cov_list <- list(); outc_list <- list(); log_rows <- list()
pb <- 0
for (d in qdirs) {
  pb <- pb + 1
  q <- qlabel(d)
  # ---------- DEMO 协变量 ----------
  p <- find_one(d, "DEMO")
  x <- if (is.na(p)) NULL else read_faers(p, DEMO_COLS)
  if (!is.null(x) && nrow(x)) {
    x[, primaryid := as.character(primaryid)]
    for (cc in DEMO_COLS) if (!cc %in% names(x)) x[, (cc) := NA_character_]
    x <- x[primaryid %in% valid]
    if (nrow(x)) {
      # age → 岁；age_cod: YR/MO/WK/DY/DEC
      x[, age_raw := suppressWarnings(as.numeric(age))]
      x[, age_y := NA_real_]
      x[age_cod == "YR" | is.na(age_cod), age_y := age_raw]
      x[age_cod == "MO", age_y := age_raw / 12]
      x[age_cod == "WK", age_y := age_raw / 52]
      x[age_cod == "DY", age_y := age_raw / 365]
      x[age_cod == "DEC", age_y := age_raw * 10]
      x[age_y < 0 | age_y > 120, age_y := NA_real_]
      # weight → kg
      x[, wt_raw := suppressWarnings(as.numeric(wt))]
      x[, wt_kg := NA_real_]
      x[wt_cod == "KG" | is.na(wt_cod), wt_kg := wt_raw]
      x[wt_cod == "LB", wt_kg := wt_raw * 0.453592]
      x[wt_kg < 1 | wt_kg > 400, wt_kg := NA_real_]
      x[, sex := toupper(trimws(gndr_cod))]
      x[!sex %in% c("M","F"), sex := "UNK"]
      # rept_cod 是提交类型（EXP/PER/DIR），不是报告者职业。
      # 报告者职业来自 occp_cod：MD/PH/HP 为医疗专业人员。
      x[, report_src := toupper(trimws(rept_cod))]
      x[is.na(report_src) | report_src == "", report_src := "UNK"]
      x[, reporter_occ := toupper(trimws(occp_cod))]
      x[is.na(reporter_occ) | reporter_occ == "", reporter_occ := "UNK"]
      x[, src_health := as.integer(reporter_occ %in% c("MD","PH","HP"))]
      x[, country := toupper(trimws(reporter_country))]
      x[is.na(country) | country == "", country := toupper(trimws(occr_country))]
      x[, country := ifelse(is.na(country) | country == "", "UNK", country)]
      # 仅保留紧凑列
      cov_list[[length(cov_list)+1]] <- x[, .(primaryid, age_y, wt_kg, sex,
                                                report_src, reporter_occ, src_health, country)]
    }
    n_cov <- nrow(x)
  } else n_cov <- 0
  # ---------- OUTC 结局 ----------
  p2 <- find_one(d, "OUTC")
  y <- if (is.na(p2)) NULL else read_faers(p2, OUTC_COLS)
  if (!is.null(y) && nrow(y)) {
    y[, primaryid := as.character(primaryid)]
    y <- y[primaryid %in% valid]
    y[, outc_cod := toupper(trimws(outc_cod))]
    y <- y[outc_cod %in% OUTC_CODE, .(primaryid, outc_cod)]
    y <- unique(y)
    if (nrow(y)) {
      # 聚合为每位报告一个宽表（位标志），大幅压缩
      y[, z := 1L]
      w <- dcast(y, primaryid ~ outc_cod, fun.aggregate = sum, value.var = "z", fill = 0L)
      for (cc in setdiff(OUTC_CODE, names(w))) w[, (cc) := 0L]
      setnames(w, OUTC_CODE, paste0("outc_", OUTC_CODE))
      oc <- paste0("outc_", OUTC_CODE)
      w[, serious_any := as.integer(rowSums(as.matrix(w[, ..oc])) > 0)]
      outc_list[[length(outc_list)+1]] <- w[, .(primaryid, outc_DE, outc_LT, outc_HO,
                                                outc_DS, outc_CA, outc_RI, outc_OT, serious_any)]
    }
    n_outc <- nrow(y)
  } else n_outc <- 0
  log_rows[[length(log_rows)+1]] <- data.table(quarter = q, n_cov = n_cov, n_outc = n_outc)
  if (pb %% 10 == 0) cat(sprintf("[scan] %d/%d %s cov=%d outc=%d\n", pb, length(qdirs), q, n_cov, n_outc))
  rm(x, y); gc(verbose = FALSE)
}

cov <- rbindlist(cov_list, fill = TRUE, use.names = TRUE)
cov <- unique(cov, by = "primaryid")
outc <- rbindlist(outc_list, fill = TRUE, use.names = TRUE)
outc <- unique(outc, by = "primaryid")
cat(sprintf("[merge] cov=%d 报告（有年龄 %d / 有体重 %d）; outc=%d 报告（死亡 %d / 危及生命 %d / 住院 %d）\n",
            nrow(cov), sum(!is.na(cov$age_y)), sum(!is.na(cov$wt_kg)),
            nrow(outc), sum(outc$outc_DE), sum(outc$outc_LT), sum(outc$outc_HO)))

saveRDS(cov, file.path(DIR_01, "demo_cov.rds"))
saveRDS(outc, file.path(DIR_01, "outc_clean.rds"))
fwrite(rbindlist(log_rows), file.path(DIR_01, "enrich_log.csv"))
cat("[done] 08 协变量与结局补充完成\n")
