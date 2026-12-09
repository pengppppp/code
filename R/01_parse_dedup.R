#!/usr/bin/env Rscript
# ============================================================
# 01_parse_dedup.R — FAERS ASCII 解析 + caseid 去重 + 早过滤
# 输入: DATA_DIR/raw/*.zip（自动解压到 DATA_DIR/<zip名>/）
#      或已解压季度目录 DATA_DIR/faers_ascii_YYYYQN/
# 输出: OUT_DIR/01_clean/{demo,drug,reac,ther,indi}_clean.rds + parse_log.csv
# 运行: Rscript 01_parse_dedup.R   （先 source 00_config.R）
# ============================================================
suppressWarnings(suppressMessages(library(data.table)))
source("R/00_config.R")

DEMO_COLS <- c("primaryid","caseid","caseversion","event_dt","init_fda_dt","fda_dt")
DRUG_COLS <- c("primaryid","drug_seq","role_cod","drugname","prod_ai","dechal","rechal")
REAC_COLS <- c("primaryid","caseid","pt")
THER_COLS <- c("primaryid","drug_seq","start_dt","end_dt")
INDI_COLS <- c("primaryid","indi_drug_seq","indi_pt")

# 列名归一化：老季度(AERS 2004-2012)大写列名 + 现代季度个别表用 dsg_drug_seq
OLD2NEW <- c(isr = "primaryid", case = "caseid", foll_seq = "caseversion",
             dsg_drug_seq = "drug_seq")

read_faers <- function(path, cols, aliases = character()) {
  # 老 AERS 文件的数据行字段数可能少于表头，fread 的 header 自动探测会把首行数据当表头。
  # 因此表头只手工读一次，数据读取显式 header=FALSE/skip=1。
  hdr_line <- readLines(path, n = 1L, warn = FALSE)
  if (length(hdr_line) != 1L || !nzchar(trimws(hdr_line))) {
    stop("FAERS 文件为空或缺少表头: ", path)
  }
  hdr0 <- trimws(strsplit(hdr_line, "$", fixed = TRUE)[[1]])
  hdr <- tolower(hdr0)
  hdr <- ifelse(hdr %in% names(OLD2NEW), OLD2NEW[hdr], hdr)
  if (length(aliases)) hdr <- ifelse(hdr %in% names(aliases), aliases[hdr], hdr)
  if (!"primaryid" %in% hdr) stop("FAERS 缺少主键 primaryid: ", path)
  idx <- match(cols, hdr)
  if (!any(!is.na(idx))) stop("FAERS 未找到任何所需列: ", paste(cols, collapse = ", "), " [", path, "]")
  idx <- idx[!is.na(idx)]
  # fill=TRUE: 个别行字段数少于表头；quote="": FAERS字段非引号包裹，
  # 但个别药名内含引号(如 "VITAMINS" (NOS))，需禁引号解析防止healing误伤。
  # 若文本内嵌$导致字段数多于表头，fread 即使 fill=TRUE 也会提前停止；
  # 仅在出现该警告时用 fill=Inf 重读，避免静默截断整个季度。
  read_data <- function(fill) {
    fread(path, sep = "$", header = FALSE, skip = 1L, select = idx,
          fill = fill, quote = "", na.strings = c("", "NA"), showProgress = FALSE)
  }
  truncated <- FALSE
  x <- withCallingHandlers(read_data(fill = TRUE), warning = function(w) {
    if (grepl("Stopped early", conditionMessage(w), fixed = TRUE)) {
      truncated <<- TRUE
      invokeRestart("muffleWarning")
    }
  })
  if (truncated) {
    warning("FAERS 行字段数多于表头，fill=TRUE 提前停止；改用 fill=Inf 重读: ", path)
    x <- read_data(fill = Inf)
  }
  setnames(x, hdr[idx])
  x
}
find_one <- function(dir, prefix) {
  # FAERS zip 内层还有 ascii/ 子目录（2004-2026各季度均如此），故递归查找
  f <- sort(list.files(dir, pattern = paste0("^", prefix, ".*\\.txt$"),
                       ignore.case = TRUE, recursive = TRUE, full.names = TRUE))
  if (length(f) == 0) NA_character_ else f[1]
}
extract_zip <- function(zip, dest) {
  dir.create(dest, showWarnings = FALSE, recursive = TRUE)
  ok <- tryCatch({ utils::unzip(zip, exdir = dest); TRUE }, error = function(e) FALSE)
  if (!ok) ok <- (system2("tar", c("-xf", shQuote(zip), "-C", shQuote(dest)),
                          stdout = NULL, stderr = NULL) == 0)
  ok
}
qlabel <- function(p) {
  b <- basename(p)
  m <- regmatches(b, regexpr("20[0-9]{2}[Qq][1-4]", b))
  if (length(m)) toupper(m) else b
}

# ---------- 1. 定位并解压 ----------
raw_dir <- file.path(DATA_DIR, "raw")
zips <- if (dir.exists(raw_dir)) list.files(raw_dir, pattern = "\\.zip$", ignore.case = TRUE,
                                            full.names = TRUE) else character(0)
for (z in zips) {
  dest <- file.path(DATA_DIR, tools::file_path_sans_ext(basename(z)))
  if (length(list.files(dest, pattern = "\\.txt$", ignore.case = TRUE, recursive = TRUE)) == 0) {
    cat("[extract]", basename(z), "\n")
    if (!extract_zip(z, dest)) warning("解压失败: ", z)
  }
}
qdirs <- list.dirs(DATA_DIR, recursive = FALSE, full.names = TRUE)
qdirs <- qdirs[!is.na(sapply(qdirs, function(d) find_one(d, "DEMO")))]
qdirs <- qdirs[order(sapply(qdirs, qlabel))]
if (length(qdirs) == 0) stop("未找到任何含 DEMO*.txt 的季度目录。请把 FAERS zip 放入 ", raw_dir)
cat(sprintf("[scan] 发现 %d 个季度: %s ... %s\n", length(qdirs), qlabel(qdirs[1]), qlabel(qdirs[length(qdirs)])))

# ---------- 2. Pass1: DEMO 流式去重（逐季度只留每caseid的最新版本行，控内存） ----------
cat("[pass1] 流式读取 DEMO ...\n")
latest_list <- list(); n_demo_raw <- 0; n_demo_valid <- 0
TABLE_NAMES <- c("demo", "reac", "drug", "ther", "indi")
qstats <- data.table(quarter = sapply(qdirs, qlabel))
for (.nm in TABLE_NAMES) {
  qstats[, paste0(.nm, "_raw") := 0L]
  qstats[, paste0(.nm, "_valid") := 0L]
}
set_qcount <- function(i, table, raw, valid) {
  set(qstats, i = i, j = match(paste0(table, "_raw"), names(qstats)), value = as.integer(raw))
  set(qstats, i = i, j = match(paste0(table, "_valid"), names(qstats)), value = as.integer(valid))
}
for (i in seq_along(qdirs)) {
  d <- qdirs[i]
  p <- find_one(d, "DEMO"); if (is.na(p)) next
  x <- read_faers(p, DEMO_COLS)
  n_raw <- nrow(x)
  valid_pid <- !is.na(x$primaryid) & nzchar(trimws(as.character(x$primaryid)))
  x <- x[valid_pid]
  for (cc in c("caseid","caseversion","event_dt","init_fda_dt","fda_dt"))
    if (!cc %in% names(x)) x[, (cc) := NA_character_]
  n_demo_raw <- n_demo_raw + n_raw; n_demo_valid <- n_demo_valid + nrow(x)
  set_qcount(i, "demo", n_raw, nrow(x))
  # 老季度(2004-2012)无 caseid/caseversion: 用 primaryid/1 兜底，防NA被当成单一分组
  x[is.na(caseid) | caseid == "", caseid := as.character(primaryid)]
  x[is.na(caseversion), caseversion := 1]
  x[, ver := suppressWarnings(as.integer(caseversion))]
  x[, fda_n := suppressWarnings(as.integer(fda_dt))]
  setorder(x, caseid, ver, fda_n, primaryid)
  latest_list[[length(latest_list) + 1]] <- x[, .SD[.N], by = caseid]
  rm(x); gc(verbose = FALSE)
}
demo <- rbindlist(latest_list, fill = TRUE, use.names = TRUE)
rm(latest_list); gc(verbose = FALSE)
setorder(demo, caseid, -ver, -fda_n, -primaryid)
demo_clean <- demo[, .SD[1], by = caseid]      # 每个 caseid 全局保留最新版本
rm(demo); gc(verbose = FALSE)
demo_clean[, event_dt_d := parse_date8(event_dt)]
# 旧 AERS 档案截至 2012Q3；其中少量事件日期超出旧档案末期，按缺失处理，
# 避免其误入主分析窗；现代季度记录保持原解析口径。
demo_clean[is.na(init_fda_dt) & event_dt_d > as.Date("2012-12-31"), event_dt_d := as.Date(NA)]
demo_clean[, init_dt_d  := parse_date8(init_fda_dt)]
demo_clean[, qtr_event := faers_quarter(event_dt_d)]
demo_clean[, qtr_recv  := faers_quarter(init_dt_d)]
valid_ids <- demo_clean$primaryid
cat(sprintf("[dedup] DEMO 原始 %d 行，主键有效 %d 行 → %d 个唯一报告（caseid 去重，保留最新 caseversion）\n",
            n_demo_raw, n_demo_valid, length(valid_ids)))

# ---------- 3. Pass2: 其余四表 + 早过滤 ----------
cat("[pass2] 读取 REAC/DRUG/THER/INDI（仅保留目标 PT / 目标药）...\n")

reac_sel <- rbindlist(lapply(seq_along(qdirs), function(i) {
  d <- qdirs[i]
  p <- find_one(d, "REAC"); if (is.na(p)) return(NULL)
  x <- read_faers(p, REAC_COLS)
  n_raw <- nrow(x)
  x <- x[primaryid %in% valid_ids]
  set_qcount(i, "reac", n_raw, nrow(x))
  x[, pt_norm := norm_txt(pt)]
  x[, pt_key := pt_map(pt_norm)]
  # PT写法稳定性诊断: 像肾但没映射上的PT串(跨季度新写法/异体字)
  x[, renalish := grepl("renal|nephr|kidney|creatinine|tubul|phosphat|kalaem|kalem|bicarbon|glucos|ketoacid|dehydra|hypovol", pt_norm)]
  bad <- x[renalish & is.na(pt_key), .N, by = pt_norm]
  if (nrow(bad)) { bad[, src_q := qlabel(d)]; assign("unmapped_log", rbindlist(list(get0("unmapped_log", envir = .GlobalEnv), bad)), envir = .GlobalEnv) }
  x[!is.na(pt_key), .(primaryid, pt_key, pt)]
}), fill = TRUE, use.names =TRUE)

drug_sel <- rbindlist(lapply(seq_along(qdirs), function(i) {
  d <- qdirs[i]
  p <- find_one(d, "DRUG"); if (is.na(p)) return(NULL)
  x <- read_faers(p, DRUG_COLS)
  n_raw <- nrow(x)
  for (cc in c("role_cod","drugname","prod_ai")) if (!cc %in% names(x)) x[, (cc) := NA_character_]
  x <- x[primaryid %in% valid_ids]
  set_qcount(i, "drug", n_raw, nrow(x))
  # 快速预过滤：先单次正则砍掉99%无关行，再走逐药精确正则（真实数据DRUG约数千万行，省一个数量级）
  # 注意：若以后新增药物，必须把它的名字特征词加进这个正则
  hay <- paste(norm_txt(x$drugname), norm_txt(x$prod_ai))
  x <- x[grepl("vedotin|govitecan|deruxtecan|emtansine|soravtansine|padcev|tivdak|adcetris|trodelvy|kadcyla|enhertu|datroway|elahere|polatuzumab|polivy", hay)]
  # 主分析外药物(AUX)先行提取，与主 panel 物理隔离，保证主分析定义不变
  x[, aux_key := NA_character_]
  for (i in seq_len(nrow(AUX_DICT))) {
    w <- is.na(x$aux_key) & (grepl(AUX_DICT$pattern[i], norm_txt(x$drugname), ignore.case = TRUE) |
                             grepl(AUX_DICT$pattern[i], norm_txt(x$prod_ai),  ignore.case = TRUE))
    x$aux_key[w] <- AUX_DICT$dkey[i]
  }
  aux_hit <- x[!is.na(aux_key)]
  if (nrow(aux_hit)) {
    assign("aux_sel_log", rbindlist(list(get0("aux_sel_log", envir = .GlobalEnv),
           aux_hit[, .(primaryid, drug_seq, role_cod, drugname, prod_ai, aux_key)])),
           envir = .GlobalEnv)
  }
  x <- x[is.na(aux_key)]
  x[, drug_key := drug_map(drugname, prod_ai)]
  # 近失行(名字含目标药特征但未匹配) -> 假阴性审计素材
  nm <- x[is.na(drug_key), .(primaryid, drug_seq, role_cod, drugname, prod_ai)]
  if (nrow(nm)) {
    assign("nearmiss_log", rbindlist(list(get0("nearmiss_log", envir = .GlobalEnv), nm)),
           envir = .GlobalEnv)
  }
  x[!is.na(drug_key), .(primaryid, drug_seq, role_cod, drugname, prod_ai, drug_key)]
}), fill = TRUE, use.names = TRUE)
drug_sel <- unique(drug_sel, by = c("primaryid", "drug_seq", "drug_key"))

# AUX 药（polatuzumab）：单独落盘，供敏感性分析与匹配审计使用，不进主 drug_clean
aux_sel <- if (exists("aux_sel_log", envir = .GlobalEnv)) {
  a <- unique(get("aux_sel_log", envir = .GlobalEnv), by = c("primaryid", "drug_seq", "aux_key"))
  setnames(a, "aux_key", "drug_key")
  a[, main_panel := FALSE]
  drug_sel[, main_panel := TRUE]
  a
} else NULL

dids <- unique(c(drug_sel$primaryid, if (!is.null(aux_sel)) aux_sel$primaryid))
ther_sel <- rbindlist(lapply(seq_along(qdirs), function(i) {
  d <- qdirs[i]
  p <- find_one(d, "THER"); if (is.na(p)) return(NULL)
  x <- read_faers(p, THER_COLS)
  n_raw <- nrow(x)
  x <- x[primaryid %in% dids]
  set_qcount(i, "ther", n_raw, nrow(x))
  x
}), fill = TRUE, use.names = TRUE)
if (nrow(ther_sel) > 0) {
  ther_sel[, start_dt_d := parse_date8(start_dt)]
  ther_sel[, end_dt_d   := parse_date8(end_dt)]
}

indi_sel <- rbindlist(lapply(seq_along(qdirs), function(i) {
  d <- qdirs[i]
  p <- find_one(d, "INDI"); if (is.na(p)) return(NULL)
  x <- read_faers(p, INDI_COLS, aliases = c(drug_seq = "indi_drug_seq"))
  n_raw <- nrow(x)
  # 适应症分层需要主窗内全部报告作分母，不能只保留目标药报告。
  x <- x[primaryid %in% valid_ids]
  set_qcount(i, "indi", n_raw, nrow(x))
  x
}), fill = TRUE, use.names = TRUE)

# ---------- 4. 落盘 ----------
if (exists("nearmiss_log", envir = .GlobalEnv)) {
  nmu <- unique(get("nearmiss_log", envir = .GlobalEnv),
                by = c("primaryid", "drug_seq", "drugname", "prod_ai"))
  fwrite(nmu, file.path(DIR_01, "drug_nearmiss.csv"))
} else {
  fwrite(data.table(primaryid = integer(), drug_seq = integer(), role_cod = character(),
                    drugname = character(), prod_ai = character()),
         file.path(DIR_01, "drug_nearmiss.csv"))
}
if (exists("unmapped_log", envir = .GlobalEnv)) {
  um <- get("unmapped_log", envir = .GlobalEnv)[, .(N = sum(N)), by = .(pt_norm, src_q)][order(-N)]
} else {
  um <- data.table(pt_norm = character(), src_q = character(), N = integer())
}
fwrite(um, file.path(DIR_01, "unmapped_renalish.csv"))
demo_out <- demo_clean[, .(primaryid, caseid, caseversion, event_dt_d, init_dt_d, qtr_event, qtr_recv)]
saveRDS(demo_out, file.path(DIR_01, "demo_clean.rds"))
saveRDS(drug_sel, file.path(DIR_01, "drug_clean.rds"))
saveRDS(reac_sel, file.path(DIR_01, "reac_clean.rds"))
saveRDS(ther_sel, file.path(DIR_01, "ther_clean.rds"))
saveRDS(indi_sel, file.path(DIR_01, "indi_clean.rds"))
# AUX 药（主分析外）：单独落盘，供敏感性分析与匹配审计
if (!is.null(aux_sel)) {
  saveRDS(aux_sel, file.path(DIR_01, "aux_drug_clean.rds"))
} else {
  saveRDS(data.table(primaryid = integer(), drug_seq = integer(), role_cod = character(),
                     drugname = character(), prod_ai = character(),
                     drug_key = character(), main_panel = logical()),
          file.path(DIR_01, "aux_drug_clean.rds"))
}

# parse_log 只保存季度统计；全档汇总在终端报告，避免把同一总数重复到每个季度。
fwrite(qstats, file.path(DIR_01, "parse_log.csv"))

cat("\n================ 01 完成 ================\n")
cat(sprintf("全档唯一报告数 N = %d；REAC(目标PT) %d 行；DRUG(目标药) %d 行；THER %d 行；INDI %d 行；AUX %d 行\n",
            length(valid_ids), nrow(reac_sel), nrow(drug_sel), nrow(ther_sel), nrow(indi_sel),
            if (is.null(aux_sel)) 0L else nrow(aux_sel)))
print(drug_sel[, .N, by = drug_key][order(-N)])
if (!is.null(aux_sel)) {
  cat("AUX(主分析外):\n"); print(aux_sel[, .N, by = drug_key][order(-N)])
}
cat(sprintf("REAC(目标PT) %d 行 | 覆盖 %d 个规范PT\n",
            nrow(reac_sel), uniqueN(reac_sel$pt_key)))
cat("输出目录:", DIR_01, "\n")
