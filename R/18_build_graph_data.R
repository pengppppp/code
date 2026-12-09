#!/usr/bin/env Rscript
# ============================================================
# 18_build_graph_data.R — 全库药物-PT二部图数据构建（GNN输入）
# 时间切分: 训练 2019Q1-2023Q4, 测试 2024Q1-2026Q3（按去重后事件季度）
# 去重: 与01号脚本一致，按 caseid 全局保留最新 caseversion/FDA日期
# 节点: 药物(prod_ai标准化) + PT
# 边: edges_full.csv 保留阈值边(a>=3); edges_all_observed.csv 输出全部观测配对(a>=1)
# 报告级配对: report_pairs_primaryid.csv.gz 保留去重后 primaryid × drug × PT, 供泄漏审计
# 注意: 配对不交叉折可保证 pair-disjoint, 但同一报告的不同配对仍可能跨折, 不保证报告独立
# 输出: edges_full.csv / edges_all_observed.csv / report_pairs_primaryid.csv.gz /
#       nodes.csv / adc_edges.csv / graph_stats.csv / graph_metadata.json
# ============================================================
suppressWarnings(suppressMessages({library(data.table); library(bit64)}))
OUT <- Sys.getenv("FAERS_OUT", "output")
DIR <- file.path(OUT,"18_graph"); dir.create(DIR, recursive=TRUE, showWarnings=FALSE)

DATA <- Sys.getenv("FAERS_DATA", "data/raw")
qdirs <- list.dirs(DATA, recursive=FALSE, full.names=TRUE)
qdirs <- qdirs[grepl("^faers_ascii_20(19|2[0-6])[qQ][1-4]$", basename(qdirs), ignore.case=TRUE)]
qlabel <- function(d) basename(d)
qtime <- function(d) {
  b <- basename(d); y <- as.integer(sub("faers_ascii_(\\d{4})[qQ].*","\\1",b))
  q <- as.integer(sub(".*[qQ](\\d)$","\\1",b)); y + (q-1)/4
}
qdirs <- qdirs[order(sapply(qdirs,qtime))]
# 锁定图构建窗口，避免把 2026Q4 或未来季度混入测试集。
qdirs <- qdirs[sapply(qdirs,qtime) >= 2019 & sapply(qdirs,qtime) <= 2026.5]
cat(sprintf("[graph] 季度数=%d (%s ~ %s)\n", length(qdirs),
            qlabel(qdirs[1]), qlabel(qdirs[length(qdirs)])))

find_one <- function(d, prefix) {
  f <- list.files(d, pattern=paste0("^",prefix,".*\\.txt$"), ignore.case=TRUE,
                  full.names=TRUE, recursive=TRUE)
  f <- grep("/ascii/", f, value=TRUE, ignore.case=TRUE)
  if (!length(f)) f <- list.files(d, pattern=paste0("^",prefix,".*\\.txt$"),
                                  ignore.case=TRUE, full.names=TRUE, recursive=TRUE)
  if (!length(f)) return(NA_character_)
  f[1]
}
OLD2NEW <- c(isr="primaryid", case="caseid", foll_seq="caseversion")
read_faers <- function(path, cols) {
  hdr0 <- trimws(names(fread(path, nrows=0, sep="$", header=TRUE, showProgress=FALSE)))
  hdr <- tolower(hdr0)
  hdr <- ifelse(hdr %in% names(OLD2NEW), OLD2NEW[hdr], hdr)
  idx <- match(cols, hdr); idx <- idx[!is.na(idx)]
  if (!length(idx)) {
    x <- data.table(matrix(ncol=length(cols), nrow=0)); setnames(x, cols); return(x)
  }
  x <- fread(path, sep="$", header=TRUE, select=idx, fill=TRUE, quote="",
             colClasses="character", na.strings=c("","NA"), showProgress=FALSE)
  setnames(x, hdr[idx])
  x
}

# ---------- Pass 1: DEMO 全局 caseid 去重 ----------
cat("[pass1] 构建全局去重 DEMO ...\n")
demo_list <- list(); n_demo_raw <- 0L
for (q in qdirs) {
  p <- find_one(q,"DEMO"); if (is.na(p)) next
  x <- read_faers(p, c("primaryid","caseid","caseversion","event_dt","fda_dt"))
  for (cc in c("caseid","caseversion","event_dt","fda_dt"))
    if (!cc %in% names(x)) x[, (cc) := NA_character_]
  x <- x[!is.na(primaryid) & nzchar(primaryid)]
  n_demo_raw <- n_demo_raw + nrow(x)
  x[is.na(caseid) | caseid=="", caseid := as.character(primaryid)]
  x[, ver := suppressWarnings(as.integer(caseversion))]
  x[is.na(ver), ver := 1L]
  x[, fda_n := suppressWarnings(as.integer(fda_dt))]
  x[, event_dt_d := as.Date(event_dt, format="%Y%m%d")]
  x[, source_q := basename(q)]
  setorder(x, caseid, ver, fda_n, primaryid)
  demo_list[[length(demo_list)+1L]] <- x[, .SD[.N], by=caseid]
  rm(x); gc(verbose=FALSE)
}
demo <- rbindlist(demo_list, fill=TRUE, use.names=TRUE); rm(demo_list); gc(verbose=FALSE)
setorder(demo, caseid, -ver, -fda_n, -primaryid)
demo <- demo[, .SD[1], by=caseid]
demo[, qtr_event := NA_character_]
ok <- !is.na(demo$event_dt_d)
if (any(ok)) {
  lt <- as.POSIXlt(demo$event_dt_d[ok])
  demo$qtr_event[ok] <- sprintf("%dQ%d", 1900L+lt$year, (lt$mon%/%3L)+1L)
}
demo <- demo[grepl("^[0-9]{4}Q[1-4]$", qtr_event) &
             qtr_event >= "2019Q1" & qtr_event <= "2026Q3"]
demo <- unique(demo, by="primaryid")
demo[, split := ifelse(qtr_event <= "2023Q4", "train", "test")]
valid_ids <- demo$primaryid
split_map <- demo[, .(primaryid, qtr_event, split, source_q,
                      ver_ref = ver, fda_ref = fda_n)]
cat(sprintf("[dedup] DEMO %d 行 → %d 个唯一有效报告（train %d / test %d）\n",
            n_demo_raw, nrow(demo), sum(demo$split=="train"), sum(demo$split=="test")))
rm(demo); gc(verbose=FALSE)

# ---------- Pass 2: DRUG/REAC 仅保留去重后有效报告，按事件季度切分 ----------
edge_list <- list()
report_pair_path <- file.path(DIR,"report_pairs_primaryid.csv.gz")
report_pair_con <- gzfile(report_pair_path,"wt")
writeLines("primaryid,dname,ptname,split,qtr_event", report_pair_con)
n_report_pair_rows <- 0L
for (q in qdirs) {
  lab <- qlabel(q)
  p_drug <- find_one(q,"DRUG"); p_reac <- find_one(q,"REAC")
  if (is.na(p_drug) || is.na(p_reac)) next
  drug <- read_faers(p_drug, c("primaryid","caseversion","fda_dt","role_cod","prod_ai","drugname"))
  for (cc in c("caseversion","fda_dt","role_cod","prod_ai","drugname"))
    if (!cc %in% names(drug)) drug[, (cc) := NA_character_]
  drug <- drug[primaryid %in% valid_ids & role_cod %in% c("PS","SS")]
  drug[, ver := suppressWarnings(as.integer(caseversion))]
  drug[, fda_n := suppressWarnings(as.integer(fda_dt))]
  drug <- merge(drug, split_map[, .(primaryid, source_q, ver_ref, fda_ref, split)],
                by = "primaryid", all.x = FALSE)
  drug <- drug[source_q == lab & (is.na(ver) | ver == ver_ref) &
                 (is.na(fda_n) | is.na(fda_ref) | fda_n == fda_ref)]
  drug[, dname := toupper(trimws(ifelse(is.na(prod_ai)|prod_ai=="", drugname, prod_ai)))]
  drug[, dname := gsub("-[A-Z]{4}$","",dname)]
  drug[, dname := gsub("[^A-Z0-9 ]","",dname)]
  drug <- drug[!is.na(dname) & nzchar(dname), .(primaryid, dname)]
  drug <- unique(drug)
  reac <- read_faers(p_reac, c("primaryid","caseversion","fda_dt","pt"))
  for (cc in c("caseversion","fda_dt"))
    if (!cc %in% names(reac)) reac[, (cc) := NA_character_]
  if (!"pt" %in% names(reac)) next
  setnames(reac, "pt", "ptname")
  reac[, ptname := toupper(trimws(ptname))]
  reac <- reac[primaryid %in% valid_ids & !is.na(ptname) & nzchar(ptname)]
  reac[, ver := suppressWarnings(as.integer(caseversion))]
  reac[, fda_n := suppressWarnings(as.integer(fda_dt))]
  reac <- merge(reac, split_map[, .(primaryid, source_q, ver_ref, fda_ref, split)],
                by = "primaryid", all.x = FALSE)
  reac <- reac[source_q == lab & (is.na(ver) | ver == ver_ref) &
                 (is.na(fda_n) | is.na(fda_ref) | fda_n == fda_ref),
               .(primaryid, ptname)]
  reac <- unique(reac)
  if (!nrow(drug) || !nrow(reac)) next
  m <- merge(drug, reac, by="primaryid", allow.cartesian=TRUE)
  m <- merge(m, split_map[, .(primaryid, split, qtr_event)], by="primaryid", all.x=FALSE)
  m <- unique(m, by=c("primaryid","dname","ptname"))
  report_pairs <- m[, .(primaryid, dname, ptname, split, qtr_event)]
  write.table(report_pairs, file=report_pair_con, sep=",", row.names=FALSE,
              col.names=FALSE, quote=TRUE, append=TRUE)
  n_report_pair_rows <- n_report_pair_rows + nrow(report_pairs)
  cnt <- m[, .(n=.N), by=.(dname, ptname, split)]
  edge_list[[length(edge_list)+1L]] <- cnt
  cat(sprintf("  %s: valid drug-report rows=%d, observed pairs=%d, report-pair rows=%d\n",
              lab, nrow(drug), nrow(cnt), nrow(report_pairs)))
  rm(drug, reac, m, cnt); gc(verbose=FALSE)
}
E_all <- rbindlist(edge_list, fill=TRUE); rm(edge_list); gc(verbose=FALSE)
E_all <- E_all[, .(n=sum(n)), by=.(dname, ptname, split)]
E_all <- E_all[n >= 1]
close(report_pair_con)
fwrite(E_all, file.path(DIR,"edges_all_observed.csv"))
E <- E_all[n >= 3]
fwrite(E, file.path(DIR,"edges_full.csv"))
cat(sprintf("[graph] 全部观测配对=%d (train %d / test %d); 阈值边(a>=3)=%d (train %d / test %d)\n",
            nrow(E_all), sum(E_all$split=="train"), sum(E_all$split=="test"),
            nrow(E), sum(E$split=="train"), sum(E$split=="test")))

# 节点表覆盖全部观测配对, 避免负采样候选节点在阈值图中缺失。
drugs <- sort(unique(E_all$dname)); pts <- sort(unique(E_all$ptname))
nodes <- rbind(
  data.table(node_id=seq_along(drugs)-1L, name=drugs, type="drug"),
  data.table(node_id=length(drugs)+seq_along(pts)-1L, name=pts, type="pt")
)
fwrite(nodes, file.path(DIR,"nodes.csv"))
cat(sprintf("[graph] 节点: 药物=%d, PT=%d\n", length(drugs), length(pts)))

# ADC冷启动边: 测试集中含ADC的边
ADC_NAMES <- c("ENFORTUMAB VEDOTIN","TISOTUMAB VEDOTIN","BRENTUXIMAB VEDOTIN",
               "SACITUZUMAB GOVITECAN","TRASTUZUMAB EMTANSINE","TRASTUZUMAB DERUXTECAN",
               "DATOPOTAMAB DERUXTECAN","MIRVETUXIMAB SORAVTANSINE",
               "POLATUZUMAB VEDOTIN")
E[, is_adc := dname %in% ADC_NAMES]
adc_edges <- E[is_adc == TRUE]
fwrite(adc_edges, file.path(DIR,"adc_edges.csv"))
cat(sprintf("[graph] ADC相关边=%d (train %d / test %d)\n", nrow(adc_edges),
            sum(adc_edges$split=="train"), sum(adc_edges$split=="test")))
cat("[graph] ADC药名匹配:\n"); print(unique(adc_edges[, .(dname)]))

stat <- data.table(metric=c("n_demo_raw","n_reports_dedup","n_reports_train","n_reports_test",
                            "n_report_pair_rows","n_all_observed_pairs","n_all_observed_pairs_train",
                            "n_all_observed_pairs_test","n_drugs","n_pts","n_edges_train",
                            "n_edges_test","n_adc_edges"),
                   value=c(n_demo_raw, length(valid_ids), sum(split_map$split=="train"),
                           sum(split_map$split=="test"), n_report_pair_rows, nrow(E_all),
                           sum(E_all$split=="train"), sum(E_all$split=="test"),
                           length(drugs), length(pts), sum(E$split=="train"),
                           sum(E$split=="test"), nrow(adc_edges)))
fwrite(stat, file.path(DIR,"graph_stats.csv"))
metadata <- list(
  edge_threshold=3L,
  negative_exclusion_file="edges_all_observed.csv",
  negative_exclusion_min_count=1L,
  report_pair_file="report_pairs_primaryid.csv.gz",
  report_pair_rows=n_report_pair_rows,
  global_caseid_dedup=TRUE,
  split_variable="event_quarter",
  train_period="2019Q1-2023Q4",
  test_period="2024Q1-2026Q3",
  pair_disjoint_guarantees_report_independence=FALSE,
  independence_note=paste("Exact pair-disjoint prevents the same drug-PT pair from crossing folds,",
                          "but different pairs from the same primaryid may cross folds;",
                          "report-level independence is not guaranteed.")
)
writeLines(jsonlite::toJSON(metadata, auto_unbox=TRUE, pretty=TRUE),
           file.path(DIR,"graph_metadata.json"), useBytes=TRUE)
cat("\n==== 18 完成 ====\n"); print(stat)
