# ============================================================
# 00_config.R — ADC 肾毒性 FAERS 管线配置（单一事实来源）
# 决策记录（2026-11-29 用户确认）：
#   panel = 原 6 药 + T-DM1 + Brentuximab vedotin（payload 锚点）
#   角色口径 = PS+SS 主分析（敏感性后续扩展全角色）
#   背景 = 全部其他报告（敏感性后续扩展仅-其他ADC）
#   第三幕 = 方案A 富集对齐（Reactome，网络恢复后接）
# 路径可用环境变量覆盖：FAERS_DATA / FAERS_OUT
# ============================================================

suppressWarnings(suppressMessages(library(data.table)))

DATA_DIR <- Sys.getenv("FAERS_DATA", "data/raw")
OUT_DIR  <- Sys.getenv("FAERS_OUT",  "output")
DIR_01 <- file.path(OUT_DIR, "01_clean")
DIR_02 <- file.path(OUT_DIR, "02_signals")
for (d in c(DATA_DIR, OUT_DIR, DIR_01, DIR_02)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

START_QUARTER <- "2013Q1"   # BV(2011)/T-DM1(2013) 锚点需要早年报告量；可按需改 2019Q1
ROLE_SET <- c("PS", "SS")   # 主分析角色口径

# ---------------- 药物字典 ----------------
# payload_class: MMAE / DM1 / DM4 / topoI（SN-38 与 DXd 同属拓扑异构酶I抑制剂）
DRUGS <- data.table(
  dkey     = c("EV","TV","BV","SG","TDM1","TDXD","DATODXD","MIRV"),
  generic  = c("enfortumab vedotin","tisotumab vedotin","brentuximab vedotin",
               "sacituzumab govitecan","trastuzumab emtansine","trastuzumab deruxtecan",
               "datopotamab deruxtecan","mirvetuximab soravtansine"),
  brand    = c("padcev","tivdak","adcetris","trodelvy","kadcyla","enhertu","datroway","elahere"),
  payload  = c("MMAE","MMAE","MMAE","SN-38","DM1","DXd","DXd","DM4"),
  payload_class = c("MMAE","MMAE","MMAE","topoI","DM1","topoI","topoI","DM4"),
  target   = c("NECTIN4","F3","TNFRSF8","TACSTD2","ERBB2","ERBB2","TROP2","FOLR1"),
  indication = c("urothelial","cervical","lymphoma","breast","breast","breast","NSCLC","ovarian"),
  approval = c("2019-12","2021-09","2011-08","2020-04","2013-02","2019-12","2025-01","2022-11")
)
# 匹配正则：完整通用名/商品名 + 词边界；自动兼容 -ejfv 等后缀（\b 在连字符前即边界）
# 关键防污染："trastuzumab deruxtecan" 不会误抓 "trastuzumab"/"trastuzumab emtansine"
DRUG_DICT <- DRUGS[, .(dkey, pattern = paste0("\\b(", generic, "|", brand, ")\\b")), by = dkey]

# ---------------- 主分析外药物（敏感性/外部验证层，不进主 panel） ----------------
# polatuzumab vedotin：同 MMAE payload、不同靶点（CD79b），FAERS 报告量大。
# 用途：① MMPE 类由 3→4 药的方差分解敏感性；② 07 匹配审计纳入。
# 不并入 DRUGS：主分析 panel 保持 SAP 锁定的 8 药 4 类，避免改变主分析定义。
AUX_DRUGS <- data.table(
  dkey     = "POLA",
  generic  = "polatuzumab vedotin",
  brand    = "polivy",
  payload  = "MMAE",
  payload_class = "MMAE",
  target   = "CD79B",
  indication = "lymphoma",
  approval = "2019-06"
)
AUX_DICT <- AUX_DRUGS[, .(dkey, pattern = paste0("\\b(", generic, "|", brand, ")\\b")), by = dkey]

# ---------------- PT 字典 ----------------
# 核心肾 PT（用户指定 10 项）；hyperglycaemia 用正则兼容英美拼写
PT_RENAL_CORE <- c("acute kidney injury","renal impairment","renal failure",
                   "tubulointerstitial nephritis","fanconi syndrome","nephropathy toxic",
                   "blood creatinine increased","dehydration","diabetic ketoacidosis")
PT_RENAL_REGEX <- c(
  setNames(PT_RENAL_CORE, PT_RENAL_CORE),
  "hyperglycaemia" = "^hyperglyc(a)?emia$",
  # 小管轴电解质PT（SAP §4；英美拼写均兼容）
  "hypophosphataemia" = "^hypophosphat(a)?emia$",
  "hypokalaemia"      = "^hypokal(a)?emia$",
  "blood bicarbonate decreased" = "^blood bicarbonate decreased$",
  "renal tubular necrosis" = "^renal tubular necrosis$",
  "hypovolaemia"      = "^hypovol(a)?emia$"
)
# 可选扩展肾 PT（需要时并入 PT_RENAL_REGEX 后重跑）
PT_RENAL_EXT <- c("blood urea increased","proteinuria",
                  "glomerular filtration rate decreased","acute phosphate nephropathy")

# 肾表型轴（SAP §4 盲定规则；与MedDRA SOC正交——低钾血症属代谢SOC但归小管轴）
PT_AXIS <- list(
  prerenal  = c("dehydration","hypovolaemia"),
  tubular   = c("tubulointerstitial nephritis","fanconi syndrome","nephropathy toxic",
                "renal tubular necrosis","hypophosphataemia","hypokalaemia","blood bicarbonate decreased"),
  metabolic = c("hyperglycaemia","diabetic ketoacidosis"),
  undifferentiated = c("acute kidney injury","renal impairment","renal failure","blood creatinine increased")
)

# 跨 SOC 表型指纹：curated 高频 PT 子集（非全量 MedDRA；指纹用途足够，勿用于正式SOC级推断）
SOC_PT <- list(
  renal      = c(PT_RENAL_CORE, "hyperglycaemia"),
  respiratory= c("interstitial lung disease","pneumonitis","dyspnoea","cough","pulmonary embolism",
                 "respiratory failure","pleural effusion","hypoxia","bronchospasm"),
  skin       = c("rash","rash maculo-papular","alopecia","pruritus","palmar-plantar erythrodysaesthesia syndrome",
                 "stevens-johnson syndrome","toxic epidermal necrolysis","dry skin","erythema multiforme","drug eruption"),
  nervous    = c("peripheral neuropathy","peripheral sensory neuropathy","paraesthesia","neuropathy",
                 "dizziness","headache","hypoaesthesia","dysgeusia","tremor","leukoencephalopathy"),
  metabolic  = c("hyperglycaemia","hypoglycaemia","dehydration","diabetic ketoacidosis",
                 "hyponatraemia","hypokalaemia","hyperkalaemia","hypomagnesaemia","anorexia"),
  blood      = c("neutropenia","febrile neutropenia","anaemia","thrombocytopenia","leukopenia",
                 "pancytopenia","neutrophil count decreased","lymphopenia"),
  gi         = c("diarrhoea","nausea","vomiting","abdominal pain","constipation","colitis",
                 "stomatitis","mucositis oral","ileus","enterocolitis"),
  eye        = c("dry eye","keratitis","conjunctivitis","blurred vision","eye pain",
                 "corneal disorder","visual impairment","keratoconjunctivitis","uveitis")
)

# ---------------- 字典构建（供 01/02 复用） ----------------
escape_re <- function(s) gsub("([.|()\\[{^$*+?])", "\\\\\\1", s)
norm_txt <- function(x) tolower(trimws(gsub("\\s+", " ", as.character(x))))

# PT_DICT: 每个规范 PT → 全串锚定正则（^...$），大小写不敏感由 grepl(ignore.case=TRUE) 处理
build_pt_dict <- function() {
  all_pt <- c(PT_RENAL_REGEX, unlist(SOC_PT, use.names = FALSE), PT_RENAL_EXT)
  keys <- names(all_pt); if (is.null(keys)) keys <- all_pt
  keys[is.na(keys) | keys == ""] <- all_pt[is.na(keys) | keys == ""]
  pt <- all_pt
  # regex 原样保留（hyperglycaemia），其余按精确全串转义
  pat <- ifelse(grepl("[()?]", pt), pt, paste0("^", escape_re(pt), "$"))
  unique(data.table(pt_key = keys, pattern = pat))
}
PT_DICT <- build_pt_dict()

# 规范化 pt → 规范 key（先精确哈希，后正则）
pt_map <- function(x) {
  out <- rep(NA_character_, length(x))
  ex <- PT_DICT[!grepl("[()?]", pattern)]
  exnames <- gsub("^\\^|\\$$", "", ex$pattern)      # 去掉 ^...$ 得精确PT名（首尾都要去）
  hit <- ex$pt_key[match(x, exnames)]
  out[!is.na(hit)] <- hit[!is.na(hit)]
  rx <- PT_DICT[grepl("[()?]", pattern)]
  for (i in seq_len(nrow(rx))) {
    w <- is.na(out) & grepl(rx$pattern[i], x, ignore.case = TRUE)
    out[w] <- rx$pt_key[i]
  }
  out
}

# 规范化 drugname/prod_ai → 药 key（向量化：逐药 alternation 正则）
drug_map <- function(name, ai) {
  name <- norm_txt(name); ai <- norm_txt(ai)
  out <- rep(NA_character_, length(name))
  for (i in seq_len(nrow(DRUG_DICT))) {
    w <- is.na(out) & (grepl(DRUG_DICT$pattern[i], name, ignore.case = TRUE) |
                       grepl(DRUG_DICT$pattern[i], ai,    ignore.case = TRUE))
    out[w] <- DRUG_DICT$dkey[i]
  }
  out
}

faers_quarter <- function(d) {
  out <- rep(NA_character_, length(d))
  ok <- !is.na(d)
  if (any(ok)) {
    lt <- as.POSIXlt(d[ok])
    out[ok] <- sprintf("%dQ%d", 1900L + lt$year, (lt$mon %/% 3L) + 1L)
  }
  out
}
parse_date8 <- function(x) {
  x <- trimws(as.character(x))
  out <- rep(as.Date(NA), length(x))
  ok <- nchar(x) == 8L & !is.na(x)
  if (any(ok)) out[ok] <- suppressWarnings(as.Date(x[ok], format = "%Y%m%d"))
  out
}
cat(sprintf("[config] DATA_DIR=%s\n[config] OUT_DIR=%s\n[config] drugs=%d PTs=%d roles=%s start=%s\n",
            DATA_DIR, OUT_DIR, nrow(DRUG_DICT), nrow(PT_DICT), paste(ROLE_SET, collapse="+"), START_QUARTER))

# ============================================================
# JADER（日本 PMDA）复现层字典 — 2026-11-30 实测校准
# 文件: data/raw/jader/{demo,drug,reac,hist}202611.csv (CP932编码)
# 注意: TV/MIRV 未在日本上市(JADER为0); BV需用商品名アドセトリス匹配
# ============================================================
JADER_DIR <- Sys.getenv("JADER_DATA", "data/raw/jader")
JADER_ROLE_PRIMARY <- "\u88ab\u7591\u85ac"      # 主分析角色（相当于 PS）
JADER_ROLE_SECONDARY <- NA_character_  # JADER 无 SS 等价角色；PS+SS 敏感性退化为 PS-only，仅保留代码对齐

# 药物匹配: 一般名/販売名 子串 (日文MedDRA一般名; トラスツズマブ需与payload词组合防混)
JADER_DRUG_DICT <- data.table(
  dkey = c("EV","TV","BV","SG","TDM1","TDXD","DATODXD","MIRV"),
  jp_generic = c("\u30a8\u30f3\u30db\u30eb\u30c4\u30de\u30d6",             # エンホルツマブ
                 "\u30c1\u30bd\u30c4\u30ba\u30de\u30d6",                   # チソツズマブ
                 "\u30d6\u30ec\u30f3\u30c8\u30ad\u30b7\u30de\u30d6",       # ブレントキシマブ
                 "\u30b5\u30b7\u30c4\u30ba\u30de\u30d6",                   # サシツズマブ
                 "\u30a8\u30e0\u30bf\u30f3\u30b7\u30f3",                   # エムタンシン
                 "\u30c7\u30eb\u30af\u30b9\u30c6\u30ab\u30f3",             # デルクステカン
                 "\u30c0\u30c8\u30dd\u30bf\u30de\u30d6",                   # ダトポタマブ
                 "\u30df\u30eb\u30d9\u30c4\u30ad\u30b7\u30de\u30d6"),     # ミルベツキシマブ
  jp_brand = c("", "", "\u30a2\u30c9\u30bb\u30c8\u30ea\u30b9", "", "", "", "", ""),  # BV: アドセトリス
  jp_payload_word = c("", "", "", "", "\u30a8\u30e0\u30bf\u30f3\u30b7\u30f3",
                      "\u30c7\u30eb\u30af\u30b9\u30c6\u30ab\u30f3", "\u30c7\u30eb\u30af\u30b9\u30c6\u30ab\u30f3", ""),
  jp_antibody_word = c("", "", "", "", "\u30c8\u30e9\u30b9\u30c4\u30ba\u30de\u30d6",
                       "\u30c8\u30e9\u30b9\u30c4\u30ba\u30de\u30d6", "", ""),
  note = c("EV","TV","BV","SG","TDM1",
           "TDXD=トラスツズマブ+デルクステカン(需同时含两词,排除Dato)",
           "DATODXD=ダトポタマブ+デルクステカン","MIRV")
)
# T-DXd 特殊规则: 需同时含抗体词与payload词; Dato-DXd同理

# 日文MedDRA(J) PT字典 — 2026-11-30 从 reac202611.csv 实测校准
# DKA 仅接受三个糖尿病相关精确串；不匹配ケトアシドーシス、飢餓性、アルコール性。
JADER_PT_DICT <- data.table(
  pt_key = c("acute kidney injury","renal impairment","renal failure",
             "tubulointerstitial nephritis","fanconi syndrome","nephropathy toxic",
             "blood creatinine increased","dehydration",
             "diabetic ketoacidosis","diabetic ketoacidosis","diabetic ketoacidosis",
             "hyperglycaemia","hypovolaemia","renal tubular necrosis",
             "hypophosphataemia","hypokalaemia","blood bicarbonate decreased"),
  jp_pattern = c("\u6025\u6027\u814e\u969c\u5bb3",                    # 急性腎障害(PMDA文件用U+814E,实测)
                 "\u814e\u969c\u5bb3",                                # 腎障害(J-MedDRA中Renal impairment的对应串,实测)
                 "\u814e\u4e0d\u5168",                                # 腎不全
                 "\u5c3f\u7d30\u7ba1\u9593\u8cea\u6027\u814e\u708e",  # 尿細管間質性腎炎
                 "\u30d5\u30a1\u30f3\u30b3\u30cb\u30fc\u75c7\u5019\u7fa4", # ファンコニー症候群
                 "\u4e2d\u6bd2\u6027\u814e\u75c7",                    # 中毒性腎症
                 "\u30af\u30ec\u30a2\u30c1\u30cb\u30f3\u5897\u52a0",  # クレアチニン増加(含"血中クレアチニン増加")
                 "\u8131\u6c34",                                      # 脱水
                 "\u7cd6\u5c3f\u75c5\u6027\u30b1\u30c8\u30a2\u30b7\u30c9\u30fc\u30b7\u30b9",       # 糖尿病性ケトアシドーシス
                 "\u6b63\u5e38\u8840\u7cd6\u7cd6\u5c3f\u75c5\u6027\u30b1\u30c8\u30a2\u30b7\u30c9\u30fc\u30b7\u30b9", # 正常血糖糖尿病性ケトアシドーシス
                 "\u7cd6\u5c3f\u75c5\u6027\u30b1\u30c8\u30a2\u30b7\u30c9\u30fc\u30b7\u30b9\u6027\u9ad8\u8840\u7cd6\u660f\u7761", # 糖尿病性ケトアシドーシス性高血糖昏睡
                 "\u9ad8\u8840\u7cd6",                               # 高血糖
                 "\u5faa\u74b0\u8840\u6db2\u91cf\u4f4e\u4e0b",        # 循環血液量低下
                 "\u814e\u5c3f\u7d30\u7ba1\u58ca\u6b7b",              # 腎尿細管壊死
                 "\u4f4e\u30ea\u30f3\u8840\u75c7",                    # 低リン血症
                 "\u4f4e\u30ab\u30ea\u30a6\u30e0\u8840\u75c7",        # 低カリウム血症
                 "\u8840\u4e2d\u91cd\u70ad\u9178\u5869\u6e1b\u5c11"),  # 血中重炭酸塩減少
  match_type = c(rep("substring", 8L), rep("exact", 3L), "substring", rep("exact", 5L)),
  jp_rows = c(11984, 16077, 3965, 3774, 644, 955, 2720, 5273,
              1917, 693, 7, 3340, 23, 297, 292, 4731, 7)  # 全库行数（精确串已去首尾空白）
)
