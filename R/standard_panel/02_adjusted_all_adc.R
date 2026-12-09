suppressWarnings(suppressPackageStartupMessages({library(data.table); library(bit64); library(glmnet)}))
OUT <- "output/40_all_adc_panel"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
demo <- readRDS("output/01_clean/demo_window.rds")
cov <- readRDS("output/01_clean/demo_cov.rds")
reac <- readRDS("output/01_clean/reac_clean.rds")
drug <- fread(file.path(OUT, "all_adc_suspect_reports.csv"), colClasses = "character")
indi <- fread(file.path(OUT, "all_adc_indication.csv"), colClasses = c(primaryid = "character"))
med <- fread(file.path(OUT, "all_adc_comeds.csv"), colClasses = c(primaryid = "character"))
universe <- fread(file.path(OUT, "adc_universe.csv"))
for (nm in c("demo","cov","reac")) {
  tb <- get(nm)
  tb[, primaryid := as.character(primaryid)]
  assign(nm, tb)
}
demo <- demo[grepl("^[0-9]{4}Q[1-4]$", qtr_event) & qtr_event >= "2013Q1"]
ids <- demo$primaryid
drug <- unique(drug[primaryid %in% ids, .(primaryid, drug_key)])
reac <- unique(reac[primaryid %in% ids, .(primaryid, pt_key)])
cov <- merge(data.table(primaryid = ids), cov, by = "primaryid", all.x = TRUE)
cov[is.na(sex) | sex == "", sex := "UNK"]
cov[is.na(reporter_occ) | reporter_occ == "", reporter_occ := "UNK"]
cov[is.na(country) | country == "", country := "UNK"]
cov[, `:=`(
  age_imp = ifelse(is.na(age_y), median(age_y, na.rm = TRUE), age_y),
  wt_imp = ifelse(is.na(wt_kg), median(wt_kg, na.rm = TRUE), wt_kg),
  age_miss = as.integer(is.na(age_y)),
  wt_miss = as.integer(is.na(wt_kg))
)]
cov <- merge(cov, demo[, .(primaryid, qtr_event)], by = "primaryid", all.x = TRUE)
cov[, year := as.integer(substr(qtr_event, 1, 4))]
cov[, year_ctr := year - mean(year, na.rm = TRUE)]
cov[, reporter_group := factor(ifelse(reporter_occ %in% c("MD","PH","HP"), "health", ifelse(reporter_occ == "UNK", "unknown", "other")), levels = c("other","health","unknown"))]
top_ctry <- cov[, .N, by = country][order(-N)][1:15, country]
cov[, country_g := factor(ifelse(country %in% top_ctry, country, "OTHER"))]
cov[, sex := factor(sex, levels = c("F","M","UNK"))]
cov <- merge(cov, indi, by = "primaryid", all.x = TRUE)
cov[is.na(indi_group), indi_group := "unknown"]
cov[, indi_group := factor(indi_group)]
cov <- merge(cov, med, by = "primaryid", all.x = TRUE)
med_vars <- c("ici","platinum","gemcitabine","corticosteroid","diabetes","nephrotoxic","volume_loss")
for (v in med_vars) cov[is.na(get(v)), (v) := 0L]

drug_n <- drug[, .(total_suspect_reports = uniqueN(primaryid)), by = drug_key]
tier2 <- drug_n[total_suspect_reports >= 100, drug_key]
drug_keys <- universe$dkey
cat("Tier 2 drugs (>=100 suspect reports):", paste(tier2, collapse = ", "), "\n")
cov_cols <- c("primaryid","age_imp","wt_imp","age_miss","wt_miss","sex","reporter_group","country_g","year_ctr","indi_group", med_vars)
setkey(cov, primaryid)
setkey(drug, primaryid)
setkey(indi, primaryid)
setkey(med, primaryid)

renal_pts <- c("acute kidney injury","renal impairment","renal failure","blood creatinine increased","dehydration","hypovolaemia","tubulointerstitial nephritis","fanconi syndrome","nephropathy toxic","renal tubular necrosis","hypophosphataemia","hypokalaemia","blood bicarbonate decreased","hyperglycaemia","diabetic ketoacidosis")
pts <- intersect(c("acute kidney injury","hyperglycaemia"), unique(reac$pt_key))
pt_sets <- setNames(lapply(pts, function(p) reac[pt_key == p, primaryid]), pts)
res <- list()
set.seed(20261207)
for (i in seq_along(pts)) {
  p <- pts[i]
  cat("Model", i, "of", length(pts), p, "cases", length(pt_sets[[p]]), "\n")
  case_ids <- pt_sets[[p]]
  ctrl_pool <- setdiff(ids, case_ids)
  n_ctrl <- min(length(ctrl_pool), 20000L)
  if (length(case_ids) < 10 || n_ctrl < 100) next
  ctrl_ids <- sample(ctrl_pool, n_ctrl)
  samp <- data.table(primaryid = c(case_ids, ctrl_ids), y = c(rep(1L, length(case_ids)), rep(0L, length(ctrl_ids))))
  d <- merge(samp, cov[, .SD, .SDcols = cov_cols], by = "primaryid", all.x = FALSE, sort = FALSE)
  dw <- drug[drug_key %in% tier2 & primaryid %in% samp$primaryid, .(primaryid, drug_key)]
  dw[, z := 1L]
  wide <- dcast(dw, primaryid ~ drug_key, fun.aggregate = sum, value.var = "z", fill = 0L)
  for (k in tier2) if (!k %in% names(wide)) wide[, (k) := 0L]
  d <- merge(d, wide, by = "primaryid", all.x = TRUE, sort = FALSE)
  for (k in tier2) d[, (k) := ifelse(is.na(get(k)), 0L, as.integer(get(k)))]
  model_vars <- c(tier2, "age_imp","wt_imp","age_miss","wt_miss","sex","reporter_group","country_g","year_ctr","indi_group", med_vars)
  fml <- as.formula(paste("y ~", paste(model_vars, collapse = " + ")))
  fit <- suppressWarnings(glm(fml, data = d, family = binomial()))
  co <- summary(fit)$coefficients
  tab <- data.table(pt_key = p, n_case = length(case_ids), n_ctrl = n_ctrl, drug_key = tier2,
                    aror = exp(co[tier2,"Estimate"]), aror_lci = exp(co[tier2,"Estimate"]-1.96*co[tier2,"Std. Error"]), aror_uci = exp(co[tier2,"Estimate"]+1.96*co[tier2,"Std. Error"]), aror_p = co[tier2,"Pr(>|z|)"])
  # Penalized sensitivity estimate
  x <- model.matrix(fml, data = d)[,-1,drop=FALSE]
  cv <- suppressWarnings(cv.glmnet(x, d$y, alpha = 0.5, nfolds = 3, family = "binomial"))
  cf <- as.matrix(coef(cv, s = "lambda.1se"))
  tab[, penalized_or := exp(cf[tier2,1])]
  res[[i]] <- tab
  if (i %% 5 == 0) cat("  ", i, "of", length(pts), p, "\n")
}
aror <- rbindlist(res)
aror[, aror_q := p.adjust(aror_p, method = "BH")]
fwrite(aror, file.path(OUT, "all_adc_adjusted_pt.csv"))
fwrite(drug_n, file.path(OUT, "all_adc_drug_counts.csv"))
cat("Done. models", uniqueN(aror$pt_key), "rows", nrow(aror), "\n")
