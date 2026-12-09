#!/usr/bin/env Rscript
# 修正审查发现的问题:
# 1. 06c置换检验: 原检验"payload一致性vs随机标签", 应检验"化学一致性-靶点一致性"之差
# 2. 网络邻近度: 24对 vs 8药均值口径统一
# 3. MIRV分类统一为可裂解+膜透
suppressWarnings(suppressMessages({library(data.table)}))
OUT <- Sys.getenv("FAERS_OUT", "output"); DIR <- file.path(OUT,"22_verification"); dir.create(DIR,recursive=TRUE,showWarnings=FALSE)
set.seed(20261201)

ax <- fread(file.path(OUT,"05_variance","axis_scores.csv"))
ax <- ax[axis!="undifferentiated"]
prof <- dcast(ax, drug_key ~ axis, value.var="score")
meta <- DRUGS <- data.table(
  drug_key=c("EV","TV","BV","SG","TDM1","TDXD","DATODXD","MIRV"),
  payload_class=c("MMAE","MMAE","MMAE","topoI","DM1","topoI","topoI","DM4"),
  payload_target=c("TUBB","TUBB","TUBB","TOP1","TUBB","TOP1","TOP1","TUBB"),
  exposure=c("cleavable","cleavable","cleavable","cleavable","noncleavable","cleavable","cleavable","cleavable")
)
d <- merge(prof, meta, by="drug_key")
vals <- as.matrix(d[, .(prerenal,tubular,metabolic)])

consistency <- function(labels) {
  rs <- c()
  for (i in 1:(nrow(d)-1)) for (j in (i+1):nrow(d)) {
    if (labels[i]==labels[j]) rs <- c(rs, suppressWarnings(cor(vals[i,],vals[j,],method="spearman")))
  }
  if (!length(rs)) return(NA_real_)
  mean(rs,na.rm=TRUE)
}
obs_chem <- consistency(d$payload_class)
obs_targ <- consistency(d$payload_target)
obs_diff <- obs_chem - obs_targ

# 正确的置换: 同时随机打乱两个标签, 看差值分布
nperm <- 10000
perm_diff <- replicate(nperm, {
  d2 <- copy(d)
  d2[, payload_class := sample(payload_class)]
  d2[, payload_target := sample(payload_target)]
  consistency(d2$payload_class) - consistency(d2$payload_target)
})
p_correct <- mean(abs(perm_diff) >= abs(obs_diff), na.rm=TRUE)

# 网络邻近度: 24对正确口径
px <- fread(file.path(OUT,"15_network","proximity_matrix.csv"))
ax2 <- fread(file.path(OUT,"05_variance","axis_scores.csv"))
m <- merge(px, ax2[, .(drug_key,axis,score)], by=c("drug_key","axis"))
rho24 <- suppressWarnings(cor(m$d, m$score, method="spearman"))
# 置换：在每个药物内部随机重排三个肾轴的 phenotypic score，保留药物整体
# 表型与网络距离的重复测量结构；检验的是“特定轴机制邻近度是否对齐特定轴表型”。
rho_perm <- replicate(10000, {
  m2 <- copy(m)
  m2[, score := sample(score), by = drug_key]
  suppressWarnings(cor(m2$d, m2$score, method="spearman"))
})
p24 <- mean(abs(rho_perm) >= abs(rho24), na.rm=TRUE)

# ADC_total_reports 必须是当前有效时间窗内、PS+SS 去重后的报告-药物记录数；
# 从02号脚本的每药唯一报告数求和，禁止硬编码旧窗口的52,683。
adc_counts <- fread(file.path(OUT,"02_signals","n_renal_reports.csv"))
stopifnot(nrow(adc_counts) == 8L, all(adc_counts$n_reports >= adc_counts$n_renal_reports))
adc_report_drug_records <- sum(adc_counts$n_reports)
result <- data.table(
  item=c("chem_consistency","target_consistency","difference","perm_p_difference",
         "network_rho_24pair","network_p_24pair",
         "ADC_report_drug_records"),
  value=c(obs_chem, obs_targ, obs_diff, p_correct, rho24, p24,
          adc_report_drug_records)
)
fwrite(result, file.path(DIR,"verification_results.csv"))
cat("==== 修正后验证结果 ====\n"); print(result)
cat(sprintf("\n原论文声称: p=0.0034 (错误检验), rho=-0.439 (8药均值误标为24对)\n"))
cat(sprintf("修正后: 化学vs靶点差 p=%.4f; 网络24对 rho=%.3f p=%.3f\n",p_correct,rho24,p24))
