#!/usr/bin/env Rscript
# ============================================================
# 15_network_proximity.R — Network Medicine 层（Menche 2015 框架）
# 基因共现网络(Reactome GMT) -> 药物机制模块 vs 肾轴表型模块 网络邻近度
# 核心可证伪问题: 按暴露机制分组的药物, 其网络邻近度是否优于按分子靶点分组?
# 输出: 邻近度矩阵 + 置换检验 + 拓扑图 + summary
# ============================================================
suppressWarnings(suppressMessages({library(data.table); library(igraph); library(ggplot2)}))
source("R/00_config.R")
DIR <- file.path(OUT_DIR, "15_network"); dir.create(DIR, recursive=TRUE, showWarnings=FALSE)
set.seed(20261201)

# ---- 1. 从 GMT 构建基因共现网络 ----
gmt <- file.path(Sys.getenv("FAERS_DATA", "data/raw"), "ReactomePathways.gmt")
parts <- strsplit(readLines(gmt, warn=FALSE), "\t", fixed=TRUE)
pg <- setNames(lapply(parts, function(x) unique(x[-(1:2)])), vapply(parts, function(x) x[2], ""))
# 只保留窄通路(<=200基因), 避免总览通路把全库基因连成完全图
pg <- pg[sapply(pg, length) <= 200 & sapply(pg, length) >= 3]
cat(sprintf("[network] 通路数=%d\n", length(pg)))

# 构建二分图 基因-通路 -> 投影为基因共现图
genes <- unique(unlist(pg))
cat(sprintf("[network] 基因数=%d\n", length(genes)))
# 用通路成员共现建边, 权重=共享通路数
edge_list <- list()
for (i in seq_along(pg)) {
  gg <- pg[[i]]
  if (length(gg) < 2) next
  # 每条通路内部两两连边（通路<=200, 可接受）
  cmb <- combn(gg, 2)
  edge_list[[i]] <- data.table(a=cmb[1,], b=cmb[2,], w=1L)
}
E <- rbindlist(edge_list)
E <- E[, .(w=sum(w)), by=.(a,b)]
cat(sprintf("[network] 边长=%d\n", nrow(E)))

g <- graph_from_data_frame(E[, .(a,b)], directed=FALSE)
E(g)$weight <- E$w
cat(sprintf("[network] 图: %d 节点 / %d 边\n", vcount(g), ecount(g)))
cat(sprintf("[network] 最大连通分量=%.1f%%\n",
            100*max(sizes(components(g)))/vcount(g)))

# 只取最大连通分量
gc <- components(g)$membership
big <- which(gc == which.max(sizes(components(g))))
g2 <- induced_subgraph(g, big)
cat(sprintf("[network] 主连通分量: %d 节点 / %d 边, 直径=%d\n",
            vcount(g2), ecount(g2), diameter(g2, weights=NA)))

# ---- 2. 模块定义 ----
# 肾轴基因集（与06b一致）
AXIS_GENES <- list(
  prerenal = c("AGT","REN","ACE","AGTR1","NR3C2","SCNN1A","AVPR2","AQP2","AQP3","SLC12A1",
               "SLC12A3","KCNJ1","ATP1A1","ADRA1A","ADRB1","NOS3","EDN1","EDNRA","CYP11B2","HSD11B2",
               "SLC9A3","SLC4A5","CA4","KCNQ1","SCNN1B","SCNN1G","RENBP","AGTR2"),
  tubular = c("SLC34A1","SLC5A2","SLC12A1","KCNJ1","SLC12A3","SLC22A6","SLC22A8","SLC22A12",
              "ATP1A1","ATP1B1","CA2","CA4","SLC4A1","SLC4A4","SLC9A3","SLC9A6","KCNQ1","KCNE1",
              "CLCN5","CLCNKB","BSND","UMOD","LRP2","CUBN","HNF4A","PPARA","PGC1A","TFRC","SLC11A2","VAMP7"),
  metabolic = c("GCK","INS","SLC2A2","GCGR","PPARG","INSR","IRS1","AKT2","FOXO1","G6PC",
                "PCK1","PDX1","NKX6-1","MAFA","SIRT1","PGC1A","AMPK","PRKAA1","PRKAA2","ACACA",
                "FASN","SCD","LDLR","SREBF1","MLX","TXNIP","SLC2A4","ADIPOQ","LEP","RETN")
)
# 药物机制基因集: 抗体靶点 + payload靶点 所在通路成员（用GMT, 窄通路）
cached <- fread(file.path(OUT_DIR, "06_reactome", "protein_pathways.csv"))
cached <- cached[!is.na(stId) & nzchar(stId)]
prot_st <- lapply(split(cached$stId, cached$protein), unique)
expand_genes <- function(stids) unique(unlist(lapply(stids, function(s)
  if (s %in% names(pg)) pg[[s]] else character(0))))
mech_genes <- lapply(prot_st, expand_genes)
PAYLOAD_TARGET <- data.table(payload=c("MMAE","DM1","DM4","SN-38","DXd"),
                             target=c("TUBB","TUBB","TUBB","TOP1","TOP1"))
dt <- DRUGS[, .(drug_key=dkey, payload, payload_class, target)]
dt <- merge(dt, PAYLOAD_TARGET, by="payload", all.x=TRUE)
setnames(dt, c("target.x","target.y"), c("target_ab","target_payload"))
drug_genes <- lapply(seq_len(nrow(dt)), function(i) {
  gs <- unique(c(mech_genes[[dt$target_ab[i]]], mech_genes[[dt$target_payload[i]]]))
  gs[!is.na(gs) & nzchar(gs)]
})
names(drug_genes) <- dt$drug_key

# 模块映射到网络节点（主连通分量）
Vset <- V(g2)$name
module_nodes <- function(genes) intersect(unique(genes), Vset)
axis_mod <- lapply(AXIS_GENES, module_nodes)
drug_mod <- lapply(drug_genes, module_nodes)
cat(sprintf("[module] 肾轴模块节点: %s\n",
            paste(sprintf("%s=%d",names(axis_mod),sapply(axis_mod,length)),collapse=" ")))
cat(sprintf("[module] 药物模块节点: %s\n",
            paste(sprintf("%s=%d",names(drug_mod),sapply(drug_mod,length)),collapse=" ")))

# ---- 3. 网络邻近度（Menche 平均最短路径距离）----
# d(A,B) = 平均_{a in A, b in B} shortest_path(a,b)
proximity <- function(modA, modB, dv) {
  if (!length(modA) || !length(modB)) return(NA_real_)
  # dv: 从 modA 某节点到全图的最短距离向量（已预计算）
  # 这里 modA 为单节点起点, modB 为目标集
  mean(dv[modB], na.rm=TRUE)
}
# 每个药物模块取度数最高的 top 40 节点作为代表（控制计算量）
deg <- degree(g2)
drug_rep <- lapply(drug_mod, function(nodes) {
  if (!length(nodes)) return(character(0))
  # 必须返回节点名而不是度数值；否则 distances() 会把度数误当作 vertex id。
  nodes[order(deg[nodes], decreasing=TRUE)][seq_len(min(40L, length(nodes)))]
})
names(drug_rep) <- names(drug_mod)
drug_nodes <- unique(unlist(drug_rep))
cat(sprintf("[network] 代表节点=%d, 预计算距离...\n", length(drug_nodes)))
DD <- distances(g2, drug_nodes, weights=NA)
rownames(DD) <- drug_nodes
prox_pair <- function(drug_k, modB) {
  nodes <- drug_rep[[drug_k]]
  if (!length(nodes) || !length(modB)) return(NA_real_)
  idx <- intersect(nodes, rownames(DD))
  cols <- intersect(modB, colnames(DD))
  if (!length(idx) || !length(cols)) return(NA_real_)
  mean(DD[idx, cols], na.rm=TRUE)
}

prox <- rbindlist(lapply(names(drug_mod), function(k)
  rbindlist(lapply(names(axis_mod), function(ax)
    data.table(drug_key=k, axis=ax,
               d=prox_pair(k, axis_mod[[ax]]),
               n_drug=length(drug_mod[[k]]), n_axis=length(axis_mod[[ax]]))
  ))
))
fwrite(prox, file.path(DIR, "proximity_matrix.csv"))
cat(sprintf("[prox] 有效组合=%d/%d, d 范围=%.2f~%.2f\n",
            sum(!is.na(prox$d)), nrow(prox), min(prox$d,na.rm=TRUE), max(prox$d,na.rm=TRUE)))

# ---- 4. 置换检验: 只置换"轴模块"标签, 药物模块固定 ----
# Degree-matched null: sample random gene sets of the same size AND matched
# degree distribution as the real axis module. Without degree matching, any
# proximity difference could be explained by hub content alone.
nperm <- 200
deg_all <- degree(g2)
# Degree bins (log2), used to draw a degree-matched replacement for each axis gene.
deg_bin <- floor(log2(deg_all[Vset] + 1))
bin_index <- split(names(deg_bin), deg_bin)
axis_perm <- list()
for (ax in names(axis_mod)) {
  na <- length(axis_mod[[ax]])
  obs_genes <- axis_mod[[ax]]
  obs_bins <- floor(log2(deg_all[obs_genes] + 1))
  cat(sprintf("[perm] %s: %d degree-matched permutations...\n", ax, nperm))
  axis_perm[[ax]] <- replicate(nperm, {
    # For each observed gene, draw a different gene from the same degree bin.
    rb <- vapply(obs_bins, function(b) {
      pool <- bin_index[[as.character(b)]]
      if (is.null(pool) || !length(pool)) sample(Vset, 1) else sample(pool, 1)
    }, character(1))
    rb <- unique(rb)
    sapply(names(drug_mod), function(k) prox_pair(k, rb))
  })
}
perm_res <- rbindlist(lapply(names(drug_mod), function(k) {
  rbindlist(lapply(names(axis_mod), function(ax) {
    obs <- prox[drug_key==k & axis==ax, d]
    null <- axis_perm[[ax]][k, ]  # 该药在该轴置换下的距离分布
    data.table(drug_key=k, axis=ax, d_obs=obs,
               d_perm_mean=mean(null,na.rm=TRUE), d_perm_sd=sd(null,na.rm=TRUE),
               p=mean(null <= obs, na.rm=TRUE))
  }))
}))
fwrite(perm_res, file.path(DIR, "proximity_permutation.csv"))

# ---- 5. 核心问题: 暴露机制 vs 分子靶点的网络邻近度是否不同 ----
# 对每个药: 三轴平均邻近度(越近=越相关)
drug_prox <- prox[, .(d_mean=mean(d,na.rm=TRUE)), by=drug_key]
expo <- data.table(drug_key=c("EV","TV","BV","SG","TDM1","TDXD","DATODXD","MIRV"),
                   exposure_class=c(rep("cleavable+permeable",3),"cleavable+permeable",
                                    "noncleavable+impermeable",rep("cleavable+permeable",3)),
                   payload_target=c(rep("TUBB",3),"TOP1","TUBB","TOP1","TOP1","TUBB"))
dp <- merge(drug_prox, expo, by="drug_key")
# 观测肾轴分数
axscore <- fread(file.path(OUT_DIR,"05_variance","axis_scores.csv"))
obs <- axscore[axis!="undifferentiated", .(score=mean(score)), by=drug_key]
dp <- merge(dp, obs, by="drug_key")

# 网络邻近度能否预测肾轴分数?
rho_all <- suppressWarnings(cor(dp$d_mean, dp$score, method="spearman"))
# 分组比较
d_exp <- dp[exposure_class=="cleavable+permeable", d_mean]
d_non <- dp[exposure_class=="noncleavable+impermeable", d_mean]
d_tubb <- dp[payload_target=="TUBB", d_mean]
d_top1 <- dp[payload_target=="TOP1", d_mean]

# ---- 6. 图 ----
pdat <- merge(prox, obs, by="drug_key")
p <- ggplot(pdat, aes(x=d, y=score, color=axis)) +
  geom_point(size=2.5) + geom_text(aes(label=drug_key), size=2.3, vjust=-0.8, show.legend=FALSE) +
  geom_smooth(method="lm", se=FALSE, linewidth=0.7, color="grey30") +
  labs(title=sprintf("Network proximity vs renal phenotype (rho=%.3f)", rho_all),
       subtitle="d = mean shortest path between drug mechanism module and renal axis module",
       x="Network distance (shorter = closer)", y="Observed renal axis score") +
  theme_minimal(base_size=11)
ggsave(file.path(DIR,"fig_network_proximity.png"), p, width=8, height=5.5, dpi=200)

# 邻近度热图
hm <- dcast(prox, drug_key ~ axis, value.var="d")
p2 <- ggplot(melt(hm, id.vars="drug_key", variable.name="axis", value.name="d"),
             aes(x=axis, y=drug_key, fill=d)) +
  geom_tile(color="white") + scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b", midpoint=mean(prox$d,na.rm=TRUE)) +
  labs(title="Drug mechanism – renal axis network proximity", x=NULL, y=NULL, fill="distance") +
  theme_minimal(base_size=11)
ggsave(file.path(DIR,"fig_proximity_heatmap.png"), p2, width=6.5, height=4.5, dpi=200)

summ <- c("# 15 Network Medicine — 网络邻近度","",
  sprintf("- 网络: %d 节点 / %d 边 (主连通分量); 直径=%d", vcount(g2), ecount(g2), diameter(g2,weights=NA)),
  sprintf("- 模块: 肾轴 %s; 药物 %s",
          paste(sprintf("%s=%d",names(axis_mod),sapply(axis_mod,length)),collapse=" "),
          paste(sprintf("%s=%d",names(drug_mod),sapply(drug_mod,length)),collapse=" ")),
  sprintf("- 邻近度与肾轴分数 Spearman rho=%.3f", rho_all), "",
  "## 分组邻近度（d 越小越近）","",
  sprintf("- 可裂解+膜透 (n=%d): mean d=%.3f", length(d_exp), mean(d_exp,na.rm=TRUE)),
  sprintf("- 不可裂解+膜不透 (n=%d): mean d=%.3f", length(d_non), mean(d_non,na.rm=TRUE)),
  sprintf("- TUBB payload靶点 (n=%d): mean d=%.3f", length(d_tubb), mean(d_tubb,na.rm=TRUE)),
  sprintf("- TOP1 payload靶点 (n=%d): mean d=%.3f", length(d_top1), mean(d_top1,na.rm=TRUE)), "",
  "## 逐组合置换检验（显著=模块比随机更近, p<0.05）","",
  capture.output(print(perm_res[order(p)][1:min(12,.N)])), "",
  "## 全表","", capture.output(print(dp[order(d_mean)])))
writeLines(enc2utf8(summ), file.path(DIR,"15_summary.md"), useBytes=TRUE)
cat("\n==== 15 完成 ====\n")
cat(sprintf("rho=%.3f | 主网络 %d节点/%d边\n", rho_all, vcount(g2), ecount(g2)))
print(dp[order(d_mean)])
