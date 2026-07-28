library(Biobase)
library(GEOquery)
library(dplyr)
library(magrittr)
library(GSVA) 
gse16879 <- getGEO(filename = "/Users/mac/Downloads/GSE16879_series_matrix.txt", getGPL = FALSE)
gse12251 <- getGEO(filename = "/Users/mac/Downloads/GSE12251_series_matrix.txt", getGPL = FALSE)
gse23597 <- getGEO(filename = "/Users/mac/Downloads/GSE23597_series_matrix.txt", getGPL = FALSE)
clinical_data1 <- pData(gse16879)
extract_response_16879 <- function(pheno) {
  pheno %>%
    # 筛选合格样本
    filter(
      `disease:ch1` == "UC",
      `before or after first infliximab treatment:ch1` == "Before first infliximab treatment"
    ) %>%
    # 新建应答分组标签
    mutate(response_group = case_when(
      `response to infliximab:ch1` == "Yes" ~ "R",
      `response to infliximab:ch1` == "No"  ~ "PNR",
      TRUE ~ NA_character_
    )) %>%
    # 仅保留项目需要的关键列
    select(
      `disease:ch1`,
      `before or after first infliximab treatment:ch1`,
      `response to infliximab:ch1`,
      `tissue:ch1`,
      response_group
    )
}
pheno16879 <- extract_response_16879(clinical_data1)
clinical_data2 <- pData(gse12251)
extract_response_12251 <- function(pheno){
  pheno %>%
    mutate(response_group = case_when(
      `WK8RSPHM:ch1` == "Yes" ~ "R",
      `WK8RSPHM:ch1` == "No"  ~ "PNR",
      TRUE ~ NA_character_
    )) %>%
    select(
      `source_name_ch1`,
      `WK8RSPHM:ch1`,
      response_group
    )
}
pheno12251 <- extract_response_12251(clinical_data2)
clinical_data3 <- pData(gse23597)
extract_response_23597 <- function(pheno){
  pheno %>%
    filter(`time:ch1` == "W0") %>%
    mutate(response_group = case_when(
      `wk8 response:ch1` == "Yes" ~ "R",
      `wk8 response:ch1` == "No"  ~ "PNR",
      TRUE ~ NA_character_
    )) %>%
    select(
      `source_name_ch1`,
      `time:ch1`,
      `wk8 response:ch1`,
      `wk30 response:ch1`, 
      response_group
    )
}
pheno23597 <- extract_response_23597(clinical_data3)
expr_all_16879 <- exprs(gse16879)
expr_filter_16879 <- expr_all_16879[, rownames(pheno16879)]
expr_all_12251 <- exprs(gse12251)
expr_filter_12251 <- expr_all_12251[, rownames(pheno12251)]
expr_all_23597 <- exprs(gse23597)
expr_filter_23597 <- expr_all_23597[, rownames(pheno23597)]
# 定义生态位基因集 
niche_signature <- list(
  "SPP1_Myeloid_Module" = c("SPP1", "OSM", "IL1B", "CD68", "FCGR3A"),
  "OSMR_Fibroblast_Module" = c("OSMR", "IL6ST", "IL1R1", "PDPN", "FAP", "COL1A1"),
  "JAK_STAT_Module" = c("STAT3", "SOCS3", "JAK1", "JAK2"),
  "Remodeling_Module" = c("IL6", "CXCL8", "CCL2", "MMP1", "MMP3", "IL11")
)
niche_genes_combined <- unlist(niche_signature)
BiocManager::install(c("hgu133plus2.db","limma"))
library(hgu133plus2.db)
library(limma)
# 定义通用探针转Symbol函数，输入任意过滤后的表达矩阵
probe2symbol_convert <- function(expr_matrix){
  # 提取探针ID
  probe_list <- rownames(expr_matrix)
  # 探针映射基因Symbol
  probe_map <- mapIds(
    hgu133plus2.db,
    keys = probe_list,
    keytype = "PROBEID",
    column = "SYMBOL"
  )
  # 剔除无匹配Symbol的探针（NA）
  valid_idx <- !is.na(probe_map)
  expr_clean <- expr_matrix[valid_idx, ]
  # 替换行名为基因Symbol
  rownames(expr_clean) <- probe_map[valid_idx]
  # 多个探针对同一基因，取均值合并
  expr_final <- avereps(expr_clean, ID = rownames(expr_clean))
  return(expr_final)
}
expr_fixed_16879 <- probe2symbol_convert(expr_filter_16879)
expr_fixed_12251 <- probe2symbol_convert(expr_filter_12251)
expr_fixed_23597 <- probe2symbol_convert(expr_filter_23597)
calculate_niche_osm <- function(expr_symbol_mat, pheno_df, gene_set) {
  # 构建ssGSEA参数对象
  ssgsea_param <- ssgseaParam(
    exprData = expr_symbol_mat,
    geneSets = list(niche_score = gene_set),
    minSize = 1,
    verbose = FALSE
  )
  # 计算生态位ssGSEA富集评分
  gsva_res <- gsva(ssgsea_param)
  # 直接提取OSM基因表达
  osm_expr_vec <- expr_symbol_mat["OSM", ]
  # 4. 合并生态位评分、OSM表达与临床表型数据
  merge_analysis_df <- pheno_df %>%
    mutate(
      niche_score = gsva_res["niche_score", rownames(.)],
      osm_expr = osm_expr_vec[rownames(.)]
    )
  # 返回全部结果：Symbol矩阵、ssGSEA评分矩阵、临床合并数据表
  return(list(
    symbol_expr_matrix = expr_symbol_mat,
    niche_ssgsea_score = gsva_res,
    clinical_analysis_df = merge_analysis_df
  ))
}
result_16879 <- calculate_niche_osm(
  expr_symbol_mat = expr_fixed_16879,
  pheno_df = pheno16879,
  gene_set = niche_genes_combined
)
analysis_16879 <- result_16879$clinical_analysis_df
result_12251 <- calculate_niche_osm(
  expr_symbol_mat = expr_fixed_12251,
  pheno_df = pheno12251,
  gene_set = niche_genes_combined
)
analysis_12251 <- result_12251$clinical_analysis_df
result_23597 <- calculate_niche_osm(
  expr_symbol_mat = expr_fixed_23597,
  pheno_df = pheno23597,
  gene_set = niche_genes_combined
)
analysis_23597 <- result_23597$clinical_analysis_df
all_cohort_combined <- bind_rows(
  analysis_16879 %>% mutate(cohort = "GSE16879"),
  analysis_12251 %>% mutate(cohort = "GSE12251"),
  analysis_23597 %>% mutate(cohort = "GSE23597")
)
library(ggplot2)
library(ggpubr)
library(pROC)
# 通用箱线图函数，输入单个队列分析表+队列名称
plot_niche_box <- function(analysis_df, cohort_name){
  p <- ggplot(analysis_df, aes(x = response_group, y = niche_score, fill = response_group)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.1, alpha = 0.6) +
    labs(
      title = paste0("Niche Score in UC Anti-TNF Response (", cohort_name, ")"),
      x = "Response Group",
      y = "Niche Signature Score (ssGSEA)"
    ) +
    theme_bw() +
    scale_fill_manual(values = c("PNR" = "coral", "R" = "lightblue")) +
    stat_compare_means(method = "t.test", label.x.npc = 0.5)
  return(p)
}
plot_roc_curve <- function(analysis_df, cohort_name, save_path){
  analysis_df$response <- ifelse(analysis_df$response_group == "PNR", 1, 0)
  roc_niche <- roc(response ~ niche_score, data = analysis_df)
  roc_osm <- roc(response ~ osm_expr, data = analysis_df)
  auc_niche <- round(auc(roc_niche), 3)
  auc_osm <- round(auc(roc_osm), 3)
  cat("Niche Score AUC: ", auc_niche, "\n")
  cat("OSM Expression AUC: ", auc_osm, "\n\n")
  png(save_path, width = 6, height = 6, units = "in", res = 300)
  plot(roc_niche, col = "blue", main = paste0("ROC Curve for Predicting PNR (", cohort_name, ")"))
  plot(roc_osm, col = "red", add = TRUE)
  legend("bottomright",
         legend = c(
           paste0("Niche Score (AUC = ", auc_niche, ")"),
           paste0("OSM Expression (AUC = ", auc_osm, ")")
         ),
         col = c("blue", "red"),
         lwd = 2)
  dev.off()
}
p1a_16879 <- plot_niche_box(analysis_16879, "GSE16879")
ggsave("NicheScore_GSE16879.png", p1a_16879, width = 5, height = 5, dpi = 300)
plot_roc_curve(analysis_16879, "GSE16879", "ROC_GSE16879.png")
p1a_12251 <- plot_niche_box(analysis_12251, "GSE12251")
ggsave("NicheScore_GSE12251.png", p1a_12251, width = 5, height = 5, dpi = 300)
plot_roc_curve(analysis_12251, "GSE12251", "ROC_GSE12251.png")
p1a_23597 <- plot_niche_box(analysis_23597, "GSE23597")
ggsave("NicheScore_GSE23597.png", p1a_23597, width = 5, height = 5, dpi = 300)
plot_roc_curve(analysis_23597, "GSE23597", "ROC_GSE23597.png")
p_combined_box <- ggplot(all_cohort_combined, aes(x = response_group, y = niche_score, fill = response_group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.6) +
  facet_wrap(~cohort, ncol = 3) +
  labs(
    title = "Niche Score Across Three Independent UC Cohorts",
    x = "Response Group",
    y = "Niche Signature Score (ssGSEA)"
  ) +
  theme_bw() +
  scale_fill_manual(values = c("PNR" = "coral", "R" = "lightblue")) +
  stat_compare_means(method = "t.test", label.x.npc = 0.5)
ggsave("NicheScore_AllCohorts.png", p_combined_box, width = 12, height = 4.5, dpi = 300)
plot_roc_curve(all_cohort_combined, "All Combined Cohorts", "ROC_AllCohorts.png")
plot_osm_box <- function(analysis_df, cohort_name){
  p <- ggplot(analysis_df, aes(x = response_group, y = osm_expr, fill = response_group)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.1, alpha = 0.6) +
    labs(
      title = paste0("OSM Expression in UC Anti-TNF Response (", cohort_name, ")"),
      x = "Response Group",
      y = "OSM Gene Expression"
    ) +
    theme_bw() +
    scale_fill_manual(values = c("PNR" = "coral", "R" = "lightblue")) +
    stat_compare_means(method = "t.test")
  return(p)
}
p1b_16879 <- plot_osm_box(analysis_16879, "GSE16879")
ggsave("OSM_GSE16879.png", p1b_16879, width = 5, height = 5, dpi = 300)
p1b_12251 <- plot_osm_box(analysis_12251, "GSE12251")
ggsave("OSM_GSE12251.png", p1b_12251, width = 5, height = 5, dpi = 300)
p1b_23597 <- plot_osm_box(analysis_23597, "GSE23597")
ggsave("OSM_GSE23597.png", p1b_23597, width = 5, height = 5, dpi = 300)
p_osm_combined <- ggplot(all_cohort_combined, aes(x = response_group, y = osm_expr, fill = response_group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.1, alpha = 0.6) +
  facet_wrap(~cohort, ncol = 3) +
  labs(
    title = "OSM Expression Across Three Independent UC Cohorts",
    x = "Response Group",
    y = "OSM Gene Expression"
  ) +
  theme_bw() +
  scale_fill_manual(values = c("PNR" = "coral", "R" = "lightblue")) +
  stat_compare_means(method = "t.test", label.x.npc = 0.5)
ggsave("OSM_AllCohorts.png", p_osm_combined, width = 12, height = 4.5, dpi = 300)
