uc_all[["RNA"]] <- as(uc_all[["RNA"]], "Assay")
# 提取原始count稀疏矩阵
rna_counts <- GetAssayData(uc_all, assay = "RNA", layer = "counts")
# 构建细胞分组元数据
cell_meta <- data.frame(
  cell_id = colnames(rna_counts),
  cluster = uc_all$Cluster
)
rownames(cell_meta) <- cell_meta$cell_id
# 矩阵+元数据创建CellChat，不再传入Seurat对象
cellchat <- createCellChat(
  object = rna_counts,
  meta = cell_meta,
  group.by = "cluster"
)
# 人源配受体数据库
CellChatDB <- CellChatDB.human
cellchat@DB <- CellChatDB
# CellChat标准计算流程
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- projectData(cellchat, PPI.human)
cellchat <- computeCommunProb(cellchat)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
# 全局通讯圈图（数量+强度）
library(ComplexHeatmap)
groupSize <- as.numeric(table(cellchat@idents))
# 过滤保留前50%的连接（分别对count和weight矩阵处理）
filter_top50pct <- function(mat) {
  mat_filtered <- mat
  values <- as.vector(mat)
  values <- values[values > 0]  # 排除0值
  threshold <- quantile(values, probs = 0.5)  # 保留前50%（即中位数以上）
  mat_filtered[mat_filtered < threshold] <- 0
  return(mat_filtered)
}
count_filtered  <- filter_top50pct(cellchat@net$count)
weight_filtered <- filter_top50pct(cellchat@net$weight)
# Circle图（过滤后）
png("Interaction_number_top50pct.png", width = 12, height = 12, units = "in", res = 300)
netVisual_circle(count_filtered, 
                 vertex.weight = groupSize, 
                 weight.scale = TRUE, 
                 label.edge = FALSE, 
                 vertex.label.cex = 0.5,     
                 vertex.size.max = 10,      
                 margin = 0.2,          
                 title.name = "Number of interactions (Top 50%)")
dev.off()
png("Interaction_strength_top50pct.png", width = 12, height = 12, units = "in", res = 300)
netVisual_circle(weight_filtered, 
                 vertex.weight = groupSize, 
                 weight.scale = TRUE, 
                 label.edge = FALSE, 
                 vertex.label.cex = 0.5, 
                 vertex.size.max = 10,
                 margin = 0.2,
                 title.name = "Interaction strength (Top 50%)")
dev.off()
# 热图（不过滤，展示全部细胞类型的通讯情况）
png("Heatmap_Number_of_interactions.png", width = 10, height = 9, units = "in", res = 300)
ht1 <- netVisual_heatmap(cellchat, 
                         measure = "count", 
                         color.heatmap = "Blues",
                         title.name = "Number of interactions",
                         font.size = 6,        
                         font.size.title = 12)
draw(ht1)
dev.off()
png("Heatmap_Interaction_strength.png", width = 10, height = 9, units = "in", res = 300)
ht2 <- netVisual_heatmap(cellchat, 
                         measure = "weight", 
                         color.heatmap = "Blues",
                         title.name = "Interaction strength",
                         font.size = 6,
                         font.size.title = 12)
draw(ht2)
dev.off()
# 核心通路OSM/SPP1/IL1单独圈图
pathways.show <- c("OSM", "SPP1", "IL1")
for (pathway in pathways.show) {
  png(paste0("Figure3_", pathway, "_Pathway_Circle.png"), width = 8, height = 8, units = "in", res = 300)
  netVisual_aggregate(
    cellchat, 
    signaling = pathway, 
    layout = "circle", 
    vertex.weight = groupSize,
    vertex.label.cex = 0.5,    
    vertex.size.max = 10,         
    margin = 0.2               
  )
  dev.off()
}
# 髓系→成纤维细胞配受体气泡图
pathways.show <- c("OSM", "SPP1", "IL1", "TNF", "IL6", "TGFb", "CXCL", "FGF")
all_celltypes <- levels(cellchat@idents)
# 完整髓系：单核、巨噬、DC
myeloid_all <- grep("Macrophage|Monocyte|DC", all_celltypes, value = T)
# 全部基质成纤维：炎症成纤维、肌成纤维
fib_all <- grep("Fibroblast|fibroblast", all_celltypes, value = T)
cat("全部髓系细胞：");print(myeloid_all)
cat("全部成纤维细胞：");print(fib_all)
# 正向：髓系→成纤维（核心OSM/SPP1机制）
p_forward <- netVisual_bubble(
  cellchat, sources.use = myeloid_all, targets.use = fib_all,
  signaling = pathways.show, thresh = 0.3, angle.x = 45, remove.isolate = F
) + ggtitle("Myeloid → Fibroblast")
# 反向：成纤维→髓系（补充大量互作，丰富图表）
p_reverse <- netVisual_bubble(
  cellchat, sources.use = fib_all, targets.use = myeloid_all,
  signaling = pathways.show, thresh = 0.3, angle.x = 45, remove.isolate = F
) + ggtitle("Fibroblast → Myeloid")
p_bubble_all <- p_forward + p_reverse
ggsave("LR_Bubble_Bidir.png", p_bubble_all, width = 18, height = 8, dpi = 300)
# 信号发送/接收角色热图
cellchat <- netAnalysis_computeCentrality(cellchat)
png("Signaling_Role_Heatmap.png", width = 11, height = 6, units = "in", res = 300)
netAnalysis_signalingRole_heatmap(
  cellchat,
  pattern = "all",
  signaling = pathways.show,
  width = 14,
  height = 8.5,
  color.heatmap = "OrRd",
  font.size = 6.8,
  font.size.title = 13,
  rotate.xlabel = 45
)
dev.off()