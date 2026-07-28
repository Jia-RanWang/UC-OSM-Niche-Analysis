library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)
library(CellChat)
library(Matrix)
root_path <- "/Users/mac/Downloads/SCP259/"
# 读取3套10X数据，构建Seurat对象
read_scp259_subset <- function(prefix){
  # 读取稀疏计数矩阵
  mtx_file <- paste0(root_path, "gene_sorted-", prefix, ".matrix.mtx")
  mat <- readMM(mtx_file)
  # 读取基因名、细胞条码
  genes <- read.delim(paste0(root_path, prefix, ".genes.tsv"), header=F)[,1]
  barcodes <- read.delim(paste0(root_path, prefix, ".barcodes2.tsv"), header=F)[,1]
  # 矩阵行列命名
  rownames(mat) <- genes
  colnames(mat) <- barcodes
  # 构建Seurat对象
  seurat_obj <- CreateSeuratObject(counts = mat, project = prefix)
  return(seurat_obj)
}
# 分别构建上皮、基质成纤维、免疫细胞Seurat对象
epi <- read_scp259_subset("Epi")
fib <- read_scp259_subset("Fib")
imm <- read_scp259_subset("Imm")
# 读取全局细胞注释表
meta_all <- read.delim(paste0(root_path, "all.meta2.txt"), sep = "\t")
# 元数据匹配函数：只保留当前子集存在的细胞，无冗余列
match_meta <- function(obj, meta_table){
  cell_bar <- colnames(obj)
  sub_meta <- meta_table[meta_table$NAME %in% cell_bar, ]
  obj <- AddMetaData(obj, metadata = sub_meta, col.name = NULL)
  return(obj)
}
# 批量给三个对象添加完整注释
epi <- match_meta(epi, meta_all)
fib <- match_meta(fib, meta_all)
imm <- match_meta(imm, meta_all)
# 验证注释是否添加成功（输出必须包含Cluster列）
colnames(epi@meta.data)
#  Seurat标准批次整合
uc_all <- merge(x = epi, y = c(fib, imm))
rm(epi, fib, imm)
gc(reset = TRUE)
DefaultAssay(uc_all) <- "RNA"
uc_all <- NormalizeData(uc_all)
uc_all <- FindVariableFeatures(uc_all, selection.method = "vst", nfeatures = 1200)
uc_all <- ScaleData(uc_all, verbose = F)
uc_all <- RunPCA(uc_all, verbose = F)
# group.by.vars = orig.ident 区分Epi/Fib/Imm三个测序批次
uc_all <- RunHarmony(
  object = uc_all,
  group.by.vars = "orig.ident",
  dims.use = 1:30,
  verbose = FALSE
)
uc_all <- RunUMAP(uc_all, dims = 1:30, reduction = "harmony")
uc_all <- SetIdent(uc_all, value = uc_all$Cluster)
table(Idents(uc_all))
genes_target <- c("SPP1", "OSM", "OSMR", "CD44", "ITGAV", "IL1B", "IL1R1")
# 分别绘制三套细胞点图，group.by使用真实分群列Cluster
epi_sub <- subset(uc_all, orig.ident == "Epi")
fib_sub <- subset(uc_all, orig.ident == "Fib")
imm_sub <- subset(uc_all, orig.ident == "Imm")
p_epi <- DotPlot(epi_sub, features = genes_target, group.by = "Cluster") +
  coord_flip() +
  labs(title = "Epithelial Cells") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
p_fib <- DotPlot(fib_sub, features = genes_target, group.by = "Cluster") +
  coord_flip() +
  labs(title = "Inflammatory Fibroblasts") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
p_imm <- DotPlot(imm_sub, features = genes_target, group.by = "Cluster") +
  coord_flip() +
  labs(title = "Immune Cells") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
Figure2 <- p_epi + p_fib + p_imm +
  plot_annotation(title = "Expression of Key Niche Genes in UC Colonic Cell Subsets")
ggsave("Smillie_UC_DotPlot.png", Figure2, width = 18, height = 7, dpi = 300)
DefaultAssay(uc_all) <- "RNA"
# UMAP分群图 + 关键基因FeaturePlot
p_umap_cluster <- DimPlot(uc_all, label = T, repel = T) +
  ggtitle("Cell Clusters (UMAP)") +
  theme(legend.position = "bottom")
p_feature <- FeaturePlot(
  uc_all,
  features = c("SPP1", "OSM", "OSMR", "CD44"),
  ncol = 2
)
Figure2_supplement <- p_umap_cluster + p_feature +
  plot_annotation(title = "Cell Origin of Key Niche Genes (UMAP)")
ggsave("Supplement_UMAP_Feature.png", Figure2_supplement, width = 14, height = 10, dpi = 300)
# 关键基因小提琴图
target_clus <- c(# 髓系细胞
"Cycling Monocytes","Inflammatory Monocytes",
"Macrophages","DC1","DC2",
  # 成纤维基质细胞 
"Inflammatory Fibroblasts","Myofibroblasts"
)
uc_sub <- subset(uc_all, cells = WhichCells(uc_all, idents = target_clus))
genes <- c("SPP1", "OSM", "OSMR", "IL1B")
plot_list <- lapply(genes, function(g) {
  VlnPlot(
    uc_sub,
    features = g,
pt.size = 0,               
sort = "feature",
    split.plot = F
  ) +
  geom_jitter(
    width = 0.3,
    size = 0.05,
    alpha = 0.02,
    show.legend = FALSE
  ) +
  NoLegend() +
  theme(
    axis.text.x = element_text(size = 7, hjust = 1),
    plot.title = element_text(size = 12)
  )
})
p_vln <- wrap_plots(plot_list, ncol = 2)
ggsave("Violin_Filtered.png", p_vln, width = 11, height = 7, dpi = 300)
