# UC-OSM-Niche-Analysis
溃疡性结肠炎抗TNF原发无应答的OSM-炎症性基质细胞生态位研究分析

## 项目简介
本项目聚焦溃疡性结肠炎（UC）抗TNF治疗原发无应答的机制问题，通过多维度公共数据验证了「SPP1许可的OSM炎症性基质生态位」假说，为UC精准治疗分层提供了生物标志物与机制依据。
本项目为AI辅助生物医学科学发现课程作业，采用轻量化多Agent协作流程完成假说生成与多组学验证。

## 数据来源
本研究使用全部公开数据集，详情如下：
- GSE16879、GSE12251、GSE23597：GEO数据库UC抗TNF治疗应答bulk转录组队列
- SCP259：Single Cell Portal数据库UC结肠黏膜单细胞转录组图谱

## 环境依赖
- R >= 4.2.0
- 核心R包：Seurat, CellChat, limma, pROC, ggplot2, dplyr, tidyverse

## 文件说明
- `01_bulk_niche_score.R`：批量转录组生态位评分计算、差异检验与ROC分析
- `02_scRNA_cell_origin.R`：单细胞数据分群注释与关键基因表达可视化
- `03_cellchat_communication.R`：细胞通讯网络推断与通路特异性分析

## 使用方法
1. 安装对应版本的R与依赖包
2. 从对应数据库下载原始数据，放入`data/`目录
3. 按编号顺序运行脚本，即可复现全部分析结果与图表

## 参考文献
[1] West NR, et al. Oncostatin M drives intestinal inflammation and predicts response to anti-TNF therapy in patients with ulcerative colitis. Nat Med, 2017.
[2] Smillie CS, et al. Intra- and inter-cellular rewiring of the human colon during ulcerative colitis. Cell, 2019.
