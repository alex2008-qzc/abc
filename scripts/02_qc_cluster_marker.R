# 02_qc_cluster_marker.R
library(Seurat)

# 读取上一步保存好的原始 Seurat 对象
seu <- readRDS("results/objects/seu_raw.rds")

# 质控：计算线粒体基因比例
seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")

# 筛选合格细胞
seu <- subset(seu, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)

# 标准化、寻找高变基因、缩放、PCA降维
seu <- NormalizeData(seu)
seu <- FindVariableFeatures(seu)
seu <- ScaleData(seu)
seu <- RunPCA(seu)

# 聚类 + UMAP
seu <- FindNeighbors(seu, dims = 1:10)
seu <- FindClusters(seu, resolution = 0.5)
seu <- RunUMAP(seu, dims = 1:10)

# 寻找每个细胞群的标记基因
markers <- FindAllMarkers(seu)
write.csv(markers, "results/tables/markers.csv", row.names = FALSE)

# 保存处理完成的对象
saveRDS(seu, "results/objects/seu_final.rds")
