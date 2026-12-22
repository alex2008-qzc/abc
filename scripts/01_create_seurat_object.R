# 01_create_seurat_object.R
library(Seurat)

# 读取 10X 单细胞数据
data_dir <- "data/raw/"
counts <- Read10X(data.dir = data_dir)

# 构建 Seurat 对象
seu <- CreateSeuratObject(
  counts = counts,
  project = "scRNA_demo",
  min.cells = 3,
  min.features = 200
)

# 保存原始对象
saveRDS(seu, file = "results/objects/seu_raw.rds")
