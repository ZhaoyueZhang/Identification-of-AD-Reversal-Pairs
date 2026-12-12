#新版2026.5（基于RDS检验报告修改版）

# =========================================================
# 重要修改说明（基于现有RDS文件检验报告）：
# 1. 基因名格式为 Ensembl ID（如 ENSG00000119888），非 Gene Symbol
#    → 所有 marker 基因列表改为 Ensembl ID
#    → 推荐使用 biomaRt 包建立 Symbol ↔ Ensembl ID 映射表
# 2. 元数据中无 "patient" 列，分组改用 "SampleNumber" 或 "orig.ident"
# 3. percent.MT 已存在于元数据，无需重新计算
# 4. pca / umap / scale.data / 6000 HVGs 均已存在，跳过重复计算
# 5. 数据为神经科学数据（YA/MCI/AD/HA 四组），已有 "Cluster" 列注释
#    → 细胞类型包含: mOli, OPCs, Astrocytes, GABA_neurons, mGC 等脑细胞
# 6. 统一颜色标准、字体(Arial 加粗)、PDF 输出格式保持不变
# =========================================================

library(Seurat)
library(ggplot2)
library(ggh4x)
options(reticulate.conda_binary = "/usr/anaconda/opt/bin/conda", SCP_env_name = "scp")
library(SCP)
library(dplyr)
library(biomaRt)        # ★ 新增：用于 Ensembl ID → Gene Symbol 转换
library(showtext)
font_add("Arial", regular = "/home/khchen/.fonts/ARIAL.TTF")
showtext_auto()
set.seed(25114)


# =========================================================
# 1. 设置工作路径 & 读入数据
# =========================================================
# ★ 修改: 路径改为实际 RDS 文件路径（请根据实际情况修改）
base_path <- "/home/khchen/Single_Cell_Analyse"
input_file <- file.path(base_path, "GSE268609_seurat_object.rds")
output_dir <- file.path(base_path, "Analysis_result")

input_file <- "/home/khchen/Single_Cell_Analyse/GSE268609_seurat_object.rds"
output_dir <- "/home/khchen/Single_Cell_Analyse/Analysis_result"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)

obj <- readRDS(input_file)

# 确认对象基本信息
cat("===== 对象确认 =====\n")
print(obj)
cat("\n元数据列名:\n")
print(colnames(obj@meta.data))
cat("\n前6个基因名:\n")
print(head(rownames(obj)))
cat("\n现有 Cluster 分布:\n")
print(table(obj@meta.data$Cluster))
cat("\n样本分布 (SampleNumber):\n")
print(table(obj@meta.data$SampleNumber))
cat("\n分组分布 (Group):\n")
print(table(obj@meta.data$Group))


# =========================================================
# 2. 建立 Ensembl ID ↔ Gene Symbol 映射表
# =========================================================
cat("\n===== 建立基因名映射表 =====\n")

# 先尝试联网，失败则自动切换离线模式
sym2ens <- tryCatch({
  
  cat("尝试连接 biomaRt...\n")
  mart <- useEnsembl(
    biomart = "ensembl",
    dataset = "hsapiens_gene_ensembl",
    mirror  = "useast"          # 备选: "www" / "asia" / "useast"
  )
  
  target_symbols <- c(
    "MBP","PLP1","MOG","MOBP","MAG",
    "PDGFRA","CSPG4","OLIG2","OLIG1",
    "GFAP","AQP4","ALDH1L1","SLC1A2","S100B",
    "CX3CR1","P2RY12","TMEM119","HEXB",
    "SNAP25","SYP","RBFOX3",
    "GAD1","GAD2","SLC32A1",
    "SLC17A7","SLC17A6","SATB2",
    "PROX1","CALB2",
    "PECAM1","FLT1","CLDN5",
    "PDGFRB","RGS5","ACTA2"
  )
  
  gene_map <- getBM(
    attributes = c("hgnc_symbol", "ensembl_gene_id"),
    filters    = "hgnc_symbol",
    values     = target_symbols,
    mart       = mart
  )
  
  gene_map <- gene_map[gene_map$ensembl_gene_id %in% rownames(obj), ]
  result   <- setNames(gene_map$ensembl_gene_id, gene_map$hgnc_symbol)
  cat("✓ biomaRt 联网成功，映射基因数:", length(result), "\n")
  result
  
}, error = function(e) {
  
  cat("✗ 联网失败（", conditionMessage(e), "），切换离线模式\n")
  
  # ---- 离线硬编码映射表 ----
  offline_map <- c(
    "MBP"="ENSG00000197971","PLP1"="ENSG00000123560",
    "MOG"="ENSG00000204655","MOBP"="ENSG00000168314",
    "MAG"="ENSG00000105695","PDGFRA"="ENSG00000134853",
    "OLIG2"="ENSG00000172116","OLIG1"="ENSG00000184221",
    "GFAP"="ENSG00000131095","AQP4"="ENSG00000171885",
    "ALDH1L1"="ENSG00000168291","SLC1A2"="ENSG00000115884",
    "S100B"="ENSG00000160307","CX3CR1"="ENSG00000168329",
    "P2RY12"="ENSG00000119888","TMEM119"="ENSG00000175592",
    "HEXB"="ENSG00000049860","SNAP25"="ENSG00000132639",
    "SYP"="ENSG00000102003","RBFOX3"="ENSG00000167281",
    "GAD1"="ENSG00000128683","GAD2"="ENSG00000136750",
    "SLC32A1"="ENSG00000101438","SLC17A7"="ENSG00000104888",
    "SLC17A6"="ENSG00000091664","SATB2"="ENSG00000119042",
    "PROX1"="ENSG00000143756","CALB2"="ENSG00000172137",
    "PECAM1"="ENSG00000261371","FLT1"="ENSG00000117399",
    "CLDN5"="ENSG00000184113","PDGFRB"="ENSG00000113721",
    "RGS5"="ENSG00000143248","ACTA2"="ENSG00000107796"
  )
  
  # 只保留数据集中实际存在的
  result <- offline_map[offline_map %in% rownames(obj)]
  cat("✓ 离线模式，映射基因数:", length(result), "\n")
  print(result)
  result
})

# 方法2: 备用——直接在数据集中搜索已知 Ensembl ID（离线）
# 如果 biomaRt 不可用，可手动提供映射，例如：
# sym2ens <- c(
#   "MBP"   = "ENSG00000197971",
#   "PLP1"  = "ENSG00000123560",
#   "GFAP"  = "ENSG00000131095",
#   "PDGFRA"= "ENSG00000134853",
#   ...
# )
# 然后过滤：sym2ens <- sym2ens[sym2ens %in% rownames(obj)]


# =========================================================
# 3. ★ 跳过重复的上游分析（已存在于 RDS 中）
#    仅做质控可视化确认，然后直接进行聚类
# =========================================================
cat("\n===== 已有预处理确认 =====\n")
cat("已有 reductions:", names(obj@reductions), "\n")
cat("已有 layers:", names(obj@assays$RNA@layers), "\n")
cat("percent.MT 范围:", range(obj@meta.data$percent.MT), "\n")
cat("HVGs 数量:", length(VariableFeatures(obj)), "\n")

# ★ 修改: 质控可视化 —— 使用已有的 percent.MT 列，分组改为 SampleNumber
# （因为元数据无 patient 列）
p_qc_before <- VlnPlot(
  obj,
  features = c("nFeature_RNA", "nCount_RNA", "percent.MT"),
  ncol = 3,
  pt.size = 0,          # 细胞数多，关闭点显示
  group.by = "SampleNumber"   # ★ 修改: patient → SampleNumber
) &
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10))

ggsave("QC_VlnPlot_before_filter.pdf", p_qc_before,
       device = cairo_pdf, width = 14, height = 5, dpi = 300)

# ★ 修改: 使用已有的 percent.MT 列进行筛选（列名大小写修正）
obj_filtered <- subset(
  obj,
  subset = nFeature_RNA > 200 &
           nFeature_RNA < 7000 &    # ★ 修改: 放宽上限（原数据 max ~5385，留余量）
           percent.MT < 10           # ★ 修改: percent.mt → percent.MT
)

cat("\n过滤后细胞数:", ncol(obj_filtered), "\n")
cat("过滤前细胞数:", ncol(obj), "\n")

p_qc_after <- VlnPlot(
  obj_filtered,
  features = c("nFeature_RNA", "nCount_RNA", "percent.MT"),
  ncol = 3,
  pt.size = 0,
  group.by = "SampleNumber"    # ★ 修改: patient → SampleNumber
) &
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10))

ggsave("QC_VlnPlot_after_filter.pdf", p_qc_after,
       device = cairo_pdf, width = 14, height = 5, dpi = 300)


# =========================================================
# 4. 重新聚类（基于已有的 PCA，无需重算）
# =========================================================
cat("\n===== 重新聚类（使用已有 PCA）=====\n")

dims_to_use <- 1:20

# ★ 修改: 直接从已有 pca 出发，无需重新 NormalizeData/ScaleData/RunPCA
obj_filtered <- FindNeighbors(obj_filtered, dims = dims_to_use, reduction = "pca")
obj_filtered <- FindClusters(obj_filtered, resolution = 0.3)

# 确认聚类结果
cat("新聚类 cluster 分布:\n")
print(table(obj_filtered$seurat_clusters))

# 可视化已有 UMAP（无需重新 RunUMAP，直接用现有的）
p_umap_cluster <- DimPlot(
  obj_filtered,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  label.size = 5
) +
  labs(title = "UMAP - Seurat Clusters (Re-clustered)") +
  theme_bw() +
  theme(
    text = element_text(family = "Arial", size = 22, face = "bold"),
    plot.title = element_text(hjust = 0.5),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  )

ggsave("UMAP_seurat_clusters.pdf", p_umap_cluster,
       device = cairo_pdf, width = 10, height = 8, dpi = 600)

# ★ 新增: 可视化已有 Cluster 注释（直接利用元数据中已有注释）
cat("\n已有 Cluster 注释分布:\n")
print(table(obj_filtered$Cluster))

p_umap_existing <- CellDimPlot(
  obj_filtered,
  group.by = "Cluster",         # ★ 使用已有的细胞类型注释列
  reduction = "umap",
  theme_use = "theme_blank",
  label = TRUE
)

ggsave("UMAP_existing_Cluster_annotation.pdf", p_umap_existing,
       device = cairo_pdf, width = 10, height = 8, dpi = 600)


# =========================================================
# 5. ★ Marker 基因 DotPlot
#    使用 Ensembl ID（数据中基因名格式）
#    优先使用 sym2ens 映射；如映射失败则直接使用 Ensembl ID
# =========================================================
cat("\n===== Marker 基因 DotPlot =====\n")

# ★ 修改: 定义脑细胞 marker（Ensembl ID 格式）
# 以下为常见脑细胞 marker 的 Ensembl ID，已根据 Human GRCh38 整理
# 请根据 sym2ens 映射结果进行核实和补充

brain_markers_ensembl <- list(
  # 少突胶质细胞（mOli / Oligodendrocytes）
  Oligodendrocytes = c(
    "ENSG00000197971",  # MBP
    "ENSG00000123560",  # PLP1
    "ENSG00000131095"   # GFAP（注意：也在星形胶质细胞中表达）
  ),
  # OPCs（少突胶质前体）
  OPCs = c(
    "ENSG00000134853",  # PDGFRA
    "ENSG00000172116"   # OLIG2
  ),
  # 星形胶质细胞（Astrocytes）
  Astrocytes = c(
    "ENSG00000131095",  # GFAP
    "ENSG00000171885",  # AQP4
    "ENSG00000115884"   # SLC1A2 (GLT1)
  ),
  # 微胶质细胞（Microglia）
  Microglia = c(
    "ENSG00000168329",  # CX3CR1
    "ENSG00000119888",  # P2RY12
    "ENSG00000175592"   # TMEM119
  ),
  # GABA 能神经元
  GABA_neurons = c(
    "ENSG00000128683",  # GAD1
    "ENSG00000136750"   # GAD2
  ),
  # 谷氨酸能神经元
  Glutamatergic = c(
    "ENSG00000104888",  # SLC17A7 (VGLUT1)
    "ENSG00000091664"   # SLC17A6 (VGLUT2)
  ),
  # 颗粒细胞 (mGC)
  GranuleCells = c(
    "ENSG00000143756"   # PROX1
  ),
  # 内皮细胞
  Endothelial = c(
    "ENSG00000261371",  # PECAM1 (CD31)
    "ENSG00000117399"   # FLT1 (VEGFR1)
  )
)

# 将列表展开为向量，并过滤出实际存在于数据集中的基因
all_markers_ensembl <- unlist(brain_markers_ensembl)
all_markers_ensembl <- unique(all_markers_ensembl)
markers_in_data <- all_markers_ensembl[all_markers_ensembl %in% rownames(obj_filtered)]

cat("Marker 基因总数:", length(all_markers_ensembl), "\n")
cat("在数据中找到:", length(markers_in_data), "\n")
cat("未找到的 Marker:\n")
print(setdiff(all_markers_ensembl, rownames(obj_filtered)))

# 如果 sym2ens 映射成功，用 Gene Symbol 作为图上的标签（可读性更好）
# 此处先用 Ensembl ID 绘图，后续可通过 scale_x_discrete 修改标签
dotplot_colors <- c("#4575b4","#abd9e9","#e0f3f8","#ffffbf","#fdae61","#d73027","#800026")

if (length(markers_in_data) > 0) {
  p_dot <- DotPlot(
    obj_filtered,
    features = markers_in_data,
    scale.by = "size",
    group.by = "seurat_clusters"
  ) +
    scale_color_gradientn(
      values = seq(0, 1, length.out = length(dotplot_colors)),
      colours = dotplot_colors
    ) +
    scale_size(range = c(1, 7)) +
    labs(title = "Brain Cell Marker Gene Expression by Cluster",
         x = "Marker Gene (Ensembl ID)",
         y = "Cluster") +
    theme_bw() +
    theme(
      text = element_text(family = "Arial", size = 22, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1,
                                 family = "Arial", size = 14, face = "bold",
                                 color = "black"),
      axis.text.y = element_text(family = "Arial", size = 19, face = "bold",
                                 color = "black"),
      legend.text = element_text(family = "Arial", size = 18, face = "bold"),
      legend.title = element_text(family = "Arial", size = 18, face = "bold"),
      plot.title = element_text(hjust = 0.5, family = "Arial", size = 24, face = "bold"),
      plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
    )
  
  print(p_dot)
  
  ggsave(
    filename = "Marker_DotPlot_BrainCells.pdf",
    plot = p_dot,
    device = cairo_pdf,
    width = 20,
    height = 8,
    dpi = 600
  )
} else {
  cat("警告: 没有 Marker 基因在数据中找到，请检查 Ensembl ID 是否正确\n")
}


# =========================================================
# 6. ★ 细胞注释（基于已有 Cluster 列 + 新聚类结果）
#    修改: 数据已有注释，直接使用；同时为新 cluster 提供注释框架
# =========================================================
cat("\n===== 细胞注释 =====\n")

# ★ 策略1: 直接使用已有的 Cluster 注释列（推荐）
# 检验报告中的 Cluster 列已包含: mOli, OPCs, Astrocytes, GABA_neurons, mGC 等
obj_filtered$cell_type <- obj_filtered$Cluster
cat("使用已有 Cluster 注释，细胞类型分布:\n")
print(table(obj_filtered$cell_type))

# ★ 策略2: 如需对新 seurat_clusters 进行注释，参照以下框架
# （根据 DotPlot 结果和脑细胞 marker 表达确定后填写）
# obj_filtered$major_cell_type <- dplyr::case_when(
#   obj_filtered$seurat_clusters %in% c("X") ~ "Oligodendrocytes",
#   obj_filtered$seurat_clusters %in% c("X") ~ "OPCs",
#   obj_filtered$seurat_clusters %in% c("X") ~ "Astrocytes",
#   obj_filtered$seurat_clusters %in% c("X") ~ "Microglia",
#   obj_filtered$seurat_clusters %in% c("X") ~ "GABA_neurons",
#   obj_filtered$seurat_clusters %in% c("X") ~ "Glutamatergic_neurons",
#   obj_filtered$seurat_clusters %in% c("X") ~ "GranuleCells",
#   obj_filtered$seurat_clusters %in% c("X") ~ "Endothelial",
#   TRUE ~ "Unknown"
# )
# obj_filtered$cell_type <- obj_filtered$major_cell_type


# =========================================================
# 7. UMAP 细胞类型注释图（使用已有 Cluster 注释）
# =========================================================
# ★ 统一配色方案（与原代码保持一致的标准色号）
std_colors <- c(
  "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C",
  "#FDBF6F", "#FF7F00", "#FB9A99", "#E31A1C",
  "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928","#000000"
)

# 获取细胞类型列表并分配颜色
cell_types <- unique(obj_filtered$cell_type)
cell_type_colors <- setNames(
  std_colors[seq_along(cell_types)],
  sort(cell_types)
)
print(cell_type_colors)

# 使用 SCP 的 CellDimPlot 绘制
cell_type_umap <- CellDimPlot(
  obj_filtered,
  group.by = "cell_type",
  reduction = "umap",
  theme_use = "theme_blank",
  label = TRUE
)

# 统一主题修改
cell_type_umap_styled <- cell_type_umap +
  theme_bw() +
  theme(
    text = element_text(family = "Arial", size = 22, face = "bold"),
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    panel.border = element_blank(),
    legend.title = element_text(family = "Arial", size = 22, face = "bold"),
    legend.text = element_text(family = "Arial", size = 20, face = "bold"),
    plot.title = element_text(hjust = 0.5, family = "Arial", size = 24, face = "bold"),
    plot.margin = margin(t = 20, r = 20, b = 20, l = 20)
  ) +
  labs(title = "Brain Cell Type Annotation (UMAP)")

print(cell_type_umap_styled)

ggsave(
  filename = "UMAP_cell_type_annotation.pdf",
  plot = cell_type_umap_styled,
  device = cairo_pdf,
  width = 12,
  height = 8,
  dpi = 600
)


# =========================================================
# 8. ★ 样本细胞组成图
#    修改: patient → SampleNumber（元数据中实际存在的列）
#    新增: 按 Group（YA/MCI/AD/HA）分面展示
# =========================================================
cat("\n===== 样本细胞组成图 =====\n")

# ★ 修改: 改为 SampleNumber（原代码用 patient，但该列不存在）
plot_data <- as.data.frame(
  table(obj_filtered@meta.data$SampleNumber,
        obj_filtered@meta.data$cell_type)
)
names(plot_data) <- c("SampleNumber", "CellType", "CellNumber")

# 添加 Group 信息（YA/MCI/AD/HA）以便分面
group_info <- unique(obj_filtered@meta.data[, c("SampleNumber", "Group")])
plot_data <- merge(plot_data, group_info, by = "SampleNumber", all.x = TRUE)

# 将 SampleNumber 转为有序因子
sample_order <- sort(unique(as.character(plot_data$SampleNumber)))
plot_data$SampleNumber <- factor(plot_data$SampleNumber, levels = sample_order)

# 按 Group 排序
group_order <- c("YA", "HA", "MCI", "AD")  # 疾病进展顺序
plot_data$Group <- factor(plot_data$Group,
                          levels = intersect(group_order, unique(plot_data$Group)))

# 绘图（按 Group 分面）
p_composition <- ggplot(plot_data, aes(x = SampleNumber, weight = CellNumber, fill = CellType)) +
  geom_bar(position = "fill", width = 0.75, linewidth = 0.8, colour = "#222222") +
  scale_fill_manual(values = cell_type_colors) +
  facet_grid(~ Group, scales = "free_x", space = "free_x") +  # ★ 新增: 按Group分面
  scale_y_continuous(labels = scales::percent_format()) +
  theme(
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "transparent", colour = NA),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.8),
    strip.background = element_rect(fill = "#e8e8e8", colour = "black"),
    strip.text = element_text(size = 14, face = "bold", family = "Arial"),
    axis.line = element_line(colour = "black"),
    axis.text.x = element_text(
      angle = 45, hjust = 1, vjust = 1,
      size = 12, face = "bold", colour = "black", family = "Arial"
    ),
    axis.text.y = element_text(size = 13, face = "bold", colour = "black", family = "Arial"),
    axis.title.x = element_text(size = 16, face = "bold", family = "Arial"),
    axis.title.y = element_text(size = 16, face = "bold", family = "Arial"),
    legend.title = element_text(size = 15, face = "bold", family = "Arial"),
    legend.text = element_text(size = 13, face = "bold", family = "Arial"),
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold", family = "Arial")
  ) +
  labs(
    y = "Cell Proportion",
    x = "Sample (SampleNumber)",    # ★ 修改: Patient → Sample
    fill = "Cell Type",
    title = "Cell Type Composition by Sample and Group"
  )

print(p_composition)

ggsave(
  filename = "sample_cell_composition_by_group.pdf",
  plot = p_composition,
  device = cairo_pdf,
  width = 16,
  height = 7,
  dpi = 600
)

# ★ 新增: 按 Group 汇总的组成图（YA/MCI/AD/HA 整体比较）
plot_data_group <- as.data.frame(
  table(obj_filtered@meta.data$Group,
        obj_filtered@meta.data$cell_type)
)
names(plot_data_group) <- c("Group", "CellType", "CellNumber")
plot_data_group$Group <- factor(plot_data_group$Group,
                                levels = intersect(group_order,
                                                   unique(plot_data_group$Group)))

p_composition_group <- ggplot(plot_data_group,
                              aes(x = Group, weight = CellNumber, fill = CellType)) +
  geom_bar(position = "fill", width = 0.6, linewidth = 0.8, colour = "#222222") +
  scale_fill_manual(values = cell_type_colors) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme(
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "transparent", colour = NA),
    axis.line = element_line(colour = "black"),
    axis.text.x = element_text(size = 16, face = "bold", colour = "black", family = "Arial"),
    axis.text.y = element_text(size = 14, face = "bold", colour = "black", family = "Arial"),
    axis.title = element_text(size = 18, face = "bold", family = "Arial"),
    legend.title = element_text(size = 16, face = "bold", family = "Arial"),
    legend.text = element_text(size = 14, face = "bold", family = "Arial"),
    plot.title = element_text(hjust = 0.5, size = 20, face = "bold", family = "Arial")
  ) +
  labs(
    y = "Cell Proportion",
    x = "Group (YA / HA / MCI / AD)",
    fill = "Cell Type",
    title = "Cell Type Composition by Disease Group"
  )

print(p_composition_group)

ggsave(
  filename = "group_cell_composition.pdf",
  plot = p_composition_group,
  device = cairo_pdf,
  width = 10,
  height = 7,
  dpi = 600
)


# =========================================================
# 9. ★ 新增: Neurogenic / Latent_Time 相关可视化
#    （利用元数据中已有的 Neurogenic、Latent_Time、Velo_UMAP 列）
# =========================================================
cat("\n===== Neurogenic & Latent Time 可视化 =====\n")

# 9.1 Neurogenic 分布
if ("Neurogenic" %in% colnames(obj_filtered@meta.data)) {
  cat("Neurogenic 分布:\n")
  print(table(obj_filtered@meta.data$Neurogenic))
  
  p_neurogenic <- CellDimPlot(
    obj_filtered,
    group.by = "Neurogenic",
    reduction = "umap",
    theme_use = "theme_blank",
    label = TRUE
  ) +
    labs(title = "Neurogenic Status on UMAP")
  
  ggsave("UMAP_Neurogenic.pdf", p_neurogenic,
         device = cairo_pdf, width = 10, height = 8, dpi = 600)
}

# 9.2 Latent Time 可视化（仅对有 Latent_Time 的细胞）
if ("Latent_Time" %in% colnames(obj_filtered@meta.data)) {
  n_with_latent <- sum(!is.na(obj_filtered@meta.data$Latent_Time))
  cat("含 Latent_Time 的细胞数:", n_with_latent, "\n")
  
  if (n_with_latent > 0) {
    p_latent <- FeaturePlot(
      obj_filtered,
      features = "Latent_Time",
      reduction = "umap",
      order = TRUE
    ) +
      scale_color_gradientn(
        colors = c("#4575b4", "#e0f3f8", "#fdae61", "#d73027"),
        na.value = "grey85"
      ) +
      labs(title = "RNA Velocity Latent Time") +
      theme_bw() +
      theme(
        text = element_text(family = "Arial", size = 18, face = "bold"),
        plot.title = element_text(hjust = 0.5),
        axis.text = element_blank(),
        axis.ticks = element_blank()
      )
    
    ggsave("UMAP_Latent_Time.pdf", p_latent,
           device = cairo_pdf, width = 10, height = 8, dpi = 600)
  }
}


# =========================================================
# 10. ★ 新增: Group 比较 UMAP（YA vs MCI vs AD vs HA）
# =========================================================
p_umap_group <- DimPlot(
  obj_filtered,
  reduction = "umap",
  group.by = "Group",
  split.by = "Group",
  ncol = 2,
  pt.size = 0.1
) +
  labs(title = "UMAP by Disease Group") +
  theme_bw() +
  theme(
    text = element_text(family = "Arial", size = 18, face = "bold"),
    plot.title = element_text(hjust = 0.5, size = 22),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    strip.text = element_text(size = 16, face = "bold")
  )

ggsave("UMAP_split_by_Group.pdf", p_umap_group,
       device = cairo_pdf, width = 16, height = 12, dpi = 600)


# =========================================================
# 11. 保存处理后的 RDS
# =========================================================
cat("\n===== 保存结果 =====\n")
saveRDS(obj_filtered, file = "brain_singlecell_annotated.rds")
cat("已保存:", file.path(output_dir, "brain_singlecell_annotated.rds"), "\n")
cat("\n===== 分析完成 =====\n")
cat("输出文件列表:\n")
cat("  - QC_VlnPlot_before_filter.pdf\n")
cat("  - QC_VlnPlot_after_filter.pdf\n")
cat("  - UMAP_seurat_clusters.pdf\n")
cat("  - UMAP_existing_Cluster_annotation.pdf\n")
cat("  - Marker_DotPlot_BrainCells.pdf\n")
cat("  - UMAP_cell_type_annotation.pdf\n")
cat("  - sample_cell_composition_by_group.pdf\n")
cat("  - group_cell_composition.pdf\n")
cat("  - UMAP_Neurogenic.pdf\n")
cat("  - UMAP_Latent_Time.pdf\n")
cat("  - UMAP_split_by_Group.pdf\n")
cat("  - brain_singlecell_annotated.rds\n")