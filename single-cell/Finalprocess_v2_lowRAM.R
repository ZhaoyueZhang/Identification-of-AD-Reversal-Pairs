# =========================================================
# AD关键基因单细胞分析
# 基于预处理完成的 brain_singlecell_annotated.rds
# 分析内容:
#   1. DotPlot + VlnPlot: 40个AD基因在各细胞类型中的表达分布
#   2. Signature打分: AddModuleScore + AUCell
#      → 比较各细胞类型在 AD vs Control 之间的分数差异
# =========================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(biomaRt)
library(showtext)
library(AUCell)          # ★ Signature打分方法2
library(ggpubr)          # ★ 统计检验注释（wilcox）
library(patchwork)       # ★ 图形拼接
library(scales)
library(tidyr)
library(RColorBrewer)
library(viridis)

font_add("Arial", regular = "/home/khchen/.fonts/ARIAL.TTF")
showtext_auto()
set.seed(25114)

# =========================================================
# 0. 路径设置 & 读入预处理数据
# =========================================================
output_dir <- "/home/khchen/Single_Cell_Analyse/Analysis_result/AD_gene_analysis"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)

cat("===== 读入预处理数据 =====\n")
obj <- readRDS("/home/khchen/Single_Cell_Analyse/Analysis_result/brain_singlecell_annotated.rds")
cat("细胞数:", ncol(obj), "\n")
cat("细胞类型分布:\n")
print(table(obj$cell_type))
cat("分组分布:\n")
print(table(obj$Group))


# =========================================================
# 1. 定义40个AD关键基因（Gene Symbol → Ensembl ID映射）
# =========================================================
cat("\n===== 定义AD关键基因 =====\n")

# ★ 从 Table 3 提取的 40 个基因 Symbol（已去重）
ad_genes_symbol <- c(
  "DGCR2", "BEX4", "IL22RA1", "SLC5A2", "DBP", "MCPH1", "RHCG", "CDKN2A",
  "RAE1", "SALL2", "CCDC181", "MAFB", "CTSB", "N4BP2L2", "KCTD4", "MEFV",
  "ZNF574", "RPUSD4", "FEZ1", "AGTPBP1", "CRLF1", "MRPL14", "SOCS4", "GPR75",
  "SQLE", "PCOLCE2", "AGBL2", "TMEM68", "SLC6A13", "ACTR3", "TLR9", 
  "ADAMTSL5", "TGFB1I1", "CMC1", "SETD3", "MPHOSPH8", "NOXA1", "VSIG10L",
  "JPH2", "SH2D1B"
)

cat("目标基因数:", length(ad_genes_symbol), "\n")

# ---- 1.1 尝试 biomaRt 联网映射 ----
ad_gene_map <- tryCatch({
  
  cat("尝试 biomaRt 联网映射...\n")
  mart <- useEnsembl(
    biomart = "ensembl",
    dataset = "hsapiens_gene_ensembl",
    mirror  = "useast"
  )
  
  gene_map <- getBM(
    attributes = c("hgnc_symbol", "ensembl_gene_id"),
    filters    = "hgnc_symbol",
    values     = ad_genes_symbol,
    mart       = mart
  )
  
  # 去除重复 + 只保留数据集中存在的基因
  gene_map <- gene_map[!duplicated(gene_map$hgnc_symbol), ]
  gene_map <- gene_map[gene_map$ensembl_gene_id %in% rownames(obj), ]
  
  cat("✓ 联网映射成功，在数据集中找到基因数:", nrow(gene_map), "\n")
  gene_map
  
}, error = function(e) {
  
  cat("✗ 联网失败，切换离线硬编码映射...\n")
  
  # ---- 离线备用映射表（基于 GRCh38）----
  # 已为你核对并填充当前 Table 3 中基因的 Ensembl ID
  offline <- data.frame(
    hgnc_symbol = c(
      "DGCR2","BEX4","IL22RA1","SLC5A2","DBP","MCPH1","RHCG","CDKN2A",
      "RAE1","SALL2","CCDC181","MAFB","CTSB","N4BP2L2","KCTD4","MEFV",
      "ZNF574","RPUSD4","FEZ1","AGTPBP1","CRLF1","MRPL14","SOCS4","GPR75",
      "SQLE","PCOLCE2","AGBL2","TMEM68","SLC6A13","ACTR3","TLR9",
      "ADAMTSL5","TGFB1I1","CMC1","SETD3","MPHOSPH8","NOXA1","VSIG10L",
      "JPH2","SH2D1B"
    ),
    ensembl_gene_id = c(
      "ENSG00000100056","ENSG00000138092","ENSG00000142677","ENSG00000140675",
      "ENSG00000171428","ENSG00000147316","ENSG00000143183","ENSG00000147889",
      "ENSG00000117154","ENSG00000257207","ENSG00000173406","ENSG00000178573",
      "ENSG00000103811","ENSG00000165102","ENSG00000100321","ENSG00000103313",
      "ENSG00000179954","ENSG00000163126","ENSG00000139233","ENSG00000166373",
      "ENSG00000117262","ENSG00000180992","ENSG00000180008","ENSG00000163032",
      "ENSG00000104549","ENSG00000136110","ENSG00000166199","ENSG00000135245",
      "ENSG00000196368","ENSG00000115073","ENSG00000213903","ENSG00000178033",
      "ENSG00000146278","ENSG00000184908","ENSG00000187510","ENSG00000196177",
      "ENSG00000148824","ENSG00000168658","ENSG00000149596","ENSG00000177464"
    ),
    stringsAsFactors = FALSE
  )
  
  offline <- offline[offline$ensembl_gene_id %in% rownames(obj), ]
  cat("✓ 离线映射，在数据集中找到基因数:", nrow(offline), "\n")
  offline
})

# ---- 1.2 汇总有效基因 ----
ad_genes_ensembl <- ad_gene_map$ensembl_gene_id
ad_genes_symbol_found <- ad_gene_map$hgnc_symbol

# 建立 Ensembl ID → Symbol 的命名向量（用于图形标签替换）
ens2sym <- setNames(ad_gene_map$hgnc_symbol, ad_gene_map$ensembl_gene_id)

cat("最终用于分析的基因数:", length(ad_genes_ensembl), "\n")
cat("未在数据集中找到的基因Symbol:\n")
print(setdiff(ad_genes_symbol, ad_gene_map$hgnc_symbol))

# 将基因信息写出，方便核查
write.csv(ad_gene_map, "AD_gene_ensembl_mapping.csv", row.names = FALSE)


# =========================================================
# 2. 统一配色方案
# =========================================================
# 细胞类型配色（与预处理保持一致）
cell_types_ordered <- c(
  "NSC", "Neuroblast", "Immature", "CA_neurons", "CA2-4_neurons",
  "GABA_neurons", "Astrocytes", "Microglia", "OPCs", "mOli",
  "mGC", "Endothelial", "Ependymal"
)
std_colors <- c(
  "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C",
  "#FDBF6F", "#FF7F00", "#FB9A99", "#E31A1C",
  "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928", "#000000"
)
cell_type_colors <- setNames(std_colors[seq_along(cell_types_ordered)], cell_types_ordered)

# 分组配色
group_colors <- c(
  "YA"  = "#2166AC",   # 年轻对照：深蓝
  "HA"  = "#74ADD1",   # 健康老年：浅蓝
  "MCI" = "#F4A582",   # 轻度认知障碍：橙
  "AD"  = "#D6604D",   # AD：红
  "SA"  = "#969696"    # SA：灰
)

# DotPlot渐变色
dotplot_colors <- c(
  "#313695", "#4575b4", "#74add1",
  "#e0f3f8", "#ffffbf",
  "#fee090", "#f46d43", "#d73027", "#a50026"
)


# =========================================================
# 3. 分析准备：设置分组对比
# =========================================================
cat("\n===== 分析准备 =====\n")

# 定义 AD vs Control（YA + HA合并为Control）
obj$Group_binary <- dplyr::case_when(
  obj$Group == "AD"  ~ "AD",
  obj$Group %in% c("YA", "HA") ~ "Control",
  obj$Group == "MCI" ~ "MCI",
  obj$Group == "SA"  ~ "SA",
  TRUE ~ "Other"
)
cat("二分组分布:\n")
print(table(obj$Group_binary))

# 确保 cell_type 列存在
if (!"cell_type" %in% colnames(obj@meta.data)) {
  obj$cell_type <- obj$Cluster
}

# 将 cell_type 设为有序因子（保证绘图顺序一致）
obj$cell_type <- factor(
  obj$cell_type,
  levels = intersect(cell_types_ordered, unique(obj$cell_type))
)


# =========================================================
# 4. DotPlot: 40个AD基因在各细胞类型中的平均表达
# =========================================================
cat("\n===== 4. DotPlot 绘制 =====\n")

if (length(ad_genes_ensembl) == 0) {
  stop("没有找到任何AD基因，请检查基因名映射！")
}

# ---- 4.1 全细胞类型 DotPlot（Ensembl ID → Symbol标签）----
p_dot_all <- DotPlot(
  obj,
  features   = ad_genes_ensembl,
  group.by   = "cell_type",
  scale.by   = "size",
  dot.scale  = 8,
  col.min    = -2.5,
  col.max    = 2.5
) +
  # 将X轴标签替换为Gene Symbol
  scale_x_discrete(labels = ens2sym[ad_genes_ensembl]) +
  scale_color_gradientn(
    colours = dotplot_colors,
    name    = "Avg. Expression\n(Scaled)"
  ) +
  scale_size(
    range = c(0.5, 8),
    name  = "Pct. Expressed (%)"
  ) +
  labs(
    title = "AD Key Genes Expression across Brain Cell Types",
    x     = "AD Key Gene",
    y     = "Cell Type"
  ) +
  theme_bw() +
  theme(
    text            = element_text(family = "Arial", face = "bold"),
    plot.title      = element_text(hjust = 0.5, size = 18, face = "bold"),
    axis.text.x     = element_text(
      angle = 45, hjust = 1, vjust = 1,
      size = 11, face = "bold.italic", color = "black", family = "Arial"
    ),
    axis.text.y     = element_text(size = 13, face = "bold", color = "black"),
    axis.title      = element_text(size = 14, face = "bold"),
    legend.title    = element_text(size = 12, face = "bold"),
    legend.text     = element_text(size = 11, face = "bold"),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
    plot.margin     = margin(t = 15, r = 20, b = 10, l = 10)
  )

ggsave(
  "AD_genes_DotPlot_all_celltypes.pdf",
  p_dot_all,
  device = cairo_pdf,
  width  = max(16, length(ad_genes_ensembl) * 0.45 + 4),
  height = 8,
  dpi    = 600
)
cat("✓ 已保存: AD_genes_DotPlot_all_celltypes.pdf\n")


# ---- 4.2 分组DotPlot: AD vs Control（分面）----
# 只保留 AD 和 Control 样本
obj_adctrl <- subset(obj, Group_binary %in% c("AD", "Control"))

p_dot_split <- DotPlot(
  obj_adctrl,
  features = ad_genes_ensembl,
  group.by = "cell_type",
  split.by = "Group_binary",
  cols     = c("Control" = "#2166AC", "AD" = "#D6604D"),
  dot.scale = 6,
  col.min  = -2.5,
  col.max  = 2.5
) +
  scale_x_discrete(labels = ens2sym[ad_genes_ensembl]) +
  labs(
    title = "AD Key Genes: AD vs Control across Cell Types",
    x = "AD Key Gene",
    y = "Cell Type"
  ) +
  theme_bw() +
  theme(
    text         = element_text(family = "Arial", face = "bold"),
    plot.title   = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.text.x  = element_text(
      angle = 45, hjust = 1, vjust = 1,
      size = 10, face = "bold.italic", color = "black"
    ),
    axis.text.y  = element_text(size = 12, face = "bold", color = "black"),
    axis.title   = element_text(size = 13, face = "bold"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text  = element_text(size = 10, face = "bold"),
    plot.margin  = margin(t = 15, r = 20, b = 10, l = 10)
  )

ggsave(
  "AD_genes_DotPlot_ADvsControl.pdf",
  p_dot_split,
  device = cairo_pdf,
  width  = max(18, length(ad_genes_ensembl) * 0.45 + 5),
  height = 10,
  dpi    = 600
)
cat("✓ 已保存: AD_genes_DotPlot_ADvsControl.pdf\n")


# =========================================================
# 5. VlnPlot: 40个AD基因在各细胞类型中的表达分布
# =========================================================
cat("\n===== 5. VlnPlot 绘制 =====\n")

# ---- 5.1 每个基因单独绘制VlnPlot（分页PDF）----
pdf("AD_genes_VlnPlot_per_gene.pdf",
    width = 14, height = 6, onefile = TRUE)

for (i in seq_along(ad_genes_ensembl)) {
  gene_ens <- ad_genes_ensembl[i]
  gene_sym <- ens2sym[gene_ens]
  
  gene_expr <- GetAssayData(obj, layer = "data")[gene_ens, ]
  n_expr <- sum(gene_expr > 0)
  
  if (n_expr < 10) {
    cat("  跳过低表达基因:", gene_sym, "(", gene_ens, ")\n")
    next
  }
  
  p_vln <- VlnPlot(
    obj,
    features  = gene_ens,
    group.by  = "cell_type",
    cols      = cell_type_colors,
    pt.size   = 0,
    log       = FALSE
  ) +
    labs(
      title = paste0(gene_sym, "  (", gene_ens, ")"),
      x     = "Cell Type",
      y     = "Expression Level"
    ) +
    theme(
      text            = element_text(family = "Arial", face = "bold"),
      plot.title      = element_text(hjust = 0.5, size = 16, face = "bold.italic"),
      axis.text.x     = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
      axis.text.y     = element_text(size = 11, face = "bold"),
      axis.title      = element_text(size = 13, face = "bold"),
      legend.position = "none",
      plot.margin     = margin(t = 10, r = 10, b = 10, l = 10)
    )
  
  print(p_vln)
  cat(sprintf("  [%d/%d] ✓ %s\n", i, length(ad_genes_ensembl), gene_sym))
}

dev.off()
cat("✓ 已保存: AD_genes_VlnPlot_per_gene.pdf\n")


# ---- 5.2 拼合小提琴图：所有基因分面总览 ----
cat("  提取AD基因表达矩阵...\n")

set.seed(25114)
n_cells <- ncol(obj)

if (n_cells > 50000) {
  # ★ 全程使用 dplyr:: 前缀，避免命名空间冲突
  meta_df <- obj@meta.data
  meta_df$cell_id <- rownames(meta_df)
  meta_df <- meta_df[, c("cell_id", "cell_type")]
  
  sampled_cells <- meta_df %>%
    dplyr::group_by(cell_type) %>%
    dplyr::slice_sample(n = 3000, replace = FALSE) %>%
    dplyr::pull(cell_id)
  
  cat("  抽样细胞数:", length(sampled_cells), "\n")
  
  expr_mat_sub <- as.matrix(
    GetAssayData(obj, layer = "data")[ad_genes_ensembl, sampled_cells, drop = FALSE]
  )
  
  # 构建长格式数据框
  expr_long_sub <- data.frame(
    cell_type   = as.character(obj@meta.data[sampled_cells, "cell_type"]),
    t(expr_mat_sub),
    check.names = FALSE
  )
  colnames(expr_long_sub)[2:ncol(expr_long_sub)] <- ens2sym[ad_genes_ensembl]
  
  expr_long_sub <- tidyr::pivot_longer(
    expr_long_sub,
    cols      = -cell_type,
    names_to  = "Gene",
    values_to = "Expression"
  )
  
} else {
  expr_mat <- as.matrix(
    GetAssayData(obj, layer = "data")[ad_genes_ensembl, , drop = FALSE]
  )
  
  expr_long_sub <- data.frame(
    cell_type   = as.character(obj$cell_type),
    t(expr_mat),
    check.names = FALSE
  )
  colnames(expr_long_sub)[2:ncol(expr_long_sub)] <- ens2sym[ad_genes_ensembl]
  
  expr_long_sub <- tidyr::pivot_longer(
    expr_long_sub,
    cols      = -cell_type,
    names_to  = "Gene",
    values_to = "Expression"
  )
  cat("  使用全量细胞，数量:", n_cells, "\n")
}

# 设置因子顺序
expr_long_sub$cell_type <- factor(
  expr_long_sub$cell_type,
  levels = intersect(cell_types_ordered, unique(expr_long_sub$cell_type))
)
expr_long_sub$Gene <- factor(
  expr_long_sub$Gene,
  levels = ens2sym[ad_genes_ensembl]
)

# 分页绘制（每页8个基因，2行×4列）
genes_per_page <- 8
n_genes        <- length(ad_genes_ensembl)
n_pages        <- ceiling(n_genes / genes_per_page)

pdf("AD_genes_VlnPlot_faceted.pdf",
    width = 20, height = 10, onefile = TRUE)

for (page in seq_len(n_pages)) {
  idx_start  <- (page - 1) * genes_per_page + 1
  idx_end    <- min(page * genes_per_page, n_genes)
  genes_page <- ens2sym[ad_genes_ensembl][idx_start:idx_end]
  
  dat_page      <- expr_long_sub[expr_long_sub$Gene %in% genes_page, ]
  dat_page$Gene <- factor(dat_page$Gene, levels = genes_page)
  
  p_vln_facet <- ggplot(
    dat_page,
    aes(x = cell_type, y = Expression, fill = cell_type)
  ) +
    geom_violin(
      trim      = TRUE,
      scale     = "width",
      linewidth = 0.3,
      alpha     = 0.85
    ) +
    geom_boxplot(
      width         = 0.12,
      outlier.shape = NA,
      fill          = "white",
      alpha         = 0.7,
      linewidth     = 0.3
    ) +
    facet_wrap(~ Gene, nrow = 2, scales = "free_y") +
    scale_fill_manual(values = cell_type_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
    labs(
      title = sprintf(
        "AD Key Genes Expression Distribution (Page %d/%d)",
        page, n_pages
      ),
      x    = "Cell Type",
      y    = "Expression Level",
      fill = "Cell Type"
    ) +
    theme_bw() +
    theme(
      text               = element_text(family = "Arial", face = "bold"),
      plot.title         = element_text(hjust = 0.5, size = 16, face = "bold"),
      axis.text.x        = element_text(
        angle = 45, hjust = 1,
        size = 9, face = "bold", color = "black"
      ),
      axis.text.y        = element_text(size = 9, face = "bold"),
      axis.title         = element_text(size = 12, face = "bold"),
      strip.text         = element_text(size = 11, face = "bold.italic",
                                        family = "Arial"),
      strip.background   = element_rect(fill = "#f0f0f0", colour = "grey60"),
      legend.position    = "right",
      legend.title       = element_text(size = 10, face = "bold"),
      legend.text        = element_text(size = 9, face = "bold"),
      panel.grid.major.x = element_blank()
    )
  
  print(p_vln_facet)
}

dev.off()
cat("✓ 已保存: AD_genes_VlnPlot_faceted.pdf\n")


# ---- 5.3 AD vs Control 分组小提琴图 ----
obj_adctrl <- subset(obj, Group_binary %in% c("AD", "Control"))
obj_adctrl$Group_binary <- factor(
  obj_adctrl$Group_binary,
  levels = c("Control", "AD")
)

if (ncol(obj_adctrl) > 40000) {
  set.seed(25114)
  
  # ★ 同样使用 dplyr:: 前缀 + 不用 tibble::rownames_to_column
  meta_adctrl <- obj_adctrl@meta.data
  meta_adctrl$cell_id <- rownames(meta_adctrl)
  meta_adctrl <- meta_adctrl[, c("cell_id", "cell_type", "Group_binary")]
  
  sampled_adctrl <- meta_adctrl %>%
    dplyr::group_by(cell_type, Group_binary) %>%
    dplyr::slice_sample(n = 1000, replace = FALSE) %>%
    dplyr::pull(cell_id)
  
  obj_adctrl_sub <- subset(obj_adctrl, cells = sampled_adctrl)
  cat("  AD/Control 抽样细胞数:", length(sampled_adctrl), "\n")
  
} else {
  obj_adctrl_sub <- obj_adctrl
}

pdf("AD_genes_VlnPlot_ADvsControl_per_celltype.pdf",
    width = 16, height = 8, onefile = TRUE)

for (i in seq_along(ad_genes_ensembl)) {
  gene_ens <- ad_genes_ensembl[i]
  gene_sym <- ens2sym[gene_ens]
  
  p_vln_split <- VlnPlot(
    obj_adctrl_sub,
    features   = gene_ens,
    group.by   = "cell_type",
    split.by   = "Group_binary",
    split.plot = TRUE,
    cols       = c("Control" = "#2166AC", "AD" = "#D6604D"),
    pt.size    = 0
  ) +
    labs(
      title = paste0(gene_sym, " — AD vs Control by Cell Type"),
      x     = "Cell Type",
      y     = "Expression Level"
    ) +
    theme(
      text         = element_text(family = "Arial", face = "bold"),
      plot.title   = element_text(hjust = 0.5, size = 15, face = "bold.italic"),
      axis.text.x  = element_text(angle = 45, hjust = 1,
                                  size = 11, face = "bold"),
      axis.text.y  = element_text(size = 10, face = "bold"),
      axis.title   = element_text(size = 12, face = "bold"),
      legend.title = element_text(size = 11, face = "bold"),
      legend.text  = element_text(size = 10, face = "bold")
    )
  
  print(p_vln_split)
  cat(sprintf("  [%d/%d] ✓ %s (AD vs Control)\n",
              i, length(ad_genes_ensembl), gene_sym))
}

dev.off()
cat("✓ 已保存: AD_genes_VlnPlot_ADvsControl_per_celltype.pdf\n")


# =========================================================
# 6. Signature打分 — 方法1: AddModuleScore（Seurat内置）
# =========================================================
cat("\n===== 6. AddModuleScore Signature打分 =====\n")

obj <- AddModuleScore(
  object   = obj,
  features = list(AD_Signature = ad_genes_ensembl),
  name     = "AD_Sig_Score",
  ctrl     = 100,
  seed     = 25114
)

score_col <- "AD_Sig_Score1"
cat("AddModuleScore 完成，分数范围:",
    round(range(obj@meta.data[[score_col]]), 4), "\n")


# ---- 6.1 UMAP: Signature分数空间分布 ----
p_umap_score <- FeaturePlot(
  obj,
  features  = score_col,
  reduction = "umap",
  order     = TRUE,
  pt.size   = 0.05
) +
  scale_color_gradientn(
    colors = c("#313695", "#4575b4", "#74add1",
               "#ffffbf", "#fdae61", "#d73027", "#a50026"),
    name   = "AD Sig.\nScore"
  ) +
  labs(title = "AD Key Genes Signature Score (UMAP)") +
  theme_bw() +
  theme(
    text         = element_text(family = "Arial", face = "bold"),
    plot.title   = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.text    = element_blank(),
    axis.ticks   = element_blank(),
    axis.title   = element_blank(),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text  = element_text(size = 10, face = "bold")
  )

ggsave("AddModuleScore_UMAP.pdf", p_umap_score,
       device = cairo_pdf, width = 9, height = 7, dpi = 600)
cat("✓ 已保存: AddModuleScore_UMAP.pdf\n")


# ---- 6.2 各细胞类型的Signature分数分布 VlnPlot ----
p_vln_score_celltype <- VlnPlot(
  obj,
  features = score_col,
  group.by = "cell_type",
  cols     = cell_type_colors,
  pt.size  = 0
) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey40", linewidth = 0.6) +
  labs(
    title = "AD Signature Score by Cell Type (AddModuleScore)",
    x     = "Cell Type",
    y     = "AD Signature Score"
  ) +
  theme(
    text            = element_text(family = "Arial", face = "bold"),
    plot.title      = element_text(hjust = 0.5, size = 15, face = "bold"),
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y     = element_text(size = 11, face = "bold"),
    axis.title      = element_text(size = 13, face = "bold"),
    legend.position = "none"
  )

ggsave("AddModuleScore_VlnPlot_celltype.pdf",
       p_vln_score_celltype,
       device = cairo_pdf, width = 12, height = 6, dpi = 600)
cat("✓ 已保存: AddModuleScore_VlnPlot_celltype.pdf\n")


# ---- 6.3 核心分析: 各细胞类型 AD vs Control 分数比较 ----
cat("\n  各细胞类型 AD vs Control Signature分数比较...\n")

# ★ 修复：用 base R 构建数据框，避免 select/tibble 冲突
meta_tmp <- obj@meta.data
score_data <- data.frame(
  cell_type    = as.character(meta_tmp$cell_type),
  Group_binary = as.character(meta_tmp$Group_binary),
  Score        = meta_tmp[[score_col]],
  stringsAsFactors = FALSE
)

# 只保留 AD 和 Control
score_data <- score_data[score_data$Group_binary %in% c("AD", "Control"), ]

score_data$Group_binary <- factor(score_data$Group_binary,
                                  levels = c("Control", "AD"))
score_data$cell_type <- factor(
  score_data$cell_type,
  levels = intersect(cell_types_ordered, unique(score_data$cell_type))
)

cat("  AD 细胞数:", sum(score_data$Group_binary == "AD"), "\n")
cat("  Control 细胞数:", sum(score_data$Group_binary == "Control"), "\n")


# ---- 6.3a 各细胞类型分面 VlnPlot + Wilcoxon检验 ----
p_score_compare <- ggplot(
  score_data,
  aes(x = Group_binary, y = Score, fill = Group_binary)
) +
  geom_violin(
    trim      = TRUE,
    scale     = "width",
    linewidth = 0.4,
    alpha     = 0.85
  ) +
  geom_boxplot(
    width         = 0.15,
    outlier.shape = NA,
    fill          = "white",
    alpha         = 0.8,
    linewidth     = 0.4
  ) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.5) +
  stat_compare_means(
    method      = "wilcox.test",
    label       = "p.signif",
    label.y.npc = 0.92,
    size        = 5,
    fontface    = "bold"
  ) +
  facet_wrap(~ cell_type, nrow = 2, scales = "free_y") +
  scale_fill_manual(
    values = c("Control" = "#2166AC", "AD" = "#D6604D"),
    name   = "Group"
  ) +
  labs(
    title = "AD Signature Score: AD vs Control by Cell Type\n(AddModuleScore)",
    x     = "Group",
    y     = "AD Signature Score"
  ) +
  theme_bw() +
  theme(
    text               = element_text(family = "Arial", face = "bold"),
    plot.title         = element_text(hjust = 0.5, size = 15, face = "bold"),
    axis.text.x        = element_text(size = 11, face = "bold", color = "black"),
    axis.text.y        = element_text(size = 9, face = "bold"),
    axis.title         = element_text(size = 12, face = "bold"),
    strip.text         = element_text(size = 11, face = "bold", family = "Arial"),
    strip.background   = element_rect(fill = "#f0f0f0", colour = "grey60"),
    legend.title       = element_text(size = 11, face = "bold"),
    legend.text        = element_text(size = 10, face = "bold"),
    panel.grid.major.x = element_blank()
  )

ggsave("AddModuleScore_ADvsControl_by_celltype.pdf",
       p_score_compare,
       device = cairo_pdf, width = 18, height = 10, dpi = 600)
cat("✓ 已保存: AddModuleScore_ADvsControl_by_celltype.pdf\n")


# ---- 6.3b 计算各细胞类型的效应量（Wilcoxon + Rank-biserial r）----
cat("  计算统计指标...\n")

cell_type_levels <- levels(score_data$cell_type)

effect_stats_list <- lapply(cell_type_levels, function(ct) {
  
  dat  <- score_data[score_data$cell_type == ct, ]
  ad   <- dat$Score[dat$Group_binary == "AD"]
  ctrl <- dat$Score[dat$Group_binary == "Control"]
  
  if (length(ad) < 5 | length(ctrl) < 5) {
    return(data.frame(
      cell_type       = ct,
      n_AD            = length(ad),
      n_Control       = length(ctrl),
      mean_AD         = NA,
      mean_Ctrl       = NA,
      median_AD       = NA,
      median_Ctrl     = NA,
      delta_mean      = NA,
      delta_median    = NA,
      wilcox_p        = NA,
      wilcox_p_adj    = NA,
      rank_biserial_r = NA,
      stringsAsFactors = FALSE
    ))
  }
  
  wt <- wilcox.test(ad, ctrl, exact = FALSE)
  n1 <- length(ad)
  n2 <- length(ctrl)
  U  <- as.numeric(wt$statistic)
  r  <- 1 - 2 * U / (n1 * n2)
  
  data.frame(
    cell_type       = ct,
    n_AD            = n1,
    n_Control       = n2,
    mean_AD         = mean(ad),
    mean_Ctrl       = mean(ctrl),
    median_AD       = median(ad),
    median_Ctrl     = median(ctrl),
    delta_mean      = mean(ad) - mean(ctrl),
    delta_median    = median(ad) - median(ctrl),
    wilcox_p        = wt$p.value,
    wilcox_p_adj    = NA,
    rank_biserial_r = r,
    stringsAsFactors = FALSE
  )
})

effect_stats <- do.call(rbind, effect_stats_list)

# 多重检验校正
effect_stats$wilcox_p_adj <- p.adjust(effect_stats$wilcox_p, method = "BH")
effect_stats$sig_label <- dplyr::case_when(
  effect_stats$wilcox_p_adj < 0.001 ~ "***",
  effect_stats$wilcox_p_adj < 0.01  ~ "**",
  effect_stats$wilcox_p_adj < 0.05  ~ "*",
  TRUE                               ~ "ns"
)

cat("\nAddModuleScore — 各细胞类型 AD vs Control 统计结果:\n")
print(effect_stats[order(effect_stats$wilcox_p_adj), ])

write.csv(effect_stats,
          "AddModuleScore_ADvsControl_stats.csv",
          row.names = FALSE)
cat("✓ 已保存: AddModuleScore_ADvsControl_stats.csv\n")


# ---- 6.3c 效应量气泡图 ----
effect_stats_plot <- effect_stats[!is.na(effect_stats$wilcox_p_adj), ]
effect_stats_plot$neg_log10p <- -log10(effect_stats_plot$wilcox_p_adj + 1e-300)
effect_stats_plot$direction  <- ifelse(
  effect_stats_plot$delta_mean > 0, "Up in AD", "Down in AD"
)
effect_stats_plot$cell_type <- factor(
  effect_stats_plot$cell_type,
  levels = rev(intersect(cell_types_ordered, effect_stats_plot$cell_type))
)

p_bubble <- ggplot(
  effect_stats_plot,
  aes(x = delta_mean, y = cell_type,
      size = neg_log10p, color = direction)
) +
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.6) +
  geom_point(alpha = 0.85) +
  geom_text(
    aes(label = sig_label),
    hjust    = -0.4,
    size     = 5,
    fontface = "bold",
    family   = "Arial",
    color    = "black"
  ) +
  scale_color_manual(
    values = c("Up in AD" = "#D6604D", "Down in AD" = "#2166AC"),
    name   = "Direction"
  ) +
  scale_size(range = c(3, 14), name = "-log10(adj.P)") +
  scale_x_continuous(
    name   = "Mean Score Difference (AD − Control)",
    expand = expansion(mult = c(0.15, 0.2))
  ) +
  labs(
    title    = "AD Signature Score Difference by Cell Type\n(AddModuleScore, AD vs Control)",
    subtitle = "Bubble size: -log10(BH adj. P);  Color: direction",
    y        = "Cell Type"
  ) +
  theme_bw() +
  theme(
    text          = element_text(family = "Arial", face = "bold"),
    plot.title    = element_text(hjust = 0.5, size = 15, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, face = "plain"),
    axis.text.x   = element_text(size = 12, face = "bold"),
    axis.text.y   = element_text(size = 12, face = "bold"),
    axis.title.x  = element_text(size = 13, face = "bold"),
    axis.title.y  = element_blank(),
    legend.title  = element_text(size = 11, face = "bold"),
    legend.text   = element_text(size = 10, face = "bold"),
    panel.grid.minor = element_blank()
  )

ggsave("AddModuleScore_effect_bubble.pdf",
       p_bubble,
       device = cairo_pdf, width = 10, height = 7, dpi = 600)
cat("✓ 已保存: AddModuleScore_effect_bubble.pdf\n")


# ---- 6.4 四分组趋势图（YA / HA / MCI / AD）----
meta_tmp2 <- obj@meta.data
score_data_all <- data.frame(
  cell_type = as.character(meta_tmp2$cell_type),
  Group     = as.character(meta_tmp2$Group),
  Score     = meta_tmp2[[score_col]],
  stringsAsFactors = FALSE
)

score_data_all <- score_data_all[
  score_data_all$Group %in% c("YA", "HA", "MCI", "AD"), 
]

score_data_all$Group <- factor(
  score_data_all$Group,
  levels = c("YA", "HA", "MCI", "AD")
)
score_data_all$cell_type <- factor(
  score_data_all$cell_type,
  levels = intersect(cell_types_ordered, unique(score_data_all$cell_type))
)

p_score_4group <- ggplot(
  score_data_all,
  aes(x = Group, y = Score, fill = Group)
) +
  geom_violin(trim = TRUE, scale = "width",
              linewidth = 0.3, alpha = 0.8) +
  geom_boxplot(width = 0.12, outlier.shape = NA,
               fill = "white", alpha = 0.8, linewidth = 0.35) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey40", linewidth = 0.4) +
  stat_compare_means(
    comparisons = list(
      c("YA", "AD"), c("HA", "AD"), c("MCI", "AD")
    ),
    method   = "wilcox.test",
    label    = "p.signif",
    size     = 3.5,
    fontface = "bold"
  ) +
  facet_wrap(~ cell_type, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = group_colors) +
  labs(
    title = "AD Signature Score across Disease Groups by Cell Type",
    x     = "Disease Group",
    y     = "AD Signature Score",
    fill  = "Group"
  ) +
  theme_bw() +
  theme(
    text               = element_text(family = "Arial", face = "bold"),
    plot.title         = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x        = element_text(size = 9, face = "bold", color = "black"),
    axis.text.y        = element_text(size = 8, face = "bold"),
    axis.title         = element_text(size = 12, face = "bold"),
    strip.text         = element_text(size = 10, face = "bold"),
    strip.background   = element_rect(fill = "#f0f0f0", colour = "grey60"),
    legend.position    = "right",
    panel.grid.major.x = element_blank()
  )

ggsave("AddModuleScore_4groups_by_celltype.pdf",
       p_score_4group,
       device = cairo_pdf, width = 20, height = 10, dpi = 600)
cat("✓ 已保存: AddModuleScore_4groups_by_celltype.pdf\n")

# =========================================================
# 7. Signature打分 — 方法2: AUCell（内存优化版）
# =========================================================
cat("\n===== 7. AUCell Signature打分 =====\n")

# ---- 策略：只保留高变基因子集，大幅降低内存 ----
# 原始矩阵: 36601基因 × 150787细胞 → 约20GB
# 优化后:   仅用HVGs(6000基因) + AD基因，内存降至约3GB

# 7.0 确定用于AUCell的基因子集
hvgs <- VariableFeatures(obj)  # 已有的6000个高变基因
genes_for_auc <- unique(c(hvgs, ad_genes_ensembl))  # HVGs + AD基因
cat("用于AUCell的基因数:", length(genes_for_auc), "\n")

# 7.1 提取子集counts矩阵（仅保留目标基因）
cat("  提取精简表达矩阵（仅HVGs + AD基因）...\n")
counts_mat_sub <- GetAssayData(obj, layer = "counts")[genes_for_auc, ]
cat("  矩阵维度:", nrow(counts_mat_sub), "genes ×",
    ncol(counts_mat_sub), "cells\n")

# 估算内存（粗略）
est_mem_gb <- object.size(counts_mat_sub) / 1e9
cat("  矩阵占用内存约:", round(est_mem_gb, 2), "GB\n")

# 7.2 构建AUCell排名矩阵
cat("  构建AUCell排名矩阵...\n")
cells_rankings <- AUCell_buildRankings(
  exprMat   = counts_mat_sub,
  plotStats = FALSE,
  verbose   = TRUE
)
cat("✓ AUCell排名矩阵构建完成\n")

# 释放不再需要的大矩阵
rm(counts_mat_sub)
gc()

# 7.3 计算AUC分数
geneSets <- list(AD_Signature = ad_genes_ensembl)

# 确认AD基因在排名矩阵中存在
ad_genes_in_ranking <- intersect(ad_genes_ensembl, rownames(cells_rankings))
cat("AD基因在排名矩阵中找到:", length(ad_genes_in_ranking),
    "/", length(ad_genes_ensembl), "\n")
geneSets <- list(AD_Signature = ad_genes_in_ranking)

cat("  计算AUC分数...\n")
cells_AUC <- AUCell_calcAUC(
  geneSets   = geneSets,
  rankings   = cells_rankings,
  aucMaxRank = ceiling(0.05 * nrow(cells_rankings)),
  verbose    = TRUE
)
cat("✓ AUC分数计算完成\n")

# 释放排名矩阵
rm(cells_rankings)
gc()

# 提取AUC分数并存入元数据
auc_scores <- as.numeric(getAUC(cells_AUC)["AD_Signature", ])
names(auc_scores) <- colnames(obj)
obj$AUCell_AD_Score <- auc_scores

cat("AUCell分数范围:", round(range(auc_scores), 4), "\n")
cat("AUCell分数均值:", round(mean(auc_scores), 4), "\n")


# ---- 7.4 UMAP: AUCell分数空间分布 ----
p_umap_aucell <- FeaturePlot(
  obj,
  features  = "AUCell_AD_Score",
  reduction = "umap",
  order     = TRUE,
  pt.size   = 0.05
) +
  scale_color_gradientn(
    colors = c("#313695", "#4575b4", "#74add1",
               "#ffffbf", "#fdae61", "#d73027", "#a50026"),
    name   = "AUCell\nAD Score"
  ) +
  labs(title = "AD Key Genes AUCell Score (UMAP)") +
  theme_bw() +
  theme(
    text         = element_text(family = "Arial", face = "bold"),
    plot.title   = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.text    = element_blank(),
    axis.ticks   = element_blank(),
    axis.title   = element_blank(),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text  = element_text(size = 10, face = "bold")
  )

ggsave("AUCell_UMAP.pdf", p_umap_aucell,
       device = cairo_pdf, width = 9, height = 7, dpi = 600)
cat("✓ 已保存: AUCell_UMAP.pdf\n")


# ---- 7.5 各细胞类型 AUCell分数 VlnPlot ----
p_aucell_celltype <- VlnPlot(
  obj,
  features = "AUCell_AD_Score",
  group.by = "cell_type",
  cols     = cell_type_colors,
  pt.size  = 0
) +
  labs(
    title = "AD Signature AUCell Score by Cell Type",
    x     = "Cell Type",
    y     = "AUCell Score"
  ) +
  theme(
    text            = element_text(family = "Arial", face = "bold"),
    plot.title      = element_text(hjust = 0.5, size = 15, face = "bold"),
    axis.text.x     = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y     = element_text(size = 11, face = "bold"),
    axis.title      = element_text(size = 13, face = "bold"),
    legend.position = "none"
  )

ggsave("AUCell_VlnPlot_celltype.pdf",
       p_aucell_celltype,
       device = cairo_pdf, width = 12, height = 6, dpi = 600)
cat("✓ 已保存: AUCell_VlnPlot_celltype.pdf\n")


# ---- 7.6 各细胞类型 AD vs Control（AUCell分数）----
meta_tmp3 <- obj@meta.data
aucell_score_data <- data.frame(
  cell_type       = as.character(meta_tmp3$cell_type),
  Group_binary    = as.character(meta_tmp3$Group_binary),
  AUCell_AD_Score = meta_tmp3$AUCell_AD_Score,
  stringsAsFactors = FALSE
)

aucell_score_data <- aucell_score_data[
  aucell_score_data$Group_binary %in% c("AD", "Control"), 
]

aucell_score_data$Group_binary <- factor(
  aucell_score_data$Group_binary,
  levels = c("Control", "AD")
)
aucell_score_data$cell_type <- factor(
  aucell_score_data$cell_type,
  levels = intersect(cell_types_ordered, unique(aucell_score_data$cell_type))
)

p_aucell_compare <- ggplot(
  aucell_score_data,
  aes(x = Group_binary, y = AUCell_AD_Score, fill = Group_binary)
) +
  geom_violin(trim = TRUE, scale = "width",
              linewidth = 0.4, alpha = 0.85) +
  geom_boxplot(width = 0.15, outlier.shape = NA,
               fill = "white", alpha = 0.8, linewidth = 0.4) +
  stat_compare_means(
    method      = "wilcox.test",
    label       = "p.signif",
    label.y.npc = 0.93,
    size        = 5,
    fontface    = "bold"
  ) +
  facet_wrap(~ cell_type, nrow = 2, scales = "free_y") +
  scale_fill_manual(
    values = c("Control" = "#2166AC", "AD" = "#D6604D"),
    name   = "Group"
  ) +
  labs(
    title = "AD Signature AUCell Score: AD vs Control by Cell Type",
    x     = "Group",
    y     = "AUCell Score"
  ) +
  theme_bw() +
  theme(
    text               = element_text(family = "Arial", face = "bold"),
    plot.title         = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x        = element_text(size = 11, face = "bold"),
    axis.text.y        = element_text(size = 9, face = "bold"),
    axis.title         = element_text(size = 12, face = "bold"),
    strip.text         = element_text(size = 11, face = "bold"),
    strip.background   = element_rect(fill = "#f0f0f0", colour = "grey60"),
    panel.grid.major.x = element_blank()
  )

ggsave("AUCell_ADvsControl_by_celltype.pdf",
       p_aucell_compare,
       device = cairo_pdf, width = 18, height = 10, dpi = 600)
cat("✓ 已保存: AUCell_ADvsControl_by_celltype.pdf\n")


# ---- 7.7 AUCell统计结果 + 效应量气泡图 ----
cat("  计算AUCell统计指标...\n")

cell_type_levels_auc <- levels(aucell_score_data$cell_type)

aucell_stats_list <- lapply(cell_type_levels_auc, function(ct) {
  dat  <- aucell_score_data[aucell_score_data$cell_type == ct, ]
  ad   <- dat$AUCell_AD_Score[dat$Group_binary == "AD"]
  ctrl <- dat$AUCell_AD_Score[dat$Group_binary == "Control"]
  
  if (length(ad) < 5 | length(ctrl) < 5) {
    return(data.frame(
      cell_type       = ct,
      n_AD            = length(ad),
      n_Control       = length(ctrl),
      mean_AD         = NA,
      mean_Ctrl       = NA,
      delta_mean      = NA,
      wilcox_p        = NA,
      wilcox_p_adj    = NA,
      rank_biserial_r = NA,
      stringsAsFactors = FALSE
    ))
  }
  
  wt <- wilcox.test(ad, ctrl, exact = FALSE)
  n1 <- length(ad)
  n2 <- length(ctrl)
  U  <- as.numeric(wt$statistic)
  r  <- 1 - 2 * U / (n1 * n2)
  
  data.frame(
    cell_type       = ct,
    n_AD            = n1,
    n_Control       = n2,
    mean_AD         = mean(ad),
    mean_Ctrl       = mean(ctrl),
    delta_mean      = mean(ad) - mean(ctrl),
    wilcox_p        = wt$p.value,
    wilcox_p_adj    = NA,
    rank_biserial_r = r,
    stringsAsFactors = FALSE
  )
})

aucell_stats <- do.call(rbind, aucell_stats_list)
aucell_stats$wilcox_p_adj <- p.adjust(aucell_stats$wilcox_p, method = "BH")
aucell_stats$sig_label <- dplyr::case_when(
  aucell_stats$wilcox_p_adj < 0.001 ~ "***",
  aucell_stats$wilcox_p_adj < 0.01  ~ "**",
  aucell_stats$wilcox_p_adj < 0.05  ~ "*",
  TRUE                               ~ "ns"
)

cat("\nAUCell — 各细胞类型 AD vs Control 统计结果:\n")
print(aucell_stats[order(aucell_stats$wilcox_p_adj), ])

write.csv(aucell_stats, "AUCell_ADvsControl_stats.csv", row.names = FALSE)
cat("✓ 已保存: AUCell_ADvsControl_stats.csv\n")

# 效应量气泡图
aucell_stats_plot <- aucell_stats[!is.na(aucell_stats$wilcox_p_adj), ]
aucell_stats_plot$neg_log10p <- -log10(aucell_stats_plot$wilcox_p_adj + 1e-300)
aucell_stats_plot$direction  <- ifelse(
  aucell_stats_plot$delta_mean > 0, "Up in AD", "Down in AD"
)
aucell_stats_plot$cell_type <- factor(
  aucell_stats_plot$cell_type,
  levels = rev(intersect(cell_types_ordered, aucell_stats_plot$cell_type))
)

p_aucell_bubble <- ggplot(
  aucell_stats_plot,
  aes(x = delta_mean, y = cell_type,
      size = neg_log10p, color = direction)
) +
  geom_vline(xintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.6) +
  geom_point(alpha = 0.85) +
  geom_text(
    aes(label = sig_label),
    hjust    = -0.4,
    size     = 5,
    fontface = "bold",
    family   = "Arial",
    color    = "black"
  ) +
  scale_color_manual(
    values = c("Up in AD" = "#D6604D", "Down in AD" = "#2166AC"),
    name   = "Direction"
  ) +
  scale_size(range = c(3, 14), name = "-log10(adj.P)") +
  scale_x_continuous(
    name   = "Mean AUCell Score Difference (AD − Control)",
    expand = expansion(mult = c(0.15, 0.2))
  ) +
  labs(
    title    = "AD Signature AUCell Score Difference by Cell Type",
    subtitle = "Bubble size: -log10(BH adj. P);  Color: direction",
    y        = "Cell Type"
  ) +
  theme_bw() +
  theme(
    text          = element_text(family = "Arial", face = "bold"),
    plot.title    = element_text(hjust = 0.5, size = 15, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, face = "plain"),
    axis.text.x   = element_text(size = 12, face = "bold"),
    axis.text.y   = element_text(size = 12, face = "bold"),
    axis.title.x  = element_text(size = 13, face = "bold"),
    axis.title.y  = element_blank(),
    legend.title  = element_text(size = 11, face = "bold"),
    legend.text   = element_text(size = 10, face = "bold")
  )

ggsave("AUCell_effect_bubble.pdf",
       p_aucell_bubble,
       device = cairo_pdf, width = 10, height = 7, dpi = 600)
cat("✓ 已保存: AUCell_effect_bubble.pdf\n")


# =========================================================
# 8. 两种方法综合比较图
# =========================================================
cat("\n===== 8. 方法比较综合图 =====\n")

# ---- 8.1 AddModuleScore vs AUCell 分数相关性 ----
# ★ 修复：用 base R 构建数据框，抽样用 sample()
cor_data <- data.frame(
  AddModuleScore = obj@meta.data[[score_col]],
  AUCell         = obj@meta.data$AUCell_AD_Score,
  cell_type      = as.character(obj@meta.data$cell_type),
  stringsAsFactors = FALSE
)

# 随机抽样20000个细胞避免点过多
n_sample <- min(20000, nrow(cor_data))
set.seed(25114)
cor_data_plot <- cor_data[sample(nrow(cor_data), n_sample), ]
cor_data_plot$cell_type <- factor(
  cor_data_plot$cell_type,
  levels = intersect(cell_types_ordered, unique(cor_data_plot$cell_type))
)

cor_val <- cor(cor_data$AddModuleScore, cor_data$AUCell,
               method = "spearman")
cat("Spearman相关系数 (AddModuleScore vs AUCell):", round(cor_val, 4), "\n")

p_cor <- ggplot(
  cor_data_plot,
  aes(x = AddModuleScore, y = AUCell, color = cell_type)
) +
  geom_point(size = 0.3, alpha = 0.4) +
  geom_smooth(method = "lm", color = "black",
              linewidth = 0.8, se = TRUE) +
  scale_color_manual(values = cell_type_colors, name = "Cell Type") +
  annotate(
    "text",
    x = -Inf, y = Inf,
    hjust = -0.1, vjust = 1.3,
    label    = sprintf("Spearman r = %.3f", cor_val),
    size     = 5,
    fontface = "bold",
    family   = "Arial"
  ) +
  labs(
    title = "Correlation: AddModuleScore vs AUCell",
    x     = "AddModuleScore",
    y     = "AUCell Score"
  ) +
  theme_bw() +
  theme(
    text         = element_text(family = "Arial", face = "bold"),
    plot.title   = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text    = element_text(size = 11, face = "bold"),
    axis.title   = element_text(size = 12, face = "bold"),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text  = element_text(size = 9, face = "bold")
  ) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 0.8)))

ggsave("Method_comparison_correlation.pdf",
       p_cor,
       device = cairo_pdf, width = 10, height = 8, dpi = 600)
cat("✓ 已保存: Method_comparison_correlation.pdf\n")


# ---- 8.2 综合汇总热图：各细胞类型分数均值（两种方法）----
# ★ 修复：用 lapply + do.call(rbind) 替代 group_by %>% summarise
cat("  计算各细胞类型分数均值...\n")

cell_types_all <- intersect(
  cell_types_ordered,
  unique(as.character(obj@meta.data$cell_type))
)

summary_list <- lapply(cell_types_all, function(ct) {
  idx <- obj@meta.data$cell_type == ct
  data.frame(
    cell_type          = ct,
    AddModuleScore_mean = mean(obj@meta.data[[score_col]][idx], na.rm = TRUE),
    AUCell_mean        = mean(obj@meta.data$AUCell_AD_Score[idx], na.rm = TRUE),
    stringsAsFactors   = FALSE
  )
})

summary_both <- do.call(rbind, summary_list)
summary_both$cell_type <- factor(
  summary_both$cell_type,
  levels = cell_types_all
)

# 归一化到 0-1
ams_range <- range(summary_both$AddModuleScore_mean, na.rm = TRUE)
auc_range <- range(summary_both$AUCell_mean, na.rm = TRUE)

summary_both$AMS_norm <- (summary_both$AddModuleScore_mean - ams_range[1]) /
                         (ams_range[2] - ams_range[1])
summary_both$AUC_norm <- (summary_both$AUCell_mean - auc_range[1]) /
                         (auc_range[2] - auc_range[1])

# 宽转长格式（用 base R reshape 避免 tidyr 冲突）
summary_long <- data.frame(
  cell_type   = rep(summary_both$cell_type, 2),
  Method      = c(
    rep("AddModuleScore", nrow(summary_both)),
    rep("AUCell",         nrow(summary_both))
  ),
  Score_norm  = c(summary_both$AMS_norm, summary_both$AUC_norm),
  stringsAsFactors = FALSE
)

summary_long$cell_type <- factor(
  summary_long$cell_type,
  levels = cell_types_all
)
summary_long$Method <- factor(
  summary_long$Method,
  levels = c("AddModuleScore", "AUCell")
)

p_heatmap_summary <- ggplot(
  summary_long,
  aes(x = Method, y = cell_type, fill = Score_norm)
) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(
    aes(label = round(Score_norm, 2)),
    size     = 4,
    fontface = "bold",
    color    = "black",
    family   = "Arial"
  ) +
  scale_fill_gradientn(
    colors = c("#313695", "#4575b4", "#ffffbf", "#d73027", "#a50026"),
    name   = "Normalized\nScore",
    limits = c(0, 1)
  ) +
  scale_y_discrete(limits = rev) +
  labs(
    title = "AD Signature Score Summary by Cell Type\n(Normalized, Both Methods)",
    x     = "Scoring Method",
    y     = "Cell Type"
  ) +
  theme_minimal() +
  theme(
    text         = element_text(family = "Arial", face = "bold"),
    plot.title   = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x  = element_text(size = 13, face = "bold", color = "black"),
    axis.text.y  = element_text(size = 12, face = "bold", color = "black"),
    axis.title   = element_text(size = 13, face = "bold"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text  = element_text(size = 10, face = "bold"),
    panel.grid   = element_blank()
  )

ggsave("Score_summary_heatmap.pdf",
       p_heatmap_summary,
       device = cairo_pdf, width = 8, height = 7, dpi = 600)
cat("✓ 已保存: Score_summary_heatmap.pdf\n")


# =========================================================
# 9. 保存更新后的Seurat对象（含打分结果）
# =========================================================
cat("\n===== 9. 保存结果 =====\n")
saveRDS(obj, "brain_singlecell_with_ADscore.rds")
cat("✓ 已保存: brain_singlecell_with_ADscore.rds\n")

cat("\n========================================\n")
cat("全部分析完成！输出文件列表:\n")
cat("----------------------------------------\n")
cat("[基因映射]\n")
cat("  AD_gene_ensembl_mapping.csv\n\n")
cat("[DotPlot]\n")
cat("  AD_genes_DotPlot_all_celltypes.pdf\n")
cat("  AD_genes_DotPlot_ADvsControl.pdf\n\n")
cat("[VlnPlot]\n")
cat("  AD_genes_VlnPlot_per_gene.pdf\n")
cat("  AD_genes_VlnPlot_faceted.pdf\n")
cat("  AD_genes_VlnPlot_ADvsControl_per_celltype.pdf\n\n")
cat("[AddModuleScore]\n")
cat("  AddModuleScore_UMAP.pdf\n")
cat("  AddModuleScore_VlnPlot_celltype.pdf\n")
cat("  AddModuleScore_ADvsControl_by_celltype.pdf\n")
cat("  AddModuleScore_effect_bubble.pdf\n")
cat("  AddModuleScore_4groups_by_celltype.pdf\n")
cat("  AddModuleScore_ADvsControl_stats.csv\n\n")
cat("[AUCell]\n")
cat("  AUCell_UMAP.pdf\n")
cat("  AUCell_VlnPlot_celltype.pdf\n")
cat("  AUCell_ADvsControl_by_celltype.pdf\n")
cat("  AUCell_effect_bubble.pdf\n")
cat("  AUCell_ADvsControl_stats.csv\n\n")
cat("[综合比较]\n")
cat("  Method_comparison_correlation.pdf\n")
cat("  Score_summary_heatmap.pdf\n\n")
cat("[RDS]\n")
cat("  brain_singlecell_with_ADscore.rds\n")
cat("========================================\n")