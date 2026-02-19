

```
# 安装包 (如果尚未安装)
# if (!require("BiocManager", quietly = TRUE))
#     install.packages("BiocManager")
# BiocManager::install("DESeq2")
install.packages("pheatmap") # 用于绘图
# install.packages("ggplot2")  # 用于绘图

# 加载包
library(DESeq2)
library(pheatmap)
library(ggplot2)

setwd("E:\\RNA-result\\12.TFL1转录组数据\\Genecounts")
# 读取Count矩阵
count_data <- read.table("TFL1_count.txt", header = TRUE, row.names = 1, sep = "\t")

# 查看矩阵前几行，确保读取正确
head(count_data)

# 确保列名与您的样本名完全一致
# 您的样本名是: wox1_ABE_E_rep1, wox1_ABE_E_rep2, ... Jin668_Y
colnames(count_data)


# 根据您的样本名创建分组信息
sample_names <- colnames(count_data)
# 初始化一个条件向量
condition <- factor(ifelse(grepl("^Jin668", sample_names), "control", "treatment"))
# 初始化一个品系向量
strain <- factor(gsub("(wox1_ABE_|Jin668_)([E,G,J,Y]).*", "\\2", sample_names))

# 创建样本信息数据框
colData <- data.frame(
  row.names = sample_names,
  condition = condition,
  strain = strain
)

# 查看创建好的样本信息表
print(colData)

# 创建DESeqDataSet对象
dds <- DESeqDataSetFromMatrix(
  countData = count_data,
  colData = colData,
  design = ~ condition  # 设计公式：只考虑处理条件的影响
)

# 预过滤：移除低表达基因（在所有样本中总和小于10的基因）
dds <- dds[rowSums(counts(dds)) >= 10, ]

# 执行差异表达分析
dds <- DESeq(dds)

# 指定对比：treatment组相对于control组
res <- results(dds, contrast = c("condition", "treatment", "control"))

# 按调整后的p值进行排序
resOrdered <- res[order(res$padj), ]

# 查看分析结果摘要
summary(res)

# 设定显著性阈值：通常为 padj < 0.05 且 |log2FoldChange| > 1
sig_genes <- subset(resOrdered, padj < 0.05 & abs(log2FoldChange) > 1)

# 将完整结果和显著基因结果保存到CSV文件
write.csv(as.data.frame(resOrdered), file = "all_genes_wox1_ABE_vs_control.csv")
write.csv(as.data.frame(sig_genes), file = "significant_DEGs_wox1_ABE_vs_control.csv")

# 在控制台中显示显著基因的数量
print(paste("Number of significant DEGs:", nrow(sig_genes)))


plotMA(res, ylim = c(-5, 5))


# 将结果转换为数据框便于绘图
res_df <- as.data.frame(res)
res_df$significant <- ifelse(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1, "sig", "not_sig")

ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(color = significant), alpha = 0.6) +
  scale_color_manual(values = c("not_sig" = "grey", "sig" = "red")) +
  theme_minimal() +
  labs(title = "Volcano Plot: wox1-ABE vs Control")

# 对数据进行方差稳定变换，用于绘图
vsd <- vst(dds, blind = FALSE)

# 选择最显著的20个基因来绘制热图
top_genes <- head(order(res$padj), 30)
mat <- assay(vsd)[top_genes, ]

# 为热图标注样本组别
annotation_col <- data.frame(
  Condition = colData(vsd)$condition
)
rownames(annotation_col) <- colnames(vsd)

pheatmap(mat,
         annotation_col = annotation_col,
         scale = "row", # 按行标准化，使表达模式更清晰
         show_rownames = TRUE,
         cluster_cols = TRUE)


#######美化
# 创建更精细的样本注释信息
annotation_col <- data.frame(
  Condition = colData(vsd)$condition,
  Strain = colData(vsd)$strain
)
rownames(annotation_col) <- colnames(vsd)

# 定义注释的颜色方案
annotation_colors <- list(
  Condition = c(control = "#1b9e77", treatment = "#d95f02"),
  Strain = c(E = "#66c2a5", G = "#fc8d62", J = "#8da0cb", Y = "#e78ac3")
)

# 生成美化热图
pheatmap(mat,
         # 数据标准化和聚类参数
         scale = "row",           # 按行标准化表达量
         cluster_rows = TRUE,     # 对基因进行聚类
         cluster_cols = TRUE,     # 对样本进行聚类
         clustering_distance_rows = "euclidean",  # 行聚类距离算法
         clustering_distance_cols = "euclidean",  # 列聚类距离算法
         clustering_method = "complete",  # 聚类方法
         
         # 注释参数
         annotation_col = annotation_col,      # 列注释
         annotation_colors = annotation_colors, # 注释颜色
         annotation_names_col = TRUE,          # 显示注释名称
         
         # 颜色参数
         color = colorRampPalette(c("#DA70D6", "white", "#00FFFF"))(100),  # 蓝-白-红渐变色
         border_color = NA,       # 去除边框颜色
         
         # 标签显示参数
         show_rownames = TRUE,    # 显示行名（基因名）
         show_colnames = TRUE,    # 显示列名（样本名）
         fontsize_row = 8,        # 行名字体大小
         fontsize_col = 9,        # 列名字体大小
         angle_col = 45,          # 列名旋转角度
         
         # 图例和标题参数
         main = "Differentially Expressed Genes\nwox1-ABE vs Control",  # 主标题
         name = "Z-score",        # 图例标题
         legend = TRUE,           # 显示图例
         
         # 单元格参数
         cellwidth = 15,          # 单元格宽度
         cellheight = 12,         # 单元格高度
         display_numbers = FALSE, # 不在单元格内显示数字
         
         # 图形参数
         treeheight_row = 30,     # 行聚类树高度
         treeheight_col = 30,     # 列聚类树高度
         cutree_rows = 2,         # 将行聚类树切割为2组
         cutree_cols = 2,         # 将列聚类树切割为2组
         
         # 其他美化参数
         gaps_col = c(8),         # 在第8列后添加分隔线（分隔处理组和对照组）
         silent = FALSE           # 显示聚类信息
)


```