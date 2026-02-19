#RNA
[[RNA-seq]]

#输入文件【不能进行标注化的表达矩阵、因为DESeq2有一套自己模型的标准化】

![[raw_count.txt]]
## 快速差异分析
```R
# 加载所需R包
library(DESeq2)   # 差异分析核心包
library(ggplot2)  # 绘图工具
library(pheatmap) # 热图绘制

## 1. 数据准备与预处理
# 导入原始counts矩阵（基因×样本）
setwd("E:\\PlantTB")
count_data <- read.csv("TM1_NBI_count.csv", header=T, row.names=1) 

# 过滤低表达基因（在所有样本中平均counts>1）
count_data <- count_data[rowMeans(count_data) > 1, ] 

# 创建样本信息数据框（需与counts矩阵列名对应）
sample_info <- data.frame(
  condition = factor(c(rep("Control",2), rep("Treatment",2))),
  row.names = colnames(count_data)
)

## 2. 创建DESeq对象并标准化
dds <- DESeqDataSetFromMatrix(
  countData = count_data,
  colData = sample_info,
  design = ~ condition  # 实验设计公式
)

## 3. 差异表达分析
dds <- DESeq(dds)  # 执行标准化、离散度估计和模型拟合

## 4. 结果提取与筛选
res <- results(dds, contrast=c("condition","Treatment","Control")) # 指定比较组
res <- res[order(res$padj), ]  # 按矫正后p值排序

# 设置筛选阈值：FDR<0.05且|log2FC|≥1
sig_genes <- subset(res, padj < 0.05 & abs(log2FoldChange) >= 1) 

# 保存结果
write.csv(sig_genes, "DESeq2_sig_genes.csv")

## 5. 可视化
# 火山图
ggplot(as.data.frame(res), aes(log2FoldChange, -log10(padj))) +
  geom_point(aes(color=ifelse(padj<0.05 & abs(log2FoldChange)>1, "red","gray"))) +
  scale_color_identity() + theme_bw()

# 热图（前50差异基因）
top_genes <- rownames(sig_genes)[1:50]


# 写入纯文本文件，每个基因名一行
writeLines(top_genes, con = "top_genes.txt")


pheatmap(assay(normTransform(dds))[top_genes, ], 
         annotation_col = sample_info)


```




```
library(dplyr)
getwd()
# 读取差异分析结果（假设为data.frame）
diff_data <- read_delim("diff_gene.txt", 
                        "\t", escape_double = FALSE, trim_ws = TRUE)

# 分类上调/下调
classified_data <- diff_data %>%
  mutate(direction = case_when(
    log2FoldChange > 1 ~ "Up",
    log2FoldChange < -1 ~ "Down",
    TRUE ~ "NotSignificant"
  ))

# 输出结果
write.csv(filter(classified_data, direction == "Up"), "upregulated_genes.csv", row.names=FALSE)

write.csv(filter(classified_data, direction == "Down"), "downregulated_genes.csv", row.names=FALSE)
```

# 根据分组进行差异分析
```R
setwd('C:\\RNA_donw_analysis\\rawcount\\2.DFG')
##############差异分析##############
if (!requireNamespace("BiocManager", quietly = TRUE)) 
  install.packages("BiocManager") 
BiocManager::install("DESeq2")
BiocManager::install("pheatmap")





library(DESeq2)
library(pheatmap)
# 读入数据
database <- read.table(file = "all_count.txt", sep = "\t", header = T, row.names = 1)
head(database)

# 取整（确保为整数计数）
database <- round(as.matrix(database))
head(database)

# 创建分组对象（三组处理，每组9个重复）
condition <- factor(
  c(rep("Control", 9), rep("Treatment1", 9), rep("Treatment2", 9)),
  levels = c("Control", "Treatment1", "Treatment2")
)
print("样本分组信息：")
table(condition)

# 创建冷数据（样本元数据）
coldata <- data.frame(row.names = colnames(database), condition) 
print("样本元数据：")
head(coldata)

# 创建DESeq2数据集
dds <- DESeqDataSetFromMatrix(countData = database, colData = coldata, design = ~ condition)

# 过滤低表达基因（至少在3个样本中表达量>1）
dds <- dds[rowSums(counts(dds) >= 1) >= 3, ]

# 差异分析
dds <- DESeq(dds)

# 提取差异结果（对比Treatment1 vs Control）
res_T1_vs_Control <- results(dds, contrast = c("condition", "Treatment1", "Control"))
# 提取差异结果（对比Treatment2 vs Control）
res_T2_vs_Control <- results(dds, contrast = c("condition", "Treatment2", "Control"))
# 提取差异结果（对比Treatment2 vs Treatment1）
res_T2_vs_T1 <- results(dds, contrast = c("condition", "Treatment2", "Treatment1"))

# 按显著性排序
res_T1_vs_Control <- res_T1_vs_Control[order(res_T1_vs_Control$padj), ]
res_T2_vs_Control <- res_T2_vs_Control[order(res_T2_vs_Control$padj), ]
res_T2_vs_T1 <- res_T2_vs_T1[order(res_T2_vs_T1$padj), ]

# 筛选差异基因（调整p值<0.05且log2FC>1.2或<-1.2）
diff_genes_T1_vs_Control <- subset(res_T1_vs_Control, padj < 0.05 & (abs(log2FoldChange) > 1.2))
diff_genes_T2_vs_Control <- subset(res_T2_vs_Control, padj < 0.05 & (abs(log2FoldChange) > 1.2))
diff_genes_T2_vs_T1 <- subset(res_T2_vs_T1, padj < 0.05 & (abs(log2FoldChange) > 1.2))

# 输出差异基因数量
cat("Treatment1 vs Control: 上调", sum(diff_genes_T1_vs_Control$log2FoldChange > 0), "个，下调", sum(diff_genes_T1_vs_Control$log2FoldChange < 0), "个\n")
cat("Treatment2 vs Control: 上调", sum(diff_genes_T2_vs_Control$log2FoldChange > 0), "个，下调", sum(diff_genes_T2_vs_Control$log2FoldChange < 0), "个\n")
cat("Treatment2 vs Treatment1: 上调", sum(diff_genes_T2_vs_T1$log2FoldChange > 0), "个，下调", sum(diff_genes_T2_vs_T1$log2FoldChange < 0), "个\n")

# 合并结果与标准化计数
resdata_T1_vs_Control <- merge(as.data.frame(res_T1_vs_Control), 
                               as.data.frame(counts(dds, normalized = TRUE)),
                               by = "row.names", sort = FALSE)
resdata_T2_vs_Control <- merge(as.data.frame(res_T2_vs_Control), 
                               as.data.frame(counts(dds, normalized = TRUE)),
                               by = "row.names", sort = FALSE)
resdata_T2_vs_T1 <- merge(as.data.frame(res_T2_vs_T1), 
                          as.data.frame(counts(dds, normalized = TRUE)),
                          by = "row.names", sort = FALSE)

# 导出结果
write.csv(resdata_T1_vs_Control, file = "Treatment1_vs_Control.csv", row.names = F)
write.csv(resdata_T2_vs_Control, file = "Treatment2_vs_Control.csv", row.names = F)
write.csv(resdata_T2_vs_T1, file = "Treatment2_vs_Treatment1.csv", row.names = F)

# 可视化：MA图
png("MA_plot_T1_vs_Control.png", width = 800, height = 600, res = 100)
plotMA(res_T1_vs_Control, main = "Treatment1 vs Control", ylim = c(-5, 5))
dev.off()

png("MA_plot_T2_vs_Control.png", width = 800, height = 600, res = 100)
plotMA(res_T2_vs_Control, main = "Treatment2 vs Control", ylim = c(-5, 5))
dev.off()

png("MA_plot_T2_vs_T1.png", width = 800, height = 600, res = 100)
plotMA(res_T2_vs_T1, main = "Treatment2 vs Treatment1", ylim = c(-5, 5))
dev.off()

# 可视化：热图（Top 50差异基因）
top_genes_T1 <- head(rownames(res_T1_vs_Control), 50)
top_genes_T2 <- head(rownames(res_T2_vs_Control), 50)

# 提取标准化表达矩阵
norm_counts <- counts(dds, normalized = TRUE)

# 绘制热图
png("Heatmap_T1.png", width = 1000, height = 800, res = 100)
pheatmap(norm_counts[top_genes_T1, ], 
         annotation_col = coldata,
         show_rownames = FALSE,
         scale = "row",
         main = "Top 50 Differentially Expressed Genes (Treatment1 vs Control)")
dev.off()

png("Heatmap_T2.png", width = 1000, height = 800, res = 100)
pheatmap(norm_counts[top_genes_T2, ], 
         annotation_col = coldata,
         show_rownames = FALSE,
         scale = "row",
         main = "Top 50 Differentially Expressed Genes (Treatment2 vs Control)")
dev.off()

# 输出session信息
sessionInfo()

```