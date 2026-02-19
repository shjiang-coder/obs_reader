
#功能注释
[[功能注释]]
[[RNA-seq]]

## 流程操作
[Snakemake_RNA-seq_Analysis/README.md at main · GenomeEditingPlatformHZAU/Snakemake_RNA-seq_Analysis · GitHub](https://github.com/GenomeEditingPlatformHZAU/Snakemake_RNA-seq_Analysis/blob/main/README.md)


# 网站注释
[KOBAS](http://bioinfo.org/kobas/genelist/)

## 操作流程
	### 01 打开 Enrishment
![[Pasted image 20250703120351.png]]

### 02 选择物种
![[Pasted image 20250703120314.png]]

### 03 上传蛋白质序列
![[Pasted image 20250703120716.png]]

### 04 选择注释库
![[Pasted image 20250703120750.png]]


### 05 可视化
#### 可视化网站
[ChiPlot](https://www.chiplot.online/)
#### 美化结果
![[Pasted image 20250703134734.png]]
#### 美化输入文件
#输入文件
![[GO_analysis.xlsx]]
#美化文件
![[Go_id.xlsx]]

---
# 文件注释
#genomeHAU #TM1 #V1
## 01 注释文件链接
```
https://www.cottongen.org/node/13354433
```

## 02 注释脚本
```
#!/usr/bin/env Rscript

# 加载必要的包
library(readxl)
library(dplyr)
library(stringr)

# 设置工作目录（根据实际情况修改）
# setwd("/path/to/your/data")
getwd()
setwd("E:\\PlantTB\\HAU")
# 读取基因列表文件
top_genes <- read.table("top_genes.txt", header = T, stringsAsFactors = FALSE)


# 读取KEGG通路注释文件
kegg_annotation <- read_excel("AD1_HAU_v1.0_KEGG-pathways.xlsx")

# 读取GO注释文件
go_annotation <- read_excel("AD1_HAU_v1.0_genes2Go.xlsx")

# 检查基因ID列名（根据实际文件结构调整）
# 假设KEGG文件中基因ID列名为"GeneID"，GO文件中为"Gene_ID"
# 若列名不同，请修改以下代码中的列名
top_genes$GeneID
# 查找KEGG注释中存在的目标基因
kegg_matched <- kegg_annotation %>%
  filter(Query %in% top_genes$GeneID) %>%
  select(Query, everything())  # 选择基因ID列和所有其他列

# 查找GO注释中存在的目标基因
go_matched <- go_annotation %>%
  filter(Query %in% top_genes$GeneID) %>%
  select(Query, everything())  # 选择基因ID列和所有其他列

# 保存结果
write.csv(kegg_matched, "top_genes_KEGG_annotation.csv", row.names = FALSE)
write.csv(go_matched, "top_genes_GO_annotation.csv", row.names = FALSE)

# 输出统计信息
cat("注释完成！\n")
cat(paste0("在KEGG注释文件中找到 ", nrow(kegg_matched), " 个匹配的基因\n"))
cat(paste0("在GO注释文件中找到 ", nrow(go_matched), " 个匹配的基因\n"))

# 检查是否有基因未被注释
unannotated_genes <- top_genes %>%
  filter(!GeneID %in% c(kegg_annotation$Query, go_annotation$Query))

if(nrow(unannotated_genes) > 0) {
  cat(paste0("有 ", nrow(unannotated_genes), " 个基因在两个注释文件中均未找到匹配\n"))
  write.csv(unannotated_genes, "unannotated_genes.csv", row.names = FALSE)
} else {
  cat("所有基因均在至少一个注释文件中找到匹配\n")
}    

```


## 03 输入文件
#文件需要剔除表头，即输入的列表即是表头
![[top_genes 1.txt]]

![[AD1_HAU_v1.0_genes2Go.xlsx]]

![[AD1_HAU_v1.0_KEGG-pathways.xlsx]]

## 04 输出文件
![[top_genes_KEGG_annotation.csv]]

![[top_genes_GO_annotation.csv]]

## 05 可视化
### 气泡图可视化脚本
```

library(ggplot2)
library(dplyr)
library(forcats)

# 读取KEGG注释数据
kegg_data <- read.csv("top_genes_KEGG_annotation.csv", stringsAsFactors = FALSE)

# 假设通路列名为 Pathway，统计每个通路的基因数
kegg_counts <- kegg_data %>%
  group_by(Description) %>%
  summarise(gene_count = n()) %>%
  arrange(desc(gene_count))

# 绘制气泡图
p_kegg <- ggplot(kegg_counts, aes(x = fct_reorder(Description, gene_count), y = gene_count)) +
  geom_point(aes(size = gene_count, color = gene_count), alpha = 0.7) +
  scale_color_gradient(low = "#e7d4e8", high = "#762a83") +
  coord_flip() +
  labs(title = "KEGG通路基因数气泡图", x = "pathway", y = "count") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 8)
  )

print(p_kegg)

```
### 输入文件
![[top_genes_GO_annotation 1.csv]]

![[top_genes_KEGG_annotation 1.csv]]

### 气泡图可视化结果
![[Pasted image 20250703140946.png]]

### 柱状图可视化脚本
```

library(ggplot2)
library(dplyr)
library(forcats)

# 读取KEGG注释数据
kegg_data <- read.csv("top_genes_KEGG_annotation.csv", stringsAsFactors = FALSE)

# 统计每个通路的基因数
kegg_counts <- kegg_data %>%
  group_by(Description) %>%
  summarise(gene_count = n()) %>%
  arrange(desc(gene_count))

# 绘制横向柱状图
p_kegg_bar <- ggplot(kegg_counts, aes(x = fct_reorder(Description, gene_count), y = gene_count)) +
  geom_col(fill = "#762a83") +  # 使用geom_col绘制柱状图，填充颜色
  coord_flip() +  # 横向显示
  labs(title = "KEGG通路基因数柱状图", x = "pathway", y = "count") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 8)
  )

print(p_kegg_bar)
```
### 可视化结果
![[Pasted image 20250703141722.png]]

---


# KEGG美化
![[Pasted image 20250731233414.png]]
```
# =============================================
# KEGG Pathway富集分析结果可视化
# 科学论文级柱状图绘制
# 作者：Your Name
# 日期：2023-08-20
# =============================================

# ----------------------------
# 1. 加载必要的R包
# ----------------------------
library(ggplot2)
library(dplyr)
library(forcats)
library(RColorBrewer)
library(ggsci)  # 提供SCI期刊常用配色

# ----------------------------
# 2. 输入文件示例说明
# ----------------------------
# 假设输入文件为KEGG_enrichment.txt，包含以下内容（制表符分隔）：
# 
# Term                  Database       ID       Input_number Background_number  P-Value
# Pentose and...        KEGG PATHWAY   ghi00040 9            343                5.61e-07
# Metabolic pathways    KEGG PATHWAY   ghi01100 32           5402               2.24e-05
# Biosynthesis of...    KEGG PATHWAY   ghi01230 15           1205               1.83e-04
# ABC transporters      KEGG PATHWAY   ghi02010 7            456                3.92e-04

# ----------------------------
# 3. 数据读取与预处理
# ----------------------------
# 读取KEGG富集结果
setwd("E:\\baimaike_peak\\2.peak注释\\名称注释")
kegg_data <- read.delim("Up_KEGG_file.txt", header = TRUE, stringsAsFactors = FALSE)

# 计算富集因子(Rich Factor)和-log10(pvalue)
kegg_data <- kegg_data %>%
  mutate(
    Rich_Factor = Input_number / Background_number,  # 富集因子计算
    log10_pvalue = -log10(P.Value)                   # 转换为-log10(p值)
  ) %>%
  arrange(desc(Rich_Factor)) %>%                     # 按富集因子排序
  slice(1:20)                                        # 取前20条最显著的通路

# 简化通路名称（可选）
kegg_data$Term <- gsub(" - .*", "", kegg_data$Term)  # 移除"-"后的描述
kegg_data$Term <- gsub("KEGG PATHWAY", "", kegg_data$Term)  # 移除冗余文本

# ----------------------------
# 4. 可视化绘制
# ----------------------------
ggplot(kegg_data, 
       aes(x = Rich_Factor, 
           y = fct_reorder(Term, Rich_Factor),  # 按富集因子排序
           fill = log10_pvalue)) +              # 颜色映射p值显著性
  geom_col(width = 0.7) +                       # 柱状图，宽度0.7
  
  # 颜色标度（使用Nature期刊常用配色）
  scale_fill_material("indigo", 
                      name = "-log10(p-value)",
                      guide = guide_colorbar(reverse = FALSE)) +
  
  # 添加数值标签
  geom_text(aes(label = paste0(Input_number, "/", Background_number)), 
            hjust = -0.1, 
            size = 3.5, 
            color = "black") +
  
  # 坐标轴与标题
  labs(
    title = "KEGG Pathway Enrichment Analysis",
    x = "Rich Factor (Input/Background)",
    y = NULL
  ) +
  
  # 主题设置（SCI期刊风格）
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.text = element_text(color = "black"),
    axis.text.y = element_text(size = 10),
    panel.grid.major.x = element_line(color = "gray90", linewidth = 0.2),
    legend.position = c(0.9, 0.3),
    legend.background = element_blank(),
    plot.margin = margin(1, 2, 1, 1, "cm")
  ) +
  
  # 扩展X轴范围以适应标签
  scale_x_continuous(expand = expansion(mult = c(0, 0.1)))

# ----------------------------
# 5. 图形输出
# ----------------------------
ggsave("KEGG_Enrichment_Plot.tiff", 
       width = 10, 
       height = 8, 
       dpi = 600, 
       compression = "lzw")  # TIFF格式适合SCI投稿

# 也可保存为PDF（矢量图）
ggsave("KEGG_Enrichment_Plot.pdf", 
       width = 10, 
       height = 8, 
       device = cairo_pdf)  # 保留字体嵌入
```



# GO富集美化
![[Pasted image 20250731235334.png]]

```
# 加载必要的包
library(ggplot2)
library(dplyr)

# 第一步：从文本文件导入数据
# 请确保文件路径正确，如果文件不在工作目录中，请提供完整路径
go_data <- read.table("Donw_fin_GO.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# 查看数据结构，确认列名和数据类型
head(go_data)
str(go_data)

# 第二步：数据清洗和转换
# 重命名列以便更清晰（根据您的文件列名）
# 您的文件列名：ID, GeneRatio, Description, Qualue, Count
# 我们需要确认Qualue是什么，假设它是pvalue

# 创建新的数据框，使用更标准的列名
go_data_clean <- go_data %>%
  rename(
    pvalue = Qualue  # 将Qualue重命名为pvalue
  ) %>%
  mutate(
    # 计算富集显著性指标
    log10_pvalue = -log10(pvalue),
    # 确保Description是因子类型，用于排序
    Description = factor(Description)
  )

# 按显著性排序（最显著的在前）
go_data_clean <- go_data_clean %>%
  arrange(desc(log10_pvalue))

# 重新设置Description的因子水平，以便在图中按显著性排序显示
go_data_clean$Description <- factor(go_data_clean$Description, 
                                    levels = rev(go_data_clean$Description))

# 第三步：绘制气泡图
p <- ggplot(go_data_clean, aes(x = GeneRatio, y = Description)) +
  geom_point(aes(size = Count, color = log10_pvalue), alpha = 0.8) +
  scale_color_gradient(
    low = "blue", 
    high = "red",
    name = "-log10(pvalue)"
  ) +
  scale_size_continuous(
    name = "Gene Count",
    range = c(3, 8)  # 调整气泡大小范围
  ) +
  theme_bw(base_size = 12) +
  labs(
    title = "GO Enrichment Analysis",
    subtitle = "Biological Process Terms",
    x = "Gene Ratio",
    y = "GO Terms"
  ) +
  theme(
    axis.text.y = element_text(size = 10, face = "bold"),
    axis.text.x = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    legend.position = "right"
  )

# 显示图形
print(p)

# 第四步：保存图形（可选）
ggsave("GO_Enrichment_BubblePlot.png", plot = p, width = 10, height = 6, dpi = 300)
ggsave("GO_Enrichment_BubblePlot.pdf", plot = p, width = 10, height = 6)

# 显示数据摘要
cat("数据摘要:\n")
cat("Number of GO terms:", nrow(go_data_clean), "\n")
cat("pvalue range:", range(go_data_clean$pvalue), "\n")
cat("-log10(pvalue) range:", range(go_data_clean$log10_pvalue), "\n")
cat("Count range:", range(go_data_clean$Count), "\n")

```

## 微生信平台 Go可视化展示
![[Pasted image 20250925213725.png]]


## 输入文件示例
![[Pasted image 20250925221437.png]]
![[微生信平台_GO.xlsx]]


## 可视化展示
![[Pasted image 20250925221429.png]]




### 含带基因名称的图
![[919fc1eccd7dd9e7043a99c1141f0a30.png]]

```
library(ggplot2)
library(dplyr)
library(stringr)

# 读取GO富集分析数据
# 请将文件路径替换为您的实际路径
go_data <- read.table("go_enrichment_data.txt", 
                      header = TRUE, 
                      sep = "\t", 
                      quote = "", 
                      stringsAsFactors = FALSE)

# 最小化数据处理 - 只添加必要的计算列，不进行筛选
go_processed <- go_data %>%
  # 提取基因比例信息
  mutate(
    # 从GeneRatio中提取富集基因数和总基因数
    enriched_genes = as.numeric(str_extract(GeneRatio, "^\\d+")),
    total_genes = as.numeric(str_extract(GeneRatio, "\\d+$")),
    # 从BgRatio中提取背景基因信息
    bg_enriched = as.numeric(str_extract(BgRatio, "^\\d+")),
    bg_total = as.numeric(str_extract(BgRatio, "\\d+$")),
    # 计算Rich Factor (富集因子)  
    Rich_Factor = (enriched_genes / total_genes) / (bg_enriched / bg_total),
    # 计算-log10(p.adjust)用于颜色映射
    log10_padj = -log10(p.adjust),
    # 截断过长的描述
    Description_short = ifelse(nchar(Description) > 50, 
                               paste0(substr(Description, 1, 47), "..."), 
                               Description),
    # 提取前5个基因ID
    geneID_top5 = sapply(strsplit(geneID, "/"), function(x) {
      if(length(x) >= 5) {
        paste(x[1:5], collapse = "/")
      } else {
        paste(x, collapse = "/")
      }
    }),
    # 设置Type的排序因子，MF在上，CC在中，BP在下
    Type_factor = factor(Type, levels = c("MF", "CC", "BP"))
  ) %>%
  # 按Type（MF、CC、BP）和p.adjust排序
  arrange(Type_factor, p.adjust) %>%
  # 将描述按排序后的顺序设为因子，用于图形显示
  mutate(Description_short = factor(Description_short, levels = Description_short))

# 为不同的Type设置不同的颜色方案
type_colors <- list(
  "MF" = c("#FFE6E6", "#FFB3B3", "#FF8080", "#FF4D4D", "#FF1A1A", "#CC0000"),  # 红色系
  "CC" = c("#E6F3FF", "#B3D9FF", "#80C4FF", "#4DAFFF", "#1A9AFF", "#0066CC"),  # 蓝色系
  "BP" = c("#E6FFE6", "#B3FFB3", "#80FF80", "#4DFF4D", "#1AFF1A", "#00CC00")   # 绿色系
)

# 绘制GO富集分析条形图
p <- ggplot(go_processed, aes(x = Rich_Factor, y = Description_short, fill = log10_padj)) +
  geom_bar(stat = "identity", width = 0.7) +
  # 使用分面来分别显示不同的Type
  facet_grid(Type_factor ~ ., scales = "free_y", space = "free_y", 
             labeller = labeller(Type_factor = c("MF" = "Molecular Function", 
                                                 "CC" = "Cellular Component", 
                                                 "BP" = "Biological Process"))) +
  scale_fill_gradientn(
    colors = c("#B3D9FF", "#66B2FF", "#0080FF", "#0066CC", "#004C99", "#8B0000"),
    name = "-log10(p.adjust)"
  ) +
  # 添加基因数量信息
  geom_text(aes(label = paste0("(", enriched_genes, "/", total_genes, ")"), 
                x = Rich_Factor + max(Rich_Factor) * 0.02), 
            hjust = 0, vjust = 0.5, size = 3, color = "black") +
  # 添加前5个基因ID信息
  geom_text(aes(label = geneID_top5, 
                x = Rich_Factor + max(Rich_Factor) * 0.02), 
            hjust = 0, vjust = 1.5, size = 2.5, color = "#2F6AA0") +
  labs(
    title = paste0("GO Enrichment Analysis by Category (All ", nrow(go_processed), " Pathways - Top 5 Genes)"),
    x = "Rich Factor",
    y = ""
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.text.y = element_text(face = "bold", size = 10, color = "black"),
    axis.text.x = element_text(size = 7, color = "black"),
    axis.title.x = element_text(size = 12, color = "black", margin = margin(t = 10)),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(linetype = "dashed", color = "grey80"),
    legend.position = c(0.85, 0.15),
    legend.background = element_rect(fill = "white", color = NA),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    plot.margin = margin(t = 20, r = 120, b = 20, l = 20),
    # 分面标签样式
    strip.text = element_text(face = "bold", size = 12, color = "white"),
    strip.background = element_rect(fill = "grey30", color = "grey30")
  ) +
  scale_x_continuous(
    limits = c(0, 6),
    expand = expansion(mult = c(0.01, 0.05))
  )

# 显示图形
print(p)

# 保存图形
ggsave("GO_enrichment_barplot_by_type.png", plot = p, 
       width = 16, height = max(12, nrow(go_processed) * 0.4), dpi = 300)

# 输出统计信息
cat("总共展示的通路数量:", nrow(go_processed), "\n")
cat("各类型通路数量:\n")
type_counts <- table(go_processed$Type)
for(type in names(type_counts)) {
  cat("  ", type, ":", type_counts[type], "\n")
}
cat("p.adjust范围:", min(go_processed$p.adjust), "到", max(go_processed$p.adjust), "\n")

# 可选：按类型打印每个通路的前5个基因ID到控制台
cat("\n按类型分组的通路和前5个基因ID:\n")
for(type in c("MF", "CC", "BP")) {
  type_data <- go_processed[go_processed$Type == type, ]
  if(nrow(type_data) > 0) {
    cat("\n=== ", switch(type, "MF" = "Molecular Function", "CC" = "Cellular Component", "BP" = "Biological Process"), " ===\n")
    for(i in 1:nrow(type_data)) {
      cat(paste0(i, ". ", type_data$Description_short[i], 
                 " (p.adjust=", sprintf("%.2e", type_data$p.adjust[i]), "): ", 
                 type_data$geneID_top5[i], "\n"))
    }
  }
}

```



## 不带功能聚类

![[Pasted image 20260124210927.png]]

```
library(ggplot2)
library(dplyr)
library(stringr)

# 读取GO富集分析数据
# 请将文件路径替换为您的实际路径
go_data <- read.table("go_enrichment_data.txt", 
                      header = TRUE, 
                      sep = "\t", 
                      quote = "", 
                      stringsAsFactors = FALSE)

# 最小化数据处理 - 只添加必要的计算列，不进行筛选
go_processed <- go_data %>%
  # 提取基因比例信息
  mutate(
    # 从GeneRatio中提取富集基因数和总基因数
    enriched_genes = as.numeric(str_extract(GeneRatio, "^\\d+")),
    total_genes = as.numeric(str_extract(GeneRatio, "\\d+$")),
    # 从BgRatio中提取背景基因信息
    bg_enriched = as.numeric(str_extract(BgRatio, "^\\d+")),
    bg_total = as.numeric(str_extract(BgRatio, "\\d+$")),
    # 计算Rich Factor (富集因子)  
    Rich_Factor = (enriched_genes / total_genes) / (bg_enriched / bg_total),
    # 计算-log10(p.adjust)用于颜色映射
    log10_padj = -log10(p.adjust),
    # 截断过长的描述
    Description_short = ifelse(nchar(Description) > 50, 
                               paste0(substr(Description, 1, 47), "..."), 
                               Description),
    # 提取前5个基因ID
    geneID_top5 = sapply(strsplit(geneID, "/"), function(x) {
      if(length(x) >= 5) {
        paste(x[1:5], collapse = "/")
      } else {
        paste(x, collapse = "/")
      }
    })
  ) %>%
  # 按p.adjust排序，用于图形显示
  arrange(p.adjust) %>%
  # 将描述按排序后的顺序设为因子，用于图形显示
  mutate(Description_short = factor(Description_short, levels = Description_short))

# 绘制GO富集分析条形图
p <- ggplot(go_processed, aes(x = Rich_Factor, y = Description_short, fill = log10_padj)) +
  geom_bar(stat = "identity", width = 0.7) +
  scale_fill_gradientn(
    colors = c("#B3D9FF", "#66B2FF", "#0080FF", "#0066CC", "#004C99", "#8B0000"),
    name = "-log10(p.adjust)"
  ) +
  # 添加基因数量信息
  geom_text(aes(label = paste0("(", enriched_genes, "/", total_genes, ")"), 
                x = Rich_Factor + max(Rich_Factor) * 0.02), 
            hjust = 0, vjust = 0.5, size = 3, color = "black") +
  # 添加前5个基因ID信息
  geom_text(aes(label = geneID_top5, 
                x = Rich_Factor + max(Rich_Factor) * 0.02), 
            hjust = 0, vjust = 1.5, size = 2.5, color = "#2F6AA0") +
  labs(
    title = paste0("GO Enrichment Analysis (All ", nrow(go_processed), " Pathways - Top 5 Genes)"),
    x = "Rich Factor",
    y = ""
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.text.y = element_text(face = "bold", size = 12, color = "black"),
    axis.text.x = element_text(size = 7, color = "black"),  # x轴文本大小设为7
    axis.title.x = element_text(size = 7, color = "black", margin = margin(t = 10)),  # x轴标题大小也设为7
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_line(linetype = "dashed", color = "grey80"),
    legend.position = c(0.85, 0.3),
    legend.background = element_rect(fill = "white", color = NA),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    plot.margin = margin(t = 20, r = 120, b = 20, l = 20)  # 增加右边距以容纳文本
  ) +
  scale_x_continuous(
    limits = c(0, 6),  # 修改：将x轴范围固定为0到7
    expand = expansion(mult = c(0.01, 0.05))
  )

# 显示图形
print(p)

# 保存图形
ggsave("GO_enrichment_barplot_all_pathways.png", plot = p, 
       width = 16, height = max(8, nrow(go_processed) * 0.3), dpi = 300)

# 输出统计信息
cat("总共展示的通路数量:", nrow(go_processed), "\n")
cat("p.adjust范围:", min(go_processed$p.adjust), "到", max(go_processed$p.adjust), "\n")

# 可选：打印每个通路的前5个基因ID到控制台
cat("\n每个通路的前5个基因ID:\n")
for(i in 1:nrow(go_processed)) {
  cat(paste0(i, ". ", go_processed$Description_short[i], 
             " (p.adjust=", sprintf("%.2e", go_processed$p.adjust[i]), "): ", 
             go_processed$geneID_top5[i], "\n"))
}

```