# 01获取所有geneID(定位第几列)

```

```

# 02shell脚本批量提取geneID列
extre_geneid.py

```python
# 假设all_duck.txt是以制表符分隔的文本文件

def create_files_from_all_duck(input_file):
    with open(input_file, 'r', encoding='utf-8') as f:
        for line in f:
            if line.strip() == '':
                continue
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 8:
                print(f"警告：行字段不足10列，跳过：{line.strip()}")
                continue
            filename = parts[0]
            content = parts[7]  # 第十列，索引从0开始是9
            
            # 创建并写入文件
            try:
                with open(filename, 'w', encoding='utf-8') as out_f:
                    out_f.write(content)
                print(f"已创建文件：{filename}")
            except Exception as e:
                print(f"写入文件 {filename} 出错：{e}")

if __name__ == '__main__':
    create_files_from_all_duck('all_duck.txt')

```

# 03针对每个开头文件批量进行将"/“替换"/n"  
exchang_huanhang.sh

```shell
for file in 0*; do
    # 备份原文件（可选）
    
    # 用sed替换所有斜杠为换行符，直接修改文件
    sed -i 's/\//\'$'\n''/g' "$file"
    
    echo "处理完成: $file"
done

```


# 04seqkit批量提取比对蛋白序列
extre_fasta_pep.sh

```shell
#!/bin/bash
module load seqkit
# 蛋白序列库文件
pep_fasta="/public/home/shjiang/project/wox9/genefamily/TFL1_pulldown/fasta/Jin668_pep.fasta"

for gofile in /public/home/shjiang/project/wox9/genefamily/TFL1_pulldown/kegg/0*; do
    # 去掉后缀，得到前缀
    prefix=$(basename "$gofile")

    # 输出文件名
    out_file="/public/home/shjiang/project/wox9/genefamily/TFL1_pulldown/kegg/fasta/${prefix}.result.fa"

    echo "处理文件 $gofile，输出到 $out_file"

    # 运行seqkit grep
    seqkit grep -f "$gofile" "$pep_fasta" > "$out_file"

    echo "$prefix 处理完成"
done

echo "所有GO文件处理完成"

```


# 05blastp批量比对拟南芥蛋白质库
duck_fast-blastp.sh


```#!/bin/bash

module load BLAST+/2.15.0
module load seqkit

# 数据库路径
db="/public/home/shjiang/project/wox9/genefamily/At_db"

# 结果输出目录
outdir="/public/home/shjiang/project/wox9/genefamily/TFL1_pulldown/kegg/fasta/blast"

# 创建输出目录（如果不存在）
mkdir -p "$outdir"

cd /public/home/shjiang/project/wox9/genefamily/TFL1_pulldown/kegg/fasta
# 遍历所有以GO开头的文件
for query_file in 0*; do
    [ -f "$query_file" ] || continue

    echo "处理文件 $query_file"

    prefix=$(basename "$query_file")

    # blastp比对，输出到指定目录
    blastp -query "$query_file" -db "$db" -evalue 1e-10 -outfmt 6 -out "${outdir}/${prefix}_gene_result"

    # 排序blast结果
    sort -k3,3nr "${outdir}/${prefix}_gene_result" > "${outdir}/${prefix}_gene_result_sorted"

    # 提取每个query的最高得分subject id
    awk '!seen[$1]++ {print $1"\t"$2}' "${outdir}/${prefix}_gene_result_sorted" > "${outdir}/${prefix}_gene_sorted_subject.id"

    # 去除蛋白ID中的.1后缀
    sed -i 's/\.1\b//g' "${outdir}/${prefix}_gene_sorted_subject.id"

    # 提取唯一subject id列表
    cut -f2 "${outdir}/${prefix}_gene_sorted_subject.id" > "${outdir}/${prefix}_gene_sorted_subject_uniq.id"

    # （可选）提取对应蛋白序列，确保pep_fasta路径正确
    #
done

echo "所有GO文件处理完成"
```


# 06根据输出结果进行tair检索


```
03050.result.fa_gene_result.txt
03050.result.fa_gene_result_sorted.txt
03050.result.fa_gene_sorted_subject.id.txt
03050.result.fa_gene_sorted_subject_uniq.id.txt
```



# 07整理文档

![[Pasted image 20260125012157.png]]


# 可视化脚本(带MF、BP、CC)

![[38f2481db67ab33a3b8a0842ede55721.png]]
```R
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


# 可视化脚本(不带MF、BP、CC)
![[Pasted image 20260125012530.png]]

```R
setwd("E:\\Project\\TFL1\\M143347 TFL  pulldown-MS\\sup\\05.gokegg\\keggResult\\GST_TFL_vs_GST_all_kegg")
library(ggplot2)
library(dplyr)
library(stringr)

# 读取GO富集分析数据
# 请将文件路径替换为您的实际路径
go_data <- read.table("kegg.data.txt", 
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
    colors = c("#E6B3FF", "#CC66FF", "#B300FF", "#9900CC", "#660099", "#4D0066"),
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
    title = paste0("KEGG Enrichment Analysis (All ", nrow(go_processed), " Pathways - Top 5 Genes)"),
    x = "Rich Factor",
    y = ""
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.text.y = element_text(face = "bold", size = 12, color = "black"),
    axis.text.x = element_text(size = 15, color = "black"),  # x轴文本大小设为7
    axis.title.x = element_text(size = 15, color = "black", margin = margin(t = 10)),  # x轴标题大小也设为7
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
    limits = c(0, 15),  # 修改：将x轴范围固定为0到7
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