# 获取拟南芥蛋白质序列
```
cp   
```

# 序列建库比对
```
makeblastdb -in at_proteins.fasta \
            -dbtype prot \
            -out arabidopsis_protein_db \
            -parse_seqids \
            -title "TAIR10 Protein DB"

```

# 提取最佳的基因
```
sort -k1,1 -k12,12nr At_down_gene_results.txt | awk '!seen[$1]++' > top_At_down_gene_results.txt
```

# R语言进行基因名称替换
```R
#!/usr/bin/env Rscript

# 安装必要包（若未安装）
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
if (!require("org.At.tair.db"))
  BiocManager::install("org.At.tair.db")

# 加载包
library(org.At.tair.db)
setwd("E:\\baimaike_peak\\2.peak注释\\名称注释")
# 读取输入文件
args <- commandArgs(trailingOnly = TRUE)
input_file <- ifelse(length(args) > 0, args[1], "down_gene_At_id.txt")  # 默认输入文件名
output_file <- "down_gene_id_conversion_results.tsv"

# 读取基因ID（自动去除版本号）
gene_ids <- readLines(input_file)
gene_ids_clean <- sub("\\..*", "", gene_ids)  # 移除.1/.2等版本后缀

# 批量转换ID
gene_info <- select(
  org.At.tair.db,
  keys = gene_ids_clean,
  keytype = "TAIR",
  columns = c("SYMBOL", "GENENAME")
)

# 合并原始ID和转换结果
result <- data.frame(
  Original_ID = gene_ids,
  TAIR_ID = gene_ids_clean,
  gene_info[match(gene_ids_clean, gene_info$TAIR), c("SYMBOL", "GENENAME")]
)

# 输出结果到文件
write.table(result, file = output_file, sep = "\t", quote = FALSE, row.names = FALSE)

# 打印前5行预览
cat("\nConversion completed! First 5 rows:\n")
print(head(result, 5))
cat("Full results saved to:", output_file, "\n")

```

# 排序python 脚本（oder_gene_name.py）

```
top_file = "top_At_down_gene_results.txt"
down_file = "down_gene_name.txt"
output_file = "down_gene_name_sorted.txt"

# 读取top文件第二列基因顺序
order = []
with open(top_file) as f:
    for line in f:
        parts = line.strip().split()
        if len(parts) >= 2:
            order.append(parts[1])

# 读取down_gene_name.txt，建立基因名到整行的映射
gene_to_line = {}
with open(down_file) as f:
    for line in f:
        parts = line.strip().split(None, 1)  # 按第一个空白分割，第一列基因名，剩余整行
        if len(parts) >= 1:
            gene = parts[0]
            gene_to_line[gene] = line.strip()

# 根据order顺序输出对应整行
with open(output_file, "w") as out:
    for gene in order:
        if gene in gene_to_line:
            out.write(gene_to_line[gene] + "\n")

print(f"已根据 {top_file} 第二列顺序，生成排序后的文件：{output_file}")

```