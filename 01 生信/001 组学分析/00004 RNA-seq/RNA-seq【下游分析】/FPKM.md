#RNA
[[RNA-seq]]
# 基因长度文件
## 脚本
```R
# 基因长度计算脚本（适用于RStudio直接运行）
# 功能：从GFF/GTF文件中提取基因信息，计算外显子总长度，并输出结果

# 设置工作目录（根据实际情况修改）
setwd("E:\\PlantTB")

# 加载必要的包
library(GenomicFeatures)
library(rtracklayer)
library(parallel)
library(ggplot2)
library(dplyr)

# === 交互式参数设置 ===
cat("=== 基因长度计算工具 ===\n")

# 输入文件（交互式选择或固定路径）
input_file <- file.choose()  # 弹出文件选择对话框
# 或直接指定路径：input_file <- "E:\\PlantTB\\Ref_geneid.gff"

# 输出文件路径
output_file <- file.path(dirname(input_file), "gene_length.csv")
plot_file <- file.path(dirname(input_file), "gene_length_distribution.png")

# 文件格式检测（自动判断或手动设置）
file_ext <- tolower(tools::file_ext(input_file))
if (file_ext %in% c("gff", "gtf")) {
  file_format <- file_ext
} else {
  file_format <- "gff3"  # 默认格式，可手动修改
  cat("警告: 无法自动检测文件格式，使用默认格式: gff\n")
}

# 并行计算核心数
n_cores <- floor(0.75 * detectCores())
cat("使用", n_cores, "个CPU核心进行并行计算\n")

# 详细日志（设为TRUE显示详细信息）
verbose <- TRUE


### === 核心计算流程（与原脚本一致）===
if (verbose) {
  cat("输入文件:", input_file, "\n")
  cat("输出文件:", output_file, "\n")
  cat("文件格式:", file_format, "\n")
  cat("========================\n")
}

# 检查输入文件是否存在
if (!file.exists(input_file)) {
  stop(paste("错误: 输入文件不存在 -", input_file))
}

# 创建TxDb对象
tryCatch({
  if (verbose) cat("正在解析注释文件...\n")
  
  txdb <- makeTxDbFromGFF(input_file, format=file_format)
  
  if (verbose) cat("成功创建TxDb对象\n")
}, error = function(e) {
  if (verbose) cat("尝试使用rtracklayer直接导入...\n")
  
  # 备选方案：使用rtracklayer导入并手动构建GRangesList
  gff <- import(input_file)
  
  # 提取基因和外显子信息
  genes <- gff[mcols(gff)$type == "gene"]
  exons <- gff[mcols(gff)$type == "exon"]
  
  # 建立基因和外显子的映射关系
  gene_exon_map <- lapply(names(genes), function(geneid) {
    gene_exons <- exons[mcols(exons)$geneid == geneid]
    if (length(gene_exons) == 0) return(NULL)
    gene_exons
  })
  
  names(gene_exon_map) <- names(genes)
  gene_exon_map <- gene_exon_map[!sapply(gene_exon_map, is.null)]
  
  if (length(gene_exon_map) == 0) {
    stop("无法从输入文件中提取基因-外显子关系")
  }
  
  if (verbose) {
    cat("使用备选方法构建了基因-外显子关系\n")
    cat("成功提取", length(gene_exon_map), "个基因的外显子信息\n")
  }
  
  # 存储到全局环境中供后续使用
  exons_gene <<- GRangesList(gene_exon_map)
  txdb <<- NULL
})

# 如果txdb不为空，使用标准方法提取外显子
if (!is.null(txdb)) {
  # 提取基因外显子
  tryCatch({
    exons_gene <- exonsBy(txdb, by="gene")
    if (verbose) {
      cat("成功提取", length(exons_gene), "个基因的外显子信息\n")
    }
  }, error = function(e) {
    stop(paste("提取外显子失败:", e$message))
  })
}

# 检查是否有外显子数据
if (length(exons_gene) == 0) {
  stop("没有找到有效的外显子数据")
}

# 创建集群进行并行计算
if (verbose) {
  cat("开始并行计算基因外显子长度...\n")
  cat("使用", n_cores, "个CPU核心\n")
}

cl <- makeCluster(n_cores)

# 在每个集群节点加载必要的包
clusterEvalQ(cl, {
  library(GenomicRanges)
})

# 计算外显子长度（去除重叠部分）
exons_gene_lens <- parLapply(cl, exons_gene, function(x) {
  if (length(x) == 0) return(0)
  sum(width(reduce(x)))
})

# 关闭集群
stopCluster(cl)

if (verbose) cat("计算完成，正在处理结果...\n")

# 转换为数据框
geneid_efflen <- data.frame(
  geneid = names(exons_gene_lens),
  efflen = unlist(exons_gene_lens)
)

# 移除长度为0的基因
geneid_efflen <- geneid_efflen[geneid_efflen$efflen > 0, ]

# 保存结果
write.csv(geneid_efflen, file=output_file, row.names=FALSE)

if (verbose) {
  cat("基因外显子长度结果已保存到:", output_file, "\n")
  cat("共处理", nrow(geneid_efflen), "个基因\n")
}

# 生成长度分布图
try {
  # 计算统计摘要
  length_summary <- summary(geneid_efflen$efflen)
  
  # 创建分布图
  p <- ggplot(geneid_efflen, aes(x=efflen)) +
    geom_histogram(bins=50, fill="skyblue", color="black") +
    scale_x_log10() +  # 使用对数尺度以便更好地展示分布
    labs(title="基因外显子长度分布",
         x="外显子长度 (log scale)",
         y="基因数量") +
    theme_minimal() +
    # 添加统计信息
    annotate("text", x=Inf, y=Inf, hjust=1, vjust=1, 
             label=paste("中位数:", round(length_summary["Median"]),
                         "\n平均:", round(length_summary["Mean"]),
                         "\n最小:", round(length_summary["Min."]),
                         "\n最大:", round(length_summary["Max."])),
             size=3, color="red")
  
  # 保存图形
  ggsave(plot_file, plot=p, width=10, height=7, dpi=300)
  
  if (verbose) {
    cat("基因长度分布图已保存到:", plot_file, "\n")
  }
  
  # 在RStudio中显示图形
  print(p)
} catch (e) {
  warning("生成分布图失败:", e$message)
}

if (verbose) cat("程序执行完成\n")


```


## 输入文件
![[TM1_NBI.annotation.gff3]]

## 输出文件

![[gene_length.csv]]



# 批量处理FPKM

## 只保留全长转录本的gene_id
```bash
awk '/\.exon1/ && !/\.exon1[0-9]/' BFFS-1.Genecounts > BFFS-1_exon1.Genecounts
```

## 剔除gene_id 其他内容
```bash
awk -F'\t' '{
    # 对第一列进行替换
    match($1, /evm\.model\.([^.]+)\..*/, arr)
    if (arr[1] != "") {
        $1 = arr[1]
    }
    print $0
}' OFS='\t' BFFS-1_exon1.Genecounts > BFFS-1_dusk.Genecounts

```

## 运行脚本1
```
Rscript 1.add_geneid_from.R /public/home/shjiang/project/wox9/RNA-seq/NBI_rna_analysis/Genecounts/count/BFFS-1_dusk.Genecounts
```

## 运行脚本2
```
Rscript 2.RNA_fpkm.R /public/home/shjiang/project/wox9/RNA-seq/NBI_rna_analysis/Genecounts/count/BFFS-1_dusk_tmp.xlsx gene_length.csv
```


# 合并所有原始count
## 脚本
```
#!/usr/bin/env python3

import os

import argparse

import pandas as pd

from pathlib import Path

from typing import List, Dict, Tuple

  

def parse_arguments():

    """解析命令行参数"""

    parser = argparse.ArgumentParser(description='整合多个RNA-seq定量文件为表达矩阵')

    parser.add_argument('-i', '--input', required=True, help='输入目录，包含所有定量文件')

    parser.add_argument('-o', '--output', required=True, help='输出表达矩阵文件路径')

    parser.add_argument('-p', '--pattern', default='*.tsv', help='文件匹配模式，例如"*.tsv"或"*.counts"')

    parser.add_argument('--header', action='store_true', help='定量文件是否包含表头')

    parser.add_argument('--gene_col', type=int, default=0, help='基因ID所在列的索引（从0开始）')

    parser.add_argument('--count_col', type=int, default=1, help='表达量所在列的索引（从0开始）')

    parser.add_argument('--sep', default='\t', help='文件分隔符，默认为制表符')

    parser.add_argument('--skip_rows', type=int, default=0, help='跳过文件开头的行数')

    return parser.parse_args()

  

def read_counts_file(file_path: Path, gene_col: int, count_col: int,

                     header: bool, sep: str, skip_rows: int) -> pd.DataFrame:

    """读取单个定量文件并返回基因表达量数据框"""

    try:

        # 读取文件

        df = pd.read_csv(file_path, sep=sep, header=0 if header else None, skiprows=skip_rows)

        # 提取基因ID和表达量列

        if gene_col >= len(df.columns) or count_col >= len(df.columns):

            raise ValueError(f"列索引超出范围：文件 {file_path} 只有 {len(df.columns)} 列")

        # 使用样本名作为列名（去除文件扩展名）

        sample_name = file_path.stem

        # 选择基因ID列和表达量列，并设置列名

        counts_df = df.iloc[:, [gene_col, count_col]].copy()

        counts_df.columns = ['gene_id', sample_name]

        return counts_df

    except Exception as e:

        print(f"读取文件 {file_path} 时出错: {e}")

        return pd.DataFrame(columns=['gene_id'])

  

def merge_counts_files(file_paths: List[Path], gene_col: int, count_col: int,

                       header: bool, sep: str, skip_rows: int) -> pd.DataFrame:

    """整合多个定量文件为一个表达矩阵"""

    all_counts = []

    # 读取所有文件

    for file_path in file_paths:

        counts_df = read_counts_file(file_path, gene_col, count_col, header, sep, skip_rows)

        if not counts_df.empty:

            all_counts.append(counts_df)

    if not all_counts:

        raise ValueError("没有成功读取任何文件")

    # 合并所有数据框，使用outer join保留所有基因

    merged_df = all_counts[0]

    for df in all_counts[1:]:

        merged_df = pd.merge(merged_df, df, on='gene_id', how='outer')

    # 将基因ID列设置为索引

    merged_df.set_index('gene_id', inplace=True)

    # 按基因名排序

    merged_df.sort_index(inplace=True)

    # 将缺失值填充为0

    merged_df.fillna(0, inplace=True)

    return merged_df

  

def main():

    args = parse_arguments()

    # 获取所有匹配的文件

    input_dir = Path(args.input)

    file_paths = list(input_dir.glob(args.pattern))

    if not file_paths:

        raise FileNotFoundError(f"在目录 {args.input} 中未找到匹配 {args.pattern} 的文件")

    print(f"找到 {len(file_paths)} 个定量文件")

    # 整合表达矩阵

    try:

        merged_df = merge_counts_files(

            file_paths=file_paths,

            gene_col=args.gene_col,

            count_col=args.count_col,

            header=args.header,

            sep=args.sep,

            skip_rows=args.skip_rows

        )

        # 保存表达矩阵

        merged_df.to_csv(args.output, sep='\t', na_rep='nan')

        print(f"表达矩阵已保存至 {args.output}")

        print(f"矩阵维度: {merged_df.shape} (基因数 x 样本数)")

    except Exception as e:

        print(f"整合表达矩阵时出错: {e}")

  

if __name__ == "__main__":

    main()
```

## 运行脚本命令
```
/merge_expression_matrix.py -i /public/home/shjiang/project/wox9/RNA-seq/NBI_rna_analysis/Genecounts/dusk -o merged_counts.tsv -p "*.Genecounts" --gene_col 0 --count_col 
```

## 输入文件
![[BFFS-1_dusk.genecounts]]

## 输出文件
![[merged_counts 1.tsv]]




## 下游全部脚本

fpkm.sh
```
#!/bin/bash
# 加载R环境（根据实际环境调整）
# module load R/4.3.2

# 设置前缀路径，建议放在脚本开头统一定义
prefix="/VOSNE/swzheng/result/Genecounts/B_count"

# 创建日志目录（如果不存在）
mkdir -p logs

echo "===== 开始FPKM预处理（调用1.add_geneid_from.R） ====="
# 遍历所有.Genecounts文件，调用R脚本处理
for filepath in "${prefix}"/*.Genecounts; do
    sample_file=$(basename "$filepath")
    sample_id="${sample_file%%.*}"
    echo "[INFO] 处理样本文件：$sample_file"
    echo "[INFO] 样本ID：$sample_id"

    # 运行R脚本，标准输出和错误输出重定向到日志文件
    Rscript 1.add_geneid_from.R "$filepath" > "./logs/${sample_id}.log" 2>&1

    if [ $? -ne 0 ]; then
        echo "[ERROR] R脚本处理失败：$sample_file，详情见 ./logs/${sample_id}.log"
    else
        echo "[SUCCESS] 处理完成：$sample_file"
    fi
done

# 等待所有任务完成
sleep 10
wait

echo "===== 开始FPKM转化（调用2.RNA_fpkm.R，后台运行） ====="
# 遍历所有_tmp.xlsx文件，调用另一个R脚本，后台运行
for filepath in "${prefix}"/*_tmp.xlsx; do
    sample_file=$(basename "$filepath")
    sample_id="${sample_file%%.*}"
    echo "[INFO] 处理文件：$sample_file"
    echo "[INFO] 样本ID：$sample_id"

    Rscript 2.RNA_fpkm.R "$filepath" gene_length.csv > "./logs/${sample_id}.log" 2>&1 &

    echo "[INFO] 已启动后台任务：$sample_file"
done

# 等待所有后台任务完成
wait

echo "===== 添加fpkm文件表头 ====="
# 给所有fpkm.txt文件第一行添加表头 geneid
for file in "${prefix}"/*fpkm.txt; do
    if [ -f "$file" ]; then
        sed -i '1s/^/geneid\t/' "$file"
        echo "[INFO] 添加表头：$file"
    else
        echo "[WARN] 文件不存在：$file"
    fi
done

echo "===== 去除fpkm文件第一列 ====="
# 去除所有fpkm.txt文件的第一列，保留后续列
for file in "${prefix}"/*fpkm.txt; do
    if [ -f "$file" ]; then
        cut -f2- "$file" > "${file}.tmp" && mv "${file}.tmp" "$file"
        echo "[INFO] 去除第一列：$file"
    else
        echo "[WARN] 文件不存在：$file"
    fi
done

echo "===== 运行Python脚本 total.python ====="
python total.python
if [ $? -ne 0 ]; then
    echo "[ERROR] Python脚本执行失败"
else
    echo "[SUCCESS] Python脚本执行完成"
fi

echo "===== 合并geneid列和FPKM数据 ====="
# 给 A1.Genecounts 第一列加标题 geneid
(echo geneid; cut -f1 B1.Genecounts) > tmp_geneid_col.txt

# 横向合并新列和 all_fpkm.txt，制表符分隔
paste tmp_geneid_col.txt all_fpkm.txt > B_FPKM.txt

# 删除临时文件
rm tmp_geneid_col.txt

echo "===== 脚本执行完毕 ====="

```