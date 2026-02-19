#ATAC
[[ATAC-seq【上游分析】]]


```
#!/bin/bash

module load SAMtools/1.9
module load deepTools/3.5.5
module load libffi

# 样本列表，根据实际修改
samples=("Repl" "Rep2")

# 1. 对每个样本做索引和 bamCoverage
for sample in "${samples[@]}"; do
  echo "Processing sample: $sample"

  bam_file="${sample}.uniq_fin.bam"
  output_bw="${sample}.bw"

  # 建立索引
  samtools index "$bam_file"
  if [ $? -ne 0 ]; then
    echo "samtools index failed for $sample"
    continue
  fi

  # 生成 bigWig 文件
  bamCoverage --bam "$bam_file" \
              --ignoreDuplicates \
              --centerReads \
              --normalizeUsing RPKM \
              -o "$output_bw"
  if [ $? -ne 0 ]; then
    echo "bamCoverage failed for $sample"
    continue
  fi

  echo "Sample $sample processed successfully."
done

# 2. 统一执行 computeMatrix 和 plotHeatmap
# 注意：这里的 bw 文件名要和上面生成的保持一致
bw_files=()
for sample in "${samples[@]}"; do
  bw_files+=("${sample}.bw")
done

# 生成 computeMatrix 命令参数
bw_list=$(printf " %s" "${bw_files[@]}")

computeMatrix reference-point -S $bw_list -R ../index/ref.gtf -a 3000 -b 3000 -p 1 -o tss.matrix.gz
if [ $? -ne 0 ]; then
  echo "computeMatrix failed"
  exit 1
fi

plotHeatmap -m tss.matrix.gz -o tss.heatmap.png
if [ $? -ne 0 ]; then
  echo "plotHeatmap failed"
  exit 1
fi

echo "All samples processed and heatmap generated successfully."

```

# TSS 距离柱状图
## 脚本
```
# 加载必要的库
library(ggplot2)
setwd("E:\\baimaike_peak\\2.peak注释")
# 读取数据
data <- read.table("all_word_feq.txt", header=TRUE)

# 简单柱状图
ggplot(data, aes(x=Distance_bin, y=Count)) +
  geom_bar(stat="identity", fill="steelblue") +
  theme_minimal() +
  labs(title="Distribution of peaks upstream of TSS",
       x="Distance upstream of TSS (bp)",
       y="Number of peaks") +
  theme(axis.text.x = element_text(angle=45, hjust=1))

# 多样本柱状图
library(tidyr)
data_long <- gather(data, key="Sample", value="Count", -Distance_bin)

ggplot(data_long, aes(x=Distance_bin, y=Count, fill=Sample)) +
  geom_bar(stat="identity", position="dodge") +
  theme_minimal() +
  labs(title="Peak distribution upstream of TSS by sample",
       x="Distance upstream of TSS (bp)",
       y="Number of peaks") +
  theme(axis.text.x = element_text(angle=45, hjust=1))




  
# 去掉所有网格线，加边框
ggplot(data_long, aes(x=Distance_bin, y=Count, fill=Sample)) +
  geom_bar(stat="identity", position="dodge") +
  theme_minimal() +
  labs(title="Peak distribution upstream of TSS by sample",
       x="Distance upstream of TSS (bp)",
       y="Number of peaks") +
  theme(
    axis.text.x = element_text(angle=45, hjust=1),
    panel.grid = element_blank(),          # 去掉所有网格线
    panel.border = element_rect(color = "black", fill = NA, size = 1)  # 加外边框
  )

```

## 可视化
![[Pasted image 20250730174625.png]]
