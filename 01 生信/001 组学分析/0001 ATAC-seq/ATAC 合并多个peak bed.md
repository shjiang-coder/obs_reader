

```
#!/bin/bash

  

# 定义输入文件路径（相对路径）

REp1="BFFS_1_results/BFFS_1_cutoff_peaks.narrowPeak"

REp2="BFFS_2_results/BFFS_2_cutoff_peaks.narrowPeak"

REp3="CHA1_1_results/CHA1_1_cutoff_peaks.narrowPeak"

REp4="CHA1_2_results/CHA1_2_cutoff_peaks.narrowPeak"

  

# 染色体长度文件，用于bedtools排序

gtf="/public/home/shjiang/project/wox9/ATAC-seq/genome/Ref.fa.fai"

  

# 合并所有bed文件

cat "$REp1" "$REp2" "$REp3" "$REp4" > cat_peaks.bed

  

# 按照基因组染色体顺序排序

bedtools sort -i cat_peaks.bed -g "$gtf" > cat_sorted_peaks.bed

  

# 合并重叠的峰

bedtools merge -i cat_sorted_peaks.bed > merged_peaks.bed

  

# 转换为 SAF 格式，用于 featureCounts 定量

# SAF格式字段依次为：GeneID, Chr, Start, End, Strand

awk 'OFS="\t" {print $1":"$2+1"-"$3, $1, $2+1, $3, "."}' merged_peaks.bed > merged_peaks.saf

  

echo "转换完成，生成文件：merged_peaks.saf"
```