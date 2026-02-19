#ATAC
[[ATAC-seq【上游分析】]]





```
#!/bin/bash

# 样本列表
samples=("CHA1-2")

for sample in "${samples[@]}"; do
  echo "Processing sample: $sample"

  # 激活环境
  conda activate tobias_env

  # 2.10.1 BAM 转 BED
  bedtools bamtobed -i "${sample}.final.bam" > "${sample}.1.bed"
  if [ $? -ne 0 ]; then
    echo "Error in bedtools bamtobed for $sample"
    continue
  fi

  # 2.10.2 去除 9bp gap 误差
  awk -F '\t' 'BEGIN{OFS=FS} {if ($6 == "+") $2 = $2 + 4; else if ($6 == "-") $3 = $3 - 5; print $0}' \
    "${sample}.1.bed" > "${sample}.final.bed"
  if [ $? -ne 0 ]; then
    echo "Error in awk gap correction for $sample"
    continue
  fi

  # 切换模块环境
  module purge
  module load Python/3.6.5
  module load MACS2/2.2.7.1

  # 2.10.3 调用峰
  macs2 callpeak -t "${sample}.final.bed" -n "$sample" -f BED --shift -75 --extsize 150 -nomodel -B --keep-dup=all -g 2.7e9
  if [ $? -ne 0 ]; then
    echo "Error in macs2 callpeak for $sample"
    continue
  fi

  echo "Sample $sample processed successfully."
done

```