# 基因的信号图、热图
```
#!/bin/bash
set -euo pipefail

# 加载deepTools模块
module load deepTools/3.5.5

# bigWig文件目录（注意这里是目录，不是单个文件）
bw_dir="/public/home/shjiang/project/GR38/IGV_bw/test"

# 参考注释文件（当前脚本未使用，但保留以备后续扩展）
ref_gtf="/public/home/shjiang/project/GR38/genome/hg38.ensGene.gtf"

# 输出目录，若不存在则创建
output_dir="/public/home/shjiang/project/GR38/tss_bw"
mkdir -p "$output_dir"

# 目标基因TSS BED文件路径，请确保文件存在
G6PC3_bed="${output_dir}/G6PC3_Tss.bed"
PPP1R13L_bed="${output_dir}/PPP1R13L_Tss.bed"

# 遍历bw_dir目录下所有.bw文件
for bwfile in "$bw_dir"/*.bw; do
    sample=$(basename "$bwfile" .bw)
    echo "处理样本：$sample"

    # 生成输出文件名
    matrix_file="${output_dir}/${sample}_PPP1R13L.matrix.gz"
    heatmap_file="${output_dir}/${sample}_PPP1R13L.heatmap.png"

    # 运行computeMatrix，计算信号矩阵
    computeMatrix reference-point \
        -S "$bwfile" \
        -R "$PPP1R13L_bed" \
        -a 1500 -b 1500 \
        -p 1 \
        --skipZeros \
        -o "$matrix_file"

    # 运行plotHeatmap，绘制热图
    plotHeatmap -m "$matrix_file" \
        --regionsLabel "PPP1R13L" \
        --refPointLabel "TSS" \
        --xAxisLabel "Distance from TSS (bp)" \
        --colorMap "Blues" \
        --dpi 300 \
        -o "$heatmap_file"

    echo "样本 $sample 处理完成，结果：$matrix_file 和 $heatmap_file"
done

echo "所有样本处理完毕。"

```

# 信号图可视化
![[Pasted image 20250808193256.png]]