
# 步骤一（可读性比较好的文件、文件偏移做的矫正）
```
bedSort Repl_treat_pileup.bdg stdout | \
bedClip stdin ../index/ref.fa.fai stdout | \
perl -ane 'print if $F[1] < $F[2]' > Rep1_treat_pileup.bedGraph

```
# 步骤二（）
```
bedGraphToBig Wig Rep1_treatpileup.bedGraph ../index/ref.fa.fai Repl.bw
```


# reference-point图


## 生物学意义
在 ATAC-seq（Assay for Transposase-Accessible Chromatin using sequencing）分析中，**reference-point 图（参考点分布图）** 是核心可视化结果之一，通常围绕特定的基因组功能位点（如基因转录起始位点 TSS、转录终止位点 TTS、已知的转录因子结合峰中心等）绘制，用于展示染色质开放信号（ATAC-seq 信号）在这些参考点周围的分布模式。其绘制的必要性和意义可从**生物学**和**统计学**两方面解释：

### **一、reference-point 图的核心内容**

reference-point 图的本质是**将所有参考点（如全基因组的 TSS）对齐后，展示 ATAC-seq 信号在参考点上下游固定区域（如 ±3kb）的平均分布模式**，常见形式包括：

  

- **折线图（profile plot）**：展示信号在参考点周围的平均强度变化趋势（如 TSS 上游信号逐渐升高，在 TSS 附近达到峰值，下游逐渐降低）。
- **热图（heatmap）**：以每个参考点为一行，按信号强度着色，展示单个参考点的信号分布（可按信号强度排序，更直观显示群体模式）。

### **二、生物学意义**

1. **验证染色质开放区域与功能元件的关联**  
    基因组的功能元件（如启动子、增强子、绝缘子）通常伴随染色质开放（便于转录因子结合和转录机器组装），而 reference-point 图可直接验证 ATAC-seq 信号是否在这些功能元件周围富集。
    
    - 例如，围绕**基因 TSS（转录起始位点）** 的 reference-point 图中，若在 TSS 上游约 200bp 至下游 500bp 区域出现明显的 ATAC 信号峰，符合 “启动子区域染色质开放以促进转录起始” 的生物学预期，说明数据捕捉到了真实的功能开放区域。
    - 若信号在 TSS 周围无富集（呈随机分布），可能提示实验失败（如转座酶处理不当）或样本异常（如细胞类型污染）。
2. **揭示染色质开放的调控模式**  
    不同生物学状态（如细胞分化、疾病发生、处理干预）下，reference-point 图的信号模式变化可反映染色质开放的调控差异，进而关联基因表达调控。
    
    - 例如：在肿瘤细胞中，原癌基因 TSS 周围的 ATAC 信号峰显著高于正常细胞，提示其启动子区域更开放，可能导致基因过表达，支持 “染色质开放异常驱动肿瘤发生” 的假设。
    - 对比不同转录因子的结合峰中心（参考点）的 ATAC 信号分布，可揭示这些因子的结合是否依赖染色质开放（信号富集则依赖，反之可能通过其他机制结合）。
3. **区分不同类型功能区域的开放特征**  
    不同功能元件（如启动子、增强子）的染色质开放模式存在差异，reference-point 图可帮助区分：
    
    - 启动子（TSS）：通常在参考点附近有**单峰富集**（集中在转录起始位置）；
    - 增强子：可能在参考点（如增强子中心）周围有**宽峰或双峰富集**（因增强子可远离基因启动子发挥作用，开放区域更分散）。

### **三、统计学意义**

1. **验证数据质量与可靠性**  
    reference-point 图是 ATAC-seq 数据质量控制的关键指标：
    
    - 信号在参考点周围的**富集程度**（峰高）和**集中程度**（峰宽）可反映数据的信噪比：高质量数据的信号峰尖锐且显著高于背景（随机区域），低质量数据（如测序深度不足、污染）的信号可能模糊或无富集。
    - 技术重复样本的 reference-point 图应高度一致（信号趋势和峰值位置重合），若差异显著，提示实验重复性差，需排查技术误差。
2. **量化信号分布的统计学差异**  
    通过对 reference-point 图的信号强度进行统计分析（如计算不同组别在参考点周围的平均信号、峰面积、峰值位置），可量化比较组间差异的显著性：
    
    - 例如，使用滑动窗口计算两组样本在 TSS 上游 1kb 区域的平均 ATAC 信号，通过 t 检验或 ANOVA 判断差异是否显著（p<0.05），避免仅依赖视觉判断的主观性。
    - 结合 Bootstrap 抽样或置换检验，可评估信号富集模式的统计学稳健性（如 “TSS 附近信号峰” 是否为随机事件）。
3. **减少个体差异，突出群体规律**  
    单个功能位点（如某个基因的 TSS）的 ATAC 信号可能受随机波动影响，而 reference-point 图通过**汇总全基因组所有同类参考点的信号**，可抵消个体差异，凸显群体层面的一致分布模式（类似 “平均效应”）。例如，单个基因的 TSS 可能因随机噪声无信号，但全基因组 TSS 的平均信号可稳定反映启动子开放特征。
    

### **总结**

reference-point 图的核心价值是**将高通量 ATAC-seq 数据与基因组功能元件关联，通过可视化和量化分析，同时验证数据质量、揭示染色质开放的生物学调控规律，并为后续分析（如 peak 注释、差异开放区域筛选）提供基础**。无论是基础研究（如基因表达调控机制）还是应用研究（如疾病标志物发现），它都是解读 ATAC-seq 数据不可替代的工具。
## 脚本
```
#!/bin/bash
#SBATCH --job-name=ATAC_analysis
#SBATCH --output=logs/slurm_%j.out
#SBATCH --error=logs/slurm_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=24:00:00

module load deepTools/3.5.5

# 配置参数 ======================================================
THREADS=8  # 使用SBATCH分配的CPU数
EFFECTIVE_GENOME_SIZE=2290000000  # 人类基因组约为2.29e9

# 目录设置
BAM_DIR="/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam"
BW_DIR="${BAM_DIR}/bigwig_files"
MATRIX_DIR="${BAM_DIR}/matrix_files"
LOG_DIR="${BAM_DIR}/logs"

# 创建输出目录
mkdir -p "${BW_DIR}" "${MATRIX_DIR}" "${LOG_DIR}"

# 参考文件
REGIONS=(
    "/public/home/shjiang/project/wox9/ATAC-seq/genome/genes_longest.bed6"
    "/public/home/shjiang/project/wox9/ATAC-seq/genome/genes_shuffle.bed6"
)

# 主循环 =======================================================
for BAM_FILE in "${BAM_DIR}"/*.raw.bam; do
    SAMPLE=$(basename "${BAM_FILE}" .raw.bam)
    TIMESTAMP=$(date '+%Y%m%d_%H%M%S')
    
    echo "[${TIMESTAMP}] Start processing sample: ${SAMPLE}"
    
    # 1. 生成BigWig文件 ----------------------------------------
    BW_FILE="${BW_DIR}/${SAMPLE}.bw"
    
    if [[ ! -f "${BW_FILE}" ]]; then
        echo "  Converting BAM to BigWig..."
        bamCoverage \
            --bam "${BAM_FILE}" \
            -o "${BW_FILE}" \
            --effectiveGenomeSize ${EFFECTIVE_GENOME_SIZE} \
            --binSize 50 \
            --normalizeUsing RPKM \
            --numberOfProcessors ${THREADS} \
            --ignoreDuplicates \
            1>"${LOG_DIR}/${SAMPLE}_bamCoverage.log" 2>&1
        
        if [[ $? -ne 0 ]]; then
            echo "[ERROR] bamCoverage failed for ${SAMPLE}"
            continue
        fi
    else
        echo "  BigWig file already exists, skipping..."
    fi
    
    # 2. 计算TSS信号矩阵 ---------------------------------------
    for REGION in "${REGIONS[@]}"; do
        REGION_NAME=$(basename "${REGION}" .bed6)
        MATRIX_FILE="${MATRIX_DIR}/${SAMPLE}_${REGION_NAME}_matrix.gz"
        
        if [[ ! -f "${MATRIX_FILE}" ]]; then
            echo "  Computing matrix for ${REGION_NAME}..."
            computeMatrix reference-point \
                -S "${BW_FILE}" \
                -R "${REGION}" \
                --referencePoint TSS \
                -b 5000 -a 5000 \
                --binSize 50 \
                --numberOfProcessors ${THREADS} \
                --missingDataAsZero \
                -o "${MATRIX_FILE}" \
                1>"${LOG_DIR}/${SAMPLE}_computeMatrix_${REGION_NAME}.log" 2>&1
            
            if [[ $? -ne 0 ]]; then
                echo "[ERROR] computeMatrix failed for ${SAMPLE} on ${REGION_NAME}"
                continue
            fi
        else
            echo "  Matrix file already exists, skipping..."
        fi
    done
    
    # 3. 生成热图 ----------------------------------------------
    HEATMAP_FILE="${MATRIX_DIR}/${SAMPLE}_heatmap.pdf"
    if [[ ! -f "${HEATMAP_FILE}" ]]; then
        echo "  Generating heatmap..."
        plotHeatmap \
            -m "${MATRIX_FILE}" \
            -o "${HEATMAP_FILE}" \
            --missingDataColor "white" \
            --colorMap "viridis" \
            --whatToShow "heatmap and colorbar" \
            1>"${LOG_DIR}/${SAMPLE}_plotHeatmap.log" 2>&1
    fi
    
    echo "[$(date '+%Y%m%d_%H%M%S')] Finished sample: ${SAMPLE}"
done

# 合并所有样本的热图 ===========================================
echo "Generating combined heatmap..."
COMBINED_MATRIX="${MATRIX_DIR}/combined_matrix.gz"
if [[ ! -f "${COMBINED_MATRIX}" ]]; then
    computeMatrix scale-regions \
        -S "${BW_DIR}"/*.bw \
        -R "${REGIONS[0]}" \
        -b 3000 -a 3000 \
        --binSize 50 \
        --numberOfProcessors ${THREADS} \
        -o "${COMBINED_MATRIX}" \
        1>"${LOG_DIR}/combined_computeMatrix.log" 2>&1
fi

plotHeatmap \
    -m "${COMBINED_MATRIX}" \
    -o "${MATRIX_DIR}/combined_heatmap.pdf" \
    --colorMap "RdYlBu_r" \
    --missingDataColor "white" \
    --legendLocation "upper-right" \
    1>"${LOG_DIR}/combined_plotHeatmap.log" 2>&1

echo "[$(date '+%Y%m%d_%H%M%S')] All tasks completed!"
```


#  scale-regions 图
## 生物学意义
## 脚本
```
#!/bin/bash
#SBATCH --job-name=ATAC_analysis
#SBATCH --output=logs/slurm_%j.out
#SBATCH --error=logs/slurm_%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=24:00:00

module load deepTools/3.5.5

# Configuration ======================================================
THREADS=8
EFFECTIVE_GENOME_SIZE=2290000000  # For your organism

# Directory setup
BAM_DIR="/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam"
BW_DIR="${BAM_DIR}/bigwig_files"
MATRIX_DIR="${BAM_DIR}/matrix_files"
LOG_DIR="${BAM_DIR}/logs"
PLOT_DIR="${BAM_DIR}/plots"

# Create output directories
mkdir -p "${BW_DIR}" "${MATRIX_DIR}" "${LOG_DIR}" "${PLOT_DIR}"

# Reference files
REGIONS=(
    "/public/home/shjiang/project/wox9/ATAC-seq/genome/genes_longest.bed6"
    "/public/home/shjiang/project/wox9/ATAC-seq/genome/genes_shuffle.bed6"
)
REGION_NAMES=("genes_longest" "genes_shuffle")

# Step 1: Convert BAM to BigWig with proper normalization
for bam_file in "${BAM_DIR}"/*.raw.bam; do
    sample_name=$(basename "${bam_file}" .raw.bam)
    bw_output="${BW_DIR}/${sample_name}.rpkm.bw"
    
    bamCoverage \
        -b "${bam_file}" \
        -o "${bw_output}" \
        --binSize 50 \
        --normalizeUsing RPKM \
        --effectiveGenomeSize "${EFFECTIVE_GENOME_SIZE}" \
        --ignoreForNormalization chrX chrY \  # Adjust as needed
        --numberOfProcessors "${THREADS}" \
        --extendReads \
        1>"${LOG_DIR}/${sample_name}_bamCoverage.log" 2>&1
done

# Step 2: Analysis for each region
for i in "${!REGIONS[@]}"; do
    REGION="${REGIONS[$i]}"
    REGION_NAME="${REGION_NAMES[$i]}"
    
    # Get all BigWig files
    BIGWIGS=("${BW_DIR}"/*.rpkm.bw)
    
    # Create matrix files
    TSS_MATRIX="${MATRIX_DIR}/combined_TSS_${REGION_NAME}_matrix.gz"
    SCALE_MATRIX="${MATRIX_DIR}/combined_scale_${REGION_NAME}_matrix.gz"
    
    # Reference-point analysis (TSS)
    computeMatrix reference-point \
        -S "${BIGWIGS[@]}" \
        -R "${REGION}" \
        --referencePoint TSS \
        -b 2000 -a 2000 \
        --binSize 50 \
        --skipZeros \
        -o "${TSS_MATRIX}" \
        --numberOfProcessors "${THREADS}" \
        1>"${LOG_DIR}/${REGION_NAME}_TSS_computeMatrix.log" 2>&1
    
    # Scale-regions analysis
    computeMatrix scale-regions \
        -S "${BIGWIGS[@]}" \
        -R "${REGION}" \
        --regionBodyLength 4000 \
        -b 2000 -a 2000 \
        --binSize 50 \
        --skipZeros \
        -o "${SCALE_MATRIX}" \
        --numberOfProcessors "${THREADS}" \
        1>"${LOG_DIR}/${REGION_NAME}_scale_computeMatrix.log" 2>&1

    # Plotting
    plotHeatmap \
        -m "${TSS_MATRIX}" \
        -o "${PLOT_DIR}/${REGION_NAME}_TSS_heatmap.pdf" \
        --colorMap "viridis" \
        --missingDataColor "white" \
        --whatToShow "heatmap and colorbar" \
        --zMin 0 --zMax 10 \
        1>"${LOG_DIR}/${REGION_NAME}_TSS_heatmap.log" 2>&1

    plotHeatmap \
        -m "${SCALE_MATRIX}" \
        -o "${PLOT_DIR}/${REGION_NAME}_gene_body_heatmap.pdf" \
        --colorMap "RdYlBu_r" \
        --missingDataColor "white" \
        --whatToShow "heatmap and colorbar" \
        --zMin 0 --zMax 5 \
        1>"${LOG_DIR}/${REGION_NAME}_gene_body_heatmap.log" 2>&1
done

echo "[$(date '+%Y%m%d_%H%M%S')] Analysis completed!"
```


# Count定量
```
# 加载必要的包
library(ggplot2)

# 创建数据
gene_data <- data.frame(
  Sample = c("Sample1", "Sample2", "Sample3", "Sample4"),
  Count = c(28, 8, 222, 228),
  Group = c("A", "A", "B", "B")  # 可选分组
)

# 查看数据
print(gene_data)

# 创建基础柱状图
p1 <- ggplot(gene_data, aes(x = Sample, y = Count)) +
  geom_bar(stat = "identity", fill = "#4DBBD5", alpha = 0.8, width = 0.6) +
  labs(title = "RNA Quantification Counts",
       subtitle = "Gene: Ghjin_A12g032670",
       x = "Samples",
       y = "Read Count") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "gray50"),
    axis.text = element_text(size = 11),
    axis.title = element_text(size = 12)
  )

print(p1)
```