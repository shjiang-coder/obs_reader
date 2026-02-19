#ATAC
[[ATAC-seq【上游分析】]]

## 网上脚本
[Pipelines-Wrappers/rRNA_dep.sh at master · zhaoshuoxp/Pipelines-Wrappers · GitHub](https://github.com/zhaoshuoxp/Pipelines-Wrappers/blob/master/rRNA_dep.sh)

## 课程PPT
[RU_ATAC.knit](https://rockefelleruniversity.github.io/RU_ATACseq/presentations/slides/RU_ATAC.html#1)


# 数据质控
```
# 创建输出目录（如果不存在）

mkdir -p clean_data logs

  

# 读取 srr.txt 文件并处理每一行

while read -r file; do

    # 处理 R1 文件

    fastp -i "$filepath/${file}_R1.fastq" \

          -o "clean_data/${file}_R1.fastq" \

          --html "clean_data/${file}_fastp_R1.html" \

          --json "clean_data/${file}_fastp_R1.json" \

          --thread 1 \

          --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \

          --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \

          --qualified_quality_phred 20 \

          --length_required 50 \

          1>"logs/${file}_R1_fastp_quality_control.log" 2>&1

  

    # 处理 R2 文件

    fastp -i "$filepath/${file}_R2.fastq" \

          -o "clean_data/${file}_R2.fastq" \

          --html "clean_data/${file}_fastp_R2.html" \

          --json "clean_data/${file}_fastp_R2.json" \

          --thread 1 \

          --adapter_sequence AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \

          --adapter_sequence_r2 AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \

          --qualified_quality_phred 20 \

          --length_required 50 \

          1>"logs/${file}_R2_fastp_quality_control.log" 2>&1

  

done < srr.txt
```


# 比对基因组
```
#BSUB -J call_peak
#BSUB -n 10
#BSUB -R "span[hosts=1]"
#BSUB -o %J.out
#BSUB -e %J.err
#BSUB -q normal

module purge
module load Python/3.6.5
module unload Python/3.8.6
module load Bowtie2/2.5.2
module load SAMtools/1.9
module load parallel/20180222
# 配置参数
REF="/public/home/shjiang/project/wox9/ATAC-seq/genome/Ref"          # 参考基因组索引前缀
THREADS=8                # 线程数
TRIMMED_DIR="/public/home/shjiang/project/wox9/ATAC-seq/rawfastq_map_genome"  # 修剪后Fastq文件目录
OUTPUT_DIR="aligned_bams"     # 输出目录
SAMPLES=("BFFS_1" "BFFS_2" "CHA1_1" "CHA1_2")  # 样本列表

#建立索引
bowtie2-build --threads 1 ref/genome.fa ref/genome \

  1>logs/bowtie2_build.log 2>&1


# 创建输出目录
mkdir -p ${OUTPUT_DIR}


#比对并排序转化为bam文件
for SAMPLE in "${SAMPLES[@]}"; do
    R1="${TRIMMED_DIR}/${SAMPLE}.R1.fastq.gz"
    R2="${TRIMMED_DIR}/${SAMPLE}.R2.fastq.gz"
    OUT_BAM="${OUTPUT_DIR}/${SAMPLE}_sorted.bam"
    
    if [[ ! -f "$R1" || ! -f "$R2" ]]; then
        echo "跳过 ${SAMPLE}: 文件不存在"
        continue
    fi
    
    bowtie2 -p "$THREADS" -x "$REF" -1 "$R1" -2 "$R2" |
    samtools view -bS - |
    samtools sort -@ "$THREADS" -o "$OUT_BAM"
    
    samtools index "$OUT_BAM"
done
```



# Call Peak
```
#BSUB -J call_peak
#BSUB -n 5
#BSUB -R "span[hosts=1]"
#BSUB -o %J.out
#BSUB -e %J.err
#BSUB -q normal


module purge               # 卸载所有已加载的模块
module load Python/3.6.5  # 仅加载 Python 3.6.5
module load MACS2/2.2.7.1  # 加载 MACS2
echo $PYTHONPATH          # 检查 PYTHONPATH 是否仅包含 Python 3.6 相关路径


#macs2 callpeak -t BFFS_1_sorted.bam -f BAMPE -n BFFS_1 \
#--outdir results/ --gsize 2.5e9 --nomodel --shift -100 --extsize 200 \
#--keep-dup 1 -q 0.01


#acs2 callpeak -t BFFS_2_sorted.bam -f BAMPE -n BFFS_2 \
#--outdir results/ --gsize 2.5e9 --nomodel --shift -100 --extsize 200 \
#--keep-dup 1 -q 0.01

#macs2 callpeak -t CHA1_1_sorted.bam -f BAMPE -n CHA1_1 \
#--outdir results/ --gsize 2.5e9 --nomodel --shift -100 --extsize 200 \
#--keep-dup 1 -q 0.01

macs2 callpeak -t CHA1_2_sorted.bam -f BAMPE -n CHA1_2 \
--outdir results/ --gsize 2.5e9 --nomodel --shift -100 --extsize 200 \
--keep-dup 1 -q 0.01
```

# Peak 差异分析
```
# ATAC-seq差异峰分析流程
# 输入：样本信息表 + BAM/Peak文件
# 输出：差异峰结果 + 可视化

### -------------------
### 1. 环境准备
### -------------------
library(DiffBind)    # 核心差异分析包
library(ggplot2)     # 绘图
library(ChIPseeker)  # 峰注释
library(rtracklayer) # 处理基因组坐标
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# 使用 BiocManager 安装 edgeR 和其他必要包
BiocManager::install(c("edgeR", "limma", "DESeq2"))
# 设置工作目录（根据实际修改）
setwd("D:\\sorted_bam")

### -------------------
### 2. 加载样本信息表
### -------------------
# 示例sample_sheet.csv格式：
# SampleID, Condition, Replicate, bamReads, Peaks
library(readr)
sample_info <- read_csv("sample_sheet.csv")
sample_info <- read.csv("sample_sheet.csv", fileEncoding = "UTF-8")%>% 
  mutate(
    bamReads = file.path("D:\sorted_bam", bamReads),  # 自动补全路径
    Peaks = file.path("D:\sorted_bam", Peaks)
  )

# 检查文件是否存在
stopifnot(all(file.exists(sample_info$bamReads)),
          all(file.exists(sample_info$Peaks)))
sample_info$Peaks
sample_info$bamReads
### -------------------
### 3. 创建DBA对象并计数
### -------------------
# 初始化DBA对象
atac_dba <- dba(
  sampleSheet = sample_info,
  peakCaller = "narrow",  # MACS2生成的narrowPeak格式
  config = list(
    doBlacklist = TRUE,   # 过滤ENCODE黑名单区域
    doGreylist = TRUE,    # 过滤测序偏差区域
    DataType = DBA_DATA_GRANGES  # 使用GRanges对象存储峰
  )
)

# 标准化峰集（合并重复样本的峰）
atac_dba <- dba.count(
  atac_dba,
  summits = 250,          # 统一扩展峰宽至500bp（中心±250bp）
  minOverlap = 2,         # 至少2个样本共享的峰才保留
  score = DBA_SCORE_RPKM  # 使用RPKM标准化计数
)

# 查看样本间相关性
plot(atac_dba)  # 热图展示样本相关性

### -------------------
### 4. 标准化与质控
### -------------------
# TMM标准化
atac_dba <- dba.normalize(
  atac_dba,
  method = DBA_ALL_METHODS,  # 自动选择最佳标准化方法
  normalize = DBA_NORM_TMM
)

# PCA分析样本关系
pca <- dba.plotPCA(atac_dba, attributes = DBA_CONDITION)
print(pca)

### -------------------
### 5. 差异分析
### -------------------
# 设置对比组（示例：比较Condition中的"KO" vs "WT"）
atac_dba <- dba.contrast(
  atac_dba,
  contrast = c("Condition", "Pre_Bloom", "Bloom"),
  minMembers = 2  # 每组至少2个重复
)

# 执行差异分析（DESeq2算法）
atac_dba <- dba.analyze(atac_dba)

# 检查差异分析结果概览
dba.show(atac_dba, bContrasts = TRUE)

### -------------------
### 6. 结果提取与注释
### -------------------
# 提取差异峰（FDR < 0.05 & |log2FC| > 1）
diff_peaks <- dba.report(
  atac_dba,
  th = 0.05,
  fold = 1  # log2FC阈值
)

# 转换为数据框方便处理
diff_df <- as.data.frame(diff_peaks)
##########################
BiocManager::install(c("RSQLite"))
if (!requireNamespace("RSQLite", quietly = TRUE)) {
  install.packages("RSQLite")
}
library(RSQLite)
library(ChIPseeker)
library(GenomicFeatures)
library(AnnotationDbi)
library(RSQLite)
library(DBI) 
getwd()
txdb <- loadDb("./TxDb.Ghirsutum.Jin668_HAU_v2.1.sqlite")
con <- dbConnect(RSQLite::SQLite(), TxDb.Ghirsutum.Jin668_HAU_v2.1.sqlite)  # 建立连接
annotatePeak <- dbConnect(RSQLite::SQLite(), "E:/lab/wox9/Bioinformation/ATAC-seq/fin_peak/TxDb.Ghirsutum.Jin668_HAU_v2.1.sqlite")


loadDb("E:/lab/wox9/Bioinformation/ATAC-seq/fin_peak/TxDb.Ghirsutum.Jin668_HAU_v2.1.sqlite")
# 3. 注释峰位点
peak_annotation <- annotatePeak(diff_peaks,
                                tssRegion = c(-2000, 2000),
                                TxDb = txdb,
                                annoDb = NULL)



# 将注释结果转换为数据框并查看
annotation_df <- as.data.frame(peak_annotation)
head(annotation_df)
###########################


# 保存结果
write.csv(diff_df, "diff_peaks_results.csv", row.names = FALSE)
save(atac_dba, file = "ATAC_diffbind_results.RData")

### -------------------
### 7. 可视化
### -------------------
# 火山图
dba.plotVolcano(atac_dba)

# 差异峰热图
dba.plotHeatmap(
  atac_dba,
  contrast = 1,
  correlations = FALSE,
  colScheme = "Blues"
)

# 峰分布饼图
plotAnnoPie(peak_annotation)

```



# Peak 差异分析结果

Ghjin_D03:31275547-31276047
![[Pasted image 20250701220729.png]]

Ghjin_A11:75258041-75258541
![[Pasted image 20250701220835.png]]

Ghjin_A05:65765793-65766293
![[Pasted image 20250701220910.png]]

Ghjin_A13:47702694-47703194
![[Pasted image 20250701221018.png]]

Ghjin_A01:20911885-20912385
![[Pasted image 20250701221139.png]]

Ghjin_D01:18721070-18721570
![[Pasted image 20250701221206.png]]

Ghjin_D08:12585328-12585828
![[Pasted image 20250701221226.png]]

Ghjin_A02:95941654-95942154
![[Pasted image 20250701221551.png]]


# 火山图
![[Pasted image 20250702104722.png]]

# 差异峰图
![[Pasted image 20250702104754.png]]

# 差异峰饼图
![[Pasted image 20250702105011.png]]
