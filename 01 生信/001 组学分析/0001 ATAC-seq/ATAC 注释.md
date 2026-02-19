
#ATAC
[[ATAC-seq【上游分析】]]

## 使用ChIPseeker进行peak注释
```R
# 安装必要包
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(c("ChIPseeker", "GenomicFeatures", "TxDb.Hsapiens.UCSC.hg19.knownGene", "clusterProfiler"))

library(ChIPseeker)
library(GenomicFeatures)
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(ggplot2)

# 读取peak文件
peaks <- readPeakFile("your_peaks.bed")

# 使用hg19数据库注释
txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene

# 注释peaks
peakAnno <- annotatePeak(peaks, 
                         tssRegion=c(-3000, 3000),
                         TxDb=txdb,
                         annoDb="org.Hs.eg.db")

# 可视化注释结果
plotAnnoPie(peakAnno)
plotAnnoBar(peakAnno)
vennpie(peakAnno)

# 保存注释结果
write.table(as.data.frame(peakAnno), 
            file="peak_annotations.txt",
            sep="\t", quote=FALSE, row.names=FALSE)

# TSS附近peak分布
covplot(peaks, weightCol="V5")

# 基因注释富集分析
genes <- seq2gene(peaks, tssRegion=c(-1000, 1000), flankDistance=3000, TxDb=txdb)
ego <- enrichGO(genes, OrgDb="org.Hs.eg.db", ont="BP")
dotplot(ego, showCategory=20)
```


## 2. 使用HOMER进行peak注释
```bash
# 安装HOMER (如果尚未安装)
perl /path/to/homer/.//configureHomer.pl -install hg19

# 注释peaks
annotatePeaks.pl your_peaks.bed hg19 > homer_annotations.txt

# 高级注释选项
annotatePeaks.pl your_peaks.bed hg19 -annStats annotation_stats.txt \
  -go gene_ontology \
  -genomeOntology genome_ontology \
  -motif known.motifs \
  -histone > detailed_annotations.txt
```


## 3. 使用bedtools进行基本注释
```bash
# 安装bedtools (如果尚未安装)
# conda install -c bioconda bedtools

# 计算peak与基因特征的最近距离
bedtools closest -a your_peaks.bed \
  -b genes.bed \
  -D b > peaks_nearest_genes.txt

# 计算peak与TSS的重叠
bedtools window -a your_peaks.bed \
  -b tss.bed \
  -w 3000 > peaks_near_tss.txt
```