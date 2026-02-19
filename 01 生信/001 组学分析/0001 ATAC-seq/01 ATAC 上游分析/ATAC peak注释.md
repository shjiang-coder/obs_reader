
## 可视化
![[Pasted image 20250730164609.png]]

## 脚本
```
library(ChIPseeker)
library(GenomicFeatures)

# 设置工作目录
setwd("E:/baimaike_peak")

# 定义输入文件和样本名称
gtfFile <- "Jin668.gtf"
peakFile <- "BFFS_1_peaks.narrowPeak"  # 请替换为你的peak文件名
name <- "Pro Bloom"  # 样本名称

# 构建TxDb对象
tx <- makeTxDbFromGFF(file = gtfFile)

# 读取peak文件
peak <- readPeakFile(peakFile, as = "GRanges")

# 处理peak的元数据列
d <- mcols(peak)
if (ncol(d) == 1) {
  colnames(d) <- "peakName"
} else if (ncol(d) == 7) {
  colnames(d) <- c("peakName", "score", "strand", "fold_enrichment", "-log10(pvalue)", "-log10(qvalue)", "relative_summit_position")
  d <- d[, -3]  # 去掉strand列
  mcols(peak) <- d
}

# 注释peak，TSS上下游3000bp范围
peakAnno <- annotatePeak(peak, tssRegion = c(-3000, 3000), TxDb = tx)

# 生成pdf图
pdf(file = paste0(name, ".peakAnnotation.pdf"))
plotAnnoPie(peakAnno, main = paste0(name, "\nDistribution of Peaks"), line = -8)
dev.off()

# 生成png图
png(file = paste0(name, ".peakAnnotation.png"), width = 1200, height = 1200, res = 150)
plotAnnoPie(peakAnno, main = paste0(name, "\nDistribution of Peaks"), line = -8)
dev.off()

# 输出注释结果表格
peakAnno.result <- as.data.frame(peakAnno)
write.table(peakAnno.result, file = paste0(name, ".peakAnno.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

```




# 批量peak注释

```
library(ChIPseeker)
library(GenomicFeatures)

# 设置工作目录
setwd("E://Sox11")

# 定义输入文件和样本名称
gtfFile <- "hg38.ensGene.gtf"
peakFiles <- c(
  "ERR4470993_peaks.narrowPeak",
  "ERR4470994_peaks.narrowPeak",
  "ERR4470995_peaks.narrowPeak",
  "ERR4470996_peaks.narrowPeak",
  "ERR4470997_peaks.narrowPeak",
  "ERR4470998_peaks.narrowPeak",
  "ERR4470999_peaks.narrowPeak",
  "ERR4471000_peaks.narrowPeak",
  "ERR4471001_peaks.narrowPeak",
  "ERR4471002_peaks.narrowPeak"
)

# 构建TxDb对象（只需执行一次）
tx <- makeTxDbFromGFF(file = gtfFile)

# 循环处理每个peak文件
for (peakFile in peakFiles) {
  
  # 从文件名提取样本名（去掉"_peaks.narrowPeak"后缀）
  name <- gsub("_peaks.narrowPeak", "", peakFile)
  
  cat("Processing:", name, "\n")
  
  # 读取peak文件，转换为GRanges对象
  peak <- readPeakFile(peakFile, as = "GRanges")
  
  # 处理peak的元数据列，统一列名
  d <- mcols(peak)
  if (ncol(d) == 1) {
    colnames(d) <- "peakName"
  } else if (ncol(d) == 7) {
    colnames(d) <- c("peakName", "score", "strand", "fold_enrichment", 
                     "-log10(pvalue)", "-log10(qvalue)", "relative_summit_position")
    d <- d[, -3]  # 去掉strand列
    mcols(peak) <- d
  }
  
  # 注释peak，TSS上下游3000bp范围
  peakAnno <- annotatePeak(peak, tssRegion = c(-3000, 3000), TxDb = tx)
  
  # 生成pdf格式的注释饼图
  pdf(file = paste0(name, ".peakAnnotation.pdf"))
  plotAnnoPie(peakAnno, main = paste0(name, "\nDistribution of Peaks"), line = -8)
  dev.off()
  
  # 生成png格式的注释饼图
  png(file = paste0(name, ".peakAnnotation.png"), width = 1200, height = 1200, res = 150)
  plotAnnoPie(peakAnno, main = paste0(name, "\nDistribution of Peaks"), line = -8)
  dev.off()
  
  # 输出注释结果为tsv文件
  peakAnno.result <- as.data.frame(peakAnno)
  write.table(peakAnno.result, file = paste0(name, ".peakAnno.tsv"), 
              sep = "\t", row.names = FALSE, quote = FALSE)
  
  cat("Finished:", name, "\n\n")
}

cat("All samples processed!\n")

```


![[Pasted image 20250817180904.png]]