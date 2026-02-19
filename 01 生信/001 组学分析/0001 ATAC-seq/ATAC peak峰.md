

## 脚本
```
[# 加载必要的包
library(ggplot2)
library(GenomicRanges)
library(GenomeInfoDb)
library(ggbio)
library(circlize)
library(ComplexHeatmap)
library(EnrichedHeatmap)
library(TxDb.Hsapiens.UCSC.hg38.knownGene) # 替换为你的基因组版本
library(org.Hs.eg.db)


library(BiocManager)
BiocManager::install("GenomicRanges")


# 设置基因组版本
txdb <- TxDb.Hsapiens.UCSC.hg38.knownGene
seqlevelsStyle(txdb) <- "UCSC" # 统一染色体命名风格

# 1. 加载ATAC-seq数据
GL3_peaks <- import("GL3_peaks.bed") # 替换为你的文件
DGL3_peaks <- import("DGL3_peaks.bed") 

# 2. 加载RNA-seq差异基因
diff_genes <- read.table("diff_genes.txt", header=TRUE) # 包含logFC, pvalue等列
diff_genes_gr <- makeGRangesFromDataFrame(diff_genes, keep.extra.columns=TRUE)

# 3. 加载基因密度数据
gene_density <- genomicDensity(genes(txdb), width=1e6) # 1Mb窗口计算基因密度



# 设置颜色
col_fun <- colorRamp2(c(-4, 0, 4), c("blue", "white", "red"))

# 初始化circos图
pdf("multiomics_circos.pdf", width=10, height=10)
circos.initializeWithIdeogram(species="hg38")

# 第一层：基因密度
circos.genomicTrack(gene_density, 
                    panel.fun = function(region, value, ...) {
                      circos.genomicLines(region, value, 
                                          area=TRUE, 
                                          col="darkgreen", 
                                          baseline=0)
                    }, track.height=0.1)

# 第二层：GL3 ATAC peaks分布
circos.genomicDensity(GL3_peaks, col=c("#FF000080"), track.height=0.1)

# 第三层：DGL3 ATAC peaks分布
circos.genomicDensity(DGL3_peaks, col=c("#0000FF80"), track.height=0.1)

# 第四层：差异基因分布
circos.genomicTrack(diff_genes_gr, 
                    panel.fun = function(region, value, ...) {
                      circos.genomicPoints(region, value$logFC, 
                                           pch=16, 
                                           cex=0.5, 
                                           col=col_fun(value$logFC))
                    }, track.height=0.15)

# 第五层：差异ATAC peaks分布
diff_peaks <- subsetByOverlaps(GL3_peaks, DGL3_peaks, invert=TRUE) # 示例差异peak获取
circos.genomicTrack(diff_peaks, 
                    panel.fun = function(region, value, ...) {
                      circos.genomicRect(region, value, 
                                         ytop=1, ybottom=0, 
                                         col="purple", 
                                         border=NA)
                    }, track.height=0.05)

# 添加图例
lgd <- Legend(at=c("Gene density", "GL3 ATAC", "DGL3 ATAC", "Diff genes", "Diff peaks"), 
              legend_gp=gpar(fill=c("darkgreen", "#FF000080", "#0000FF80", "red", "purple")))
draw(lgd, x=unit(0.85, "npc"), y=unit(0.7, "npc"))

circos.clear()
dev.off()


# 创建基因组坐标轴
p <- ggplot() + 
  layout_karyogram(genome="hg38", cytobands=TRUE) +
  theme_minimal()

# 添加各层数据
pdf("multiomics_linear.pdf", width=15, height=8)

# 1. 基因密度
p <- p + layout_karyogram(data=gene_density, 
                          geom="line", 
                          ylim=c(0, max(gene_density$score)), 
                          aes(y=score), 
                          color="darkgreen") +
  labs(y="Gene density")

# 2. ATAC peaks分布
p <- p + layout_karyogram(data=GL3_peaks, 
                          geom="rect", 
                          rect.height=0.2, 
                          fill="#FF000080") +
  layout_karyogram(data=DGL3_peaks, 
                   geom="rect", 
                   rect.height=0.2, 
                   fill="#0000FF80", # 加载必要的包
library(ggplot2)
library(GenomicRanges)
library(GenomeInfoDb)
library(ggbio)
library(circlize)
library(ComplexHeatmap)
library(EnrichedHeatmap)
library(TxDb.Hsapiens.UCSC.hg38.knownGene) # 替换为你的基因组版本
library(org.Hs.eg.db)

getwd()
library(BiocManager)
BiocManager::install("ggbio")
BiocManager::install("rtracklayer")

library(rtracklayer)

setwd("E:\\baimaike_peak")
# 设置基因组版本

# 安装并加载txdbmaker
if (!requireNamespace("txdbmaker", quietly=TRUE)) {
  BiocManager::install("txdbmaker")
}
library(txdbmaker)
library(GenomeInfoDb)

# 创建TxDb对象
txdb <- makeTxDbFromGFF("Jin668.gtf", format="gtf")

# 添加基因组版本信息（可选）
genome(txdb) <- "Jin668_v1"

# 设置染色体命名风格








# 1. 加载ATAC-seq数据
After_bloom_peaks <- import("CHA1-1_summits.bed") # 替换为你的文件
Pro_bloom_peaks <- import("BFFS_1_summits.bed") 

# 2. 加载RNA-seq差异基因
diff_genes <- read.table("diff_genes.txt", header=TRUE) # 包含logFC, pvalue等列
diff_genes_gr <- makeGRangesFromDataFrame(diff_genes, keep.extra.columns=TRUE)
colnames(diff_genes)
# 3. 加载基因密度数据
# 提取基因GRanges
gr_genes <- genes(txdb)

# 计算基因密度，窗口大小1Mb
gene_density <- genomicDensity(gr_genes, window.size = 1e6)
gene_density

# 初始化circos图
pdf("multiomics_circos_with_chromosomes.pdf", width=10, height=10)
circos.clear()

# 设置染色体间隙（增加间隙便于标签显示）
circos.par(gap.degree = 2)  # 染色体之间的间隙度数

# 初始化染色体范围
circos.initialize(
  factors = names(chr_lengths),
  xlim = matrix(c(rep(0, length(chr_lengths)), chr_lengths), ncol=2)
)

# ---------------------------
# 新增：绘制染色体内圈及标签
# ---------------------------
circos.trackPlotRegion(
  factors = names(chr_lengths),
  ylim = c(0, 1),  # 内圈高度范围
  track.height = 0.08,  # 内圈高度
  bg.border = NA,  # 去除轨道边框
  panel.fun = function(x, y) {
    # 获取当前染色体名称
    chr <- CELL_META$sector.index
    
    # 根据染色体组（A/D）设置不同颜色（A组蓝色系，D组红色系）
    if (grepl("A", chr)) {
      fill_color <- "#b3d1ff"  # A组染色体颜色
      text_color <- "#003366"  # A组标签颜色
    } else {
      fill_color <- "#ffcccc"  # D组染色体颜色
      text_color <- "#660000"  # D组标签颜色
    }
    
    # 绘制染色体背景（内圈）
    circos.rect(
      xleft = 0,
      ybottom = 0,
      xright = chr_lengths[chr],
      ytop = 1,
      col = fill_color,
      border = "white",  # 白色边框分隔染色体
      lwd = 1.5
    )
    
    # 添加染色体标签（居中显示）
    circos.text(
      x = chr_lengths[chr] / 2,  # 染色体中点位置
      y = 0.5,
      labels = gsub("Ghjin_", "", chr),  # 简化标签（去除"Ghjin_"前缀）
      cex = 0.7,  # 标签大小
      col = text_color,
      facing = "inside",  # 标签朝向内侧
      niceFacing = TRUE  # 自动调整角度避免颠倒
    )
  }
)

# ---------------------------
# 原有轨道保持不变
# ---------------------------
# 第一层：基因密度
circos.genomicTrack(gene_density, 
                    panel.fun = function(region, value, ...) {
                      circos.genomicLines(region, value, 
                                          area=TRUE, 
                                          col="#d9f0d3", 
                                          baseline=0)
                    }, track.height=0.1)

# 第二层：After_bloom_peaks ATAC peaks分布
After_bloom_peaks_df <- as.data.frame(After_bloom_peaks)
circos.genomicDensity(After_bloom_peaks_df, col=c("#f4a582"), track.height=0.1)

# 第三层：Pro_bloom_peaks ATAC peaks分布
Pro_bloom_peaks_df <- as.data.frame(Pro_bloom_peaks)  # 修正变量名（原代码重复使用了After_bloom_peaks_df）
circos.genomicDensity(Pro_bloom_peaks_df, col=c("#d8daeb"), track.height=0.1)

# 添加图例
lgd <- Legend(at=c("Gene density", "Pro Bloom ATAC", "After Bloom ATAC"), 
              legend_gp=gpar(fill=c("#d9f0d3", "#f4a582", "#d8daeb")))
draw(lgd, x=unit(0.9, "npc"), y=unit(0.9, "npc"))

circos.clear()
dev.off()


```



## 颜色渐变
```
# 初始化circos图
pdf("multiomics_circos_no_border.pdf", width=10, height=10)
circos.clear()

# 设置染色体间隙（增加间隙便于标签显示）
circos.par(gap.degree = 2, track.margin = c(0.01, 0.01))  # 减小轨道间距

# 初始化染色体范围
circos.initialize(
  factors = names(chr_lengths),
  xlim = matrix(c(rep(0, length(chr_lengths)), chr_lengths), ncol=2)
)

# ---------------------------
# 绘制染色体内圈及标签（无轨道边框）
# ---------------------------
# 为A/D组染色体生成渐变颜色（同组内颜色深度不同）
A_chrs <- grep("A", names(chr_lengths), value = TRUE)
D_chrs <- grep("D", names(chr_lengths), value = TRUE)
A_colors <- colorRampPalette(c("#cce5ff", "#66b2ff"))(length(A_chrs))  # A组浅蓝色渐变
D_colors <- colorRampPalette(c("#ffeeee", "#ff9999"))(length(D_chrs))  # D组浅红色渐变
names(A_colors) <- A_chrs
names(D_colors) <- D_chrs
all_colors <- c(A_colors, D_colors)

circos.trackPlotRegion(
  factors = names(chr_lengths),
  ylim = c(0, 1),  # 内圈高度范围
  track.height = 0.08,  # 内圈高度
  bg.border = NA,  # 去除轨道边框
  panel.fun = function(x, y) {
    # 获取当前染色体名称
    chr <- CELL_META$sector.index
    
    # 从渐变颜色中匹配当前染色体颜色
    fill_color <- all_colors[chr]
    text_color <- ifelse(grepl("A", chr), "#003366", "#660000")
    
    # 绘制染色体背景（内圈，无外侧边框）
    circos.rect(
      xleft = 0,
      ybottom = 0,
      xright = chr_lengths[chr],
      ytop = 1,
      col = fill_color,
      border = "white",  # 仅保留白色分隔线
      lwd = 1
    )
    
    # 添加染色体标签（居中显示）
    circos.text(
      x = chr_lengths[chr] / 2,  # 染色体中点位置
      y = 0.5,
      labels = gsub("Ghjin_", "", chr),  # 简化标签
      cex = 0.7,
      col = text_color,
      facing = "inside",
      niceFacing = TRUE
    )
  }
)

# ---------------------------
# 原有轨道（去除所有边框）
# ---------------------------
# 第一层：基因密度（无轨道边框）
circos.genomicTrack(gene_density, 
                    panel.fun = function(region, value, ...) {
                      circos.genomicLines(region, value, 
                                          area=TRUE, 
                                          col="#d9f0d3", 
                                          baseline=0,
                                          border = NA)  # 去除填充区域边框
                    }, 
                    track.height=0.1,
                    bg.border = NA)  # 去除轨道边框

# 第二层：After_bloom_peaks ATAC peaks分布（无轨道边框）
After_bloom_peaks_df <- as.data.frame(After_bloom_peaks)
circos.genomicDensity(After_bloom_peaks_df, 
                      col=c("#f4a582"), 
                      track.height=0.1,
                      border = NA)  # 去除密度图边框

# 第三层：Pro_bloom_peaks ATAC peaks分布（无轨道边框）
Pro_bloom_peaks_df <- as.data.frame(Pro_bloom_peaks)
circos.genomicDensity(Pro_bloom_peaks_df, 
                      col=c("#d8daeb"), 
                      track.height=0.1,
                      border = NA)  # 去除密度图边框

# 添加图例（优化位置和样式）
lgd <- Legend(at=c("Gene density", "Pro Bloom ATAC", "After Bloom ATAC"), 
              legend_gp=gpar(fill=c("#d9f0d3", "#f4a582", "#d8daeb")),
              border = NA)  # 去除图例边框
draw(lgd, x=unit(0.5, "npc"), y=unit(0.5, "npc"))

circos.clear()
dev.off()

```
输入文件示例

![[Pasted image 20250729212335.png]]

![[Pasted image 20250729212348.png]]

![[Pasted image 20250729212357.png]]

![[Pasted image 20250729212408.png]]

![[Pasted image 20250729212419.png]]

![[Pasted image 20250729212433.png]]

