#ATAC
[[ATAC-seq【上游分析】]]

## 插入片段长度计算
```
module load SAMtools/1.9
module load R/4.3.2

#!/bin/bash
# 从BAM文件提取插入片段长度（自动检测单/双端）

input_bam="BFFS-1.raw.bam"
output_prefix="insert_size"

# 检查是否为配对末端数据
if [[ $(samtools view -c -f 1 "$input_bam") -gt 0 ]]; then
  echo "Processing paired-end BAM..."
  # 提取TLEN字段（仅统计properly paired reads）
  samtools view -f 2 "$input_bam" | awk '{print $9}' > "${output_prefix}_lengths.txt"
else
  echo "Processing single-end BAM (estimating fragment size from read length)..."
  # 单端数据无法直接获取片段长度，可用read length近似
  samtools view "$input_bam" | awk '{print length($10)}' > "${output_prefix}_lengths.txt"
fi

# 用R绘制专业级分布图
Rscript --vanilla - <<EOF
# 读取数据
sizes <- scan("${output_prefix}_lengths.txt")
sizes <- sizes[sizes > 0 & sizes < 1000]  # 过滤异常值

# 计算统计量
stats <- summary(sizes)
stats['SD'] <- sd(sizes)
stats <- round(stats, 1)

# 输出统计结果
write.table(t(stats), file="${output_prefix}_stats.txt", sep="\t", quote=FALSE)

# 绘制PDF（带核小体标记）
pdf("${output_prefix}_distribution.pdf", width=8, height=6)
par(mar=c(5,5,2,1))
h <- hist(sizes, breaks=100, plot=FALSE)
plot(h, col="#4DBBD5B2", border=NA, main="ATAC-seq Insert Size Distribution",
     xlab="Fragment Length (bp)", ylab="Frequency", cex.lab=1.3, xlim=c(0,600))
abline(v=c(50, 200, 400), col=c("red","blue","darkgreen"), lty=2, lwd=2)
legend("topright", legend=c("TF footprint (~50bp)", "Mononucleosome (~200bp)", "Dinucleosome (~400bp)"),
       col=c("red","blue","darkgreen"), lty=2, lwd=2, bty="n")
text(300, max(h\$counts)*0.8, 
     paste("Median =", stats["Median"], "bp\nMean =", stats["Mean"], "bp\nSD =", stats["SD"]), 
     pos=4, cex=1.1)
dev.off()

# 绘制PNG（适合PPT）
png("${output_prefix}_distribution.png", width=1200, height=900, res=150)
par(mar=c(5,5,2,1))
hist(sizes, breaks=100, col="#3C5488B2", main="", 
     xlab="Fragment Length (bp)", ylab="Frequency", cex.lab=1.5)
dev.off()
EOF

EOF
```

### 2.1 使用Picard工具
```
module load picard/2.23.9

module load R/4.3.2

# 运行 Picard 计算插入片段大小，设置中位数偏离警告阈值为0.5

java -jar ${EBROOTPICARD}/picard.jar \

  CollectInsertSizeMetrics \

  I=BFFS-1.raw.bam \

  O=insert_size_metrics.txt \

  H=insert_size_histogram.pdf \

  M=0.5

```



### 2.2 使用samtools
```
samtools view -f 0x2 sample.bam | \
awk '{if ($9>0) print $9}' | \
sort -n | uniq -c > fragment_length_distribution.txt
```

## 可视化分析
### 3.1 使用R绘制分布图
![[fragment_length_distribution.txt]]

```R
setwd("E:\\baimaike_peak\\2.peak注释")

# 读取数据，假设数据在第一列
d <- read.table("fragment_length_distribution.txt")

# 取第一列数据作为插入片段长度
dsv1 <- d$V1

# 过滤掉NA和非正数值，确保绘图数据有效
dsv1 <- dsv1[!is.na(dsv1) & dsv1 > 0]

# 计算最大值，防止为空时报错
max_val <- ifelse(length(dsv1) > 0, max(dsv1), 0)

# 根据最大值动态设置breaks步长，避免生成过多或过少的柱子
break_step <- ifelse(max_val > 100, 1, 0.1)

# 保存为png文件
png(file = fragment_length_distribution.png)

# 绘制直方图，关闭默认x轴刻度
hist(dsv1,
     main = "Insertion Size distribution",
     ylab = "Read Count",
     xlab = "Insert Size",
     xaxt = 'n',
     breaks = seq(0, max_val + break_step, by = break_step))

# 自定义x轴刻度，间隔100（如果max_val小于100，则间隔改为10）
axis_step <- ifelse(max_val > 100, 100, 10)
axis(side = 1,
     at = seq(0, max_val + axis_step, by = axis_step),
     labels = seq(0, max_val + axis_step, by = axis_step))

dev.off()








library(ggplot2)

# 读取数据
data <- read.table("fragment_length_distribution.txt", header=FALSE)
colnames(data) <- c("Count", "Length")

# 绘制分布图
ggplot(data, aes(x=Length, y=Count)) +
  geom_line() +
  geom_vline(xintercept=c(100, 200, 400), linetype="dashed", color="red") +
  labs(title="ATAC-seq Fragment Size Distribution",
       x="Insert Size (bp)",
       y="Count") +
  theme_minimal()
```

## 4. 结果解读

### 4.1 典型分布特征

![[Pasted image 20250710221711.png]]

### 4.2 质量评估指标

![[Pasted image 20250710221735.png]]

## 高级分析
### 核小体定位分析
```
python nucleoatac run \
      --bam sample.bam \
      --bed peaks.bed \
      --out nucleoatac_results \
      --fasta hg19.fa
```


### 开放区域鉴定
```
macs2 callpeak -t sample.bam \
      -f BAMPE \
      -n sample \
      -g hs \
      --keep-dup all \
      --nomodel \
      --shift -100 \
      --extsize 200
```