#ATAC
[[ATAC-seq【上游分析】]]

## 一、Motif分析基本原理

ATAC-seq的Motif分析旨在鉴定开放染色质区域中富集的DNA序列模式（Motif），从而推断可能调控这些区域的转录因子。主要分为两类方法：

- 从 ATAC-seq 识别的开放染色质峰（peaks）中，挖掘富集的短 DNA 序列（通常 6-20 bp），即**转录因子结合基序（TF motifs）**。
- 推断可能与这些基序结合的转录因子，揭示染色质开放区域的调控机制。

1. **已知Motif富集分析**：与现有数据库比对
    
2. **从头预测(de novo) Motif发现**：不依赖先验知识，直接从序列中发现新Motif

## 操作流程

### 1 提取peak序列，使用bedtools获取peak序列
```
bedtools getfasta -fi hg19.fa -bed peaks.bed -fo peaks.fa
```

###  2 控制背景序列
```
bedtools shuffle -i peaks.bed -g hg19.chrom.sizes -excl blacklist.bed | \
bedtools getfasta -fi hg19.fa -bed - -fo background.fa
```

### 3 从头Motif预测（de novo discovery）
```
# 安装MEME Suite
# conda install -c bioconda meme

meme-chip -oc meme_chip_results \
          -db motif_databases/JASPAR/JASPAR2020_CORE_vertebrates_non-redundant.meme \
          -meme-mod zoops \
          -meme-minw 6 \
          -meme-maxw 20 \
          -meme-nmotifs 10 \
          peaks.fa
```

###  4 使用HOMER
```
# 从头发现motif
findMotifsGenome.pl peaks.bed hg19 output_dir \
  -size 200 \
  -mask \
  -p 8

# 高级参数
findMotifsGenome.pl peaks.bed hg19 output_dir \
  -len 8,10,12 \
  -size given \
  -S 10 \
  -cache 2000 \
  -p 8
```

### 5 Motif富集分析
```
# 已知motif富集分析
findMotifsGenome.pl peaks.bed hg19 output_dir \
  -size 200 \
  -mknown motif_databases/JASPAR/JASPAR2020_CORE_vertebrates.motifs \
  -p 8
```

### 6 Motif位置可视化
[生信技能树Motif可视化](https://mp.weixin.qq.com/s/hMho_EUBv32XK-DKy9J5RA)

## 1 可视化
```
library(ggplot2)
library(ggseqlogo)

# 读取meme结果
motif_data <- universalmotif::read_meme("meme_chip_results/meme.txt")

# 绘制seqlogo
ggseqlogo(motif_data[[1]]@motif, method='bits') +
  ggtitle(paste0(motif_data[[1]]@name, " (E-value=", motif_data[[1]]@evalue, ")")) +
  theme_classic()
```
## 2 可视化
```
library(seqLogo)  
# 可视化 来自 MotifDb数据库的motif  
CTCFMotifs <- query(MotifDb, "CTCF")  
seqLogo::seqLogo(CTCFMotifs[[1]], ic.scale = FALSE)
```
![[Pasted image 20250710223926.png]]

### 7 热图展示
```
import logomaker
import pandas as pd
from matplotlib import pyplot as plt

# 读取motif矩阵
motif_df = pd.read_csv("motif_matrix.txt", sep="\t", index_col=0)

# 创建logo图
logo = logomaker.Logo(motif_df, font_name='Arial')
logo.style_spines(visible=False)
logo.ax.set_title("De novo predicted motif")
plt.savefig("motif_logo.png", dpi=300)
```


---
## ATAC中Motifs鉴定
### 1.第一个参数

首先，我们可以检索一组适合在小鼠组织的 ATACseq 数据中扫描的motifs，得到 matchMotifs 函数的第一个参数 。

motif提取筛选：the vertebrate, JASPAR CORE motifs，并设置 all_versions=F 保证提取的为最新的版本：

提取到了 746个motifs

### 2.第二个参数

接着从自己的peaks中提取序列得到 matchMotifs 函数的第二个参数：

导入前面鉴定到的the ENCODE mouse tissue ATAC data：summarizedExperiment对象

myCounts.RData：https://github.com/RockefellerUniversity/RU_ATACseq/tree/master/r_course/data/

提取peaks的范围，将peaks重新归一化到100bp,并提取需要的序列：



### 3.鉴定已知motif

`matchMotifs` 函数可以提供motif匹配的输出，形式可以是匹配结果、分数或位置。

使用 ATACseq peaks前100个peaks匹配来自 JASPAR2020 的motif， 结果输出类型为 **positions**：