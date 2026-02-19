[[RNA-seq]]
#RNA 



### 可视化

![](https://vipkshttps9.wiz.cn/editor/16749460-1c7e-11ee-a8b1-9f739cd33dab/ac7c4c3e-39c6-48a5-ad93-58cfdd4c2b9a/resources/JlheLjuUbxcF2ppirO5TAHDYIVRdm2DzRA-820E11xo.png?token=W.NbhvPqbfx5W-2vqabNzIR4-tiJDSdv8JJCl8vwTwNQAFv3DAKEMXigsF-rYfLI8)

  

###注意pheatmap版本 ###

### 高级版热图

```

脚本

##########################

#!/usr/bin/env Rscript

  

args <- commandArgs(TRUE);

if (length(args) != 2){

  print("Usage: Rscript heatmap.r <input matrix> <out prefix>");

  quit();

}

  

if (!require("pheatmap")) {

  install.packages("pheatmap", repos = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")

  library(pheatmap)

}

  

setwd("E:\\lab\\wox9\\gene_family_analysis")

  

# 加载 pheatma package

library(pheatmap)

  

# 读取 FPKM/TPM 表达矩阵

data <- read.table("expression.txt",header=T,row.names=1,sep="\t")

  

# 含基因聚类的热图

pdf_image1 <- paste(args[2],"cluster_rows.detail.heatmap.pdf",sep='.')

pheatmap(data, cellheight=10, cellwidth=40, colorRampPalette(c("blue","white","red"))(50), scale="row", fontsize=10, show_rownames=T, show_colnames=T, cluster_rows=T, cluster_cols=F, angle_col=45,filename=pdf_image1, border_color=NA)

  

# 不含基因聚类的热图

pdf_image2 <- paste(args[2],"cluster_none.detail.heatmap.pdf",sep='.')

pheatmap(data, cellheight=10, cellwidth=40, colorRampPalette(c("blue","white","red"))(50), scale="row", fontsize=10, show_rownames=T, show_colnames=T, cluster_rows=F, cluster_cols=F, angle_col=45,filename=pdf_image2, border_color=NA)

  
```

  
### 基础热图
  
```



# 加载必要包

library(pheatmap)

setwd('D:\\File\\tmp')

# 读取数据（假设数据存储在expression.csv中）

data <- read.csv("raw_expresion.csv", row.names = 1, check.names = FALSE)

  

# 数据预处理

exp_matrix <- as.matrix(data)

exp_matrix[exp_matrix == 0] <- 0.001  # 处理0值

log_matrix <- log2(exp_matrix + 1)    # 对数转换

  

# 绘制基础热图

pheatmap(log_matrix,

        color = colorRampPalette(c("navy", "white", "firebrick3"))(50),

        cluster_rows = TRUE, 

        cluster_cols = TRUE,

        show_rownames = TRUE,

        show_colnames = TRUE,

        scale = "row",              # 行标准化

        fontsize_row = 8,

        fontsize_col = 10,

        main = "Gene Expression Heatmap (Z-score)")

```
  

### 可视化结果

![](https://vipkshttps9.wiz.cn/editor/16749460-1c7e-11ee-a8b1-9f739cd33dab/ac7c4c3e-39c6-48a5-ad93-58cfdd4c2b9a/resources/NQeo1pNTULrV3gTQegKjvO3uDTs0fiYhZTJPdGmr2ac.png?token=W.NbhvPqbfx5W-2vqabNzIR4-tiJDSdv8JJCl8vwTwNQAFv3DAKEMXigsF-rYfLI8)


## 本地集群交互
```
# 设置工作目录（请取消注释并修改为你的实际路径）
# setwd("//public//home//shjiang//project//rNA-seq//es_animal//Genecounts//counts")

# 加载必要的包
if (!require("DGEobj.utils")) install.packages("DGEobj.utils")
if (!require("tidyverse")) install.packages("tidyverse")
if (!require("readxl")) install.packages("readxl")
library(DGEobj.utils)
library(tidyverse)
library(readxl)
setwd("D:\\mouse")
# 定义基因长度文件路径（请修改为你的实际路径）
length_file <- "gene_length.csv"  # 假设这是你的基因长度文件

# 读取基因长度表格
gene_length <- read.table(file = length_file, header = TRUE, sep = ",")

# 获取所有需要处理的表达量文件
expression_files <- list.files(pattern = "SRR.*_tmp\\.xlsx$")

# 定义计算FPKM的函数
counts2FPKM <- function(count, efflength) {
  PMSC_counts <- sum(count) / 1e6   # counts的每百万缩放因子
  FPM <- count / PMSC_counts        # 每百万reads/Fragments
  FPM / (efflength / 1000)         # 长度标准化
}

# 循环处理每个表达量文件
for (expression_file in expression_files) {
  # 打印当前处理文件
  message("Processing: ", expression_file)
  
  # 读取基因表达量表格
  exp <- read_excel(expression_file)
  
  # 基因长度和基因表达量中的基因相互匹配
  gene_length_matched <- gene_length %>% 
    inner_join(exp, by = "geneid")
  
  # 获取有效长度
  effLen <- gene_length_matched$efflen
  
  # 基因表达量表格将基因id列转化为行名
  exp <- exp %>% 
    column_to_rownames(var = "geneid") %>%
    .[gene_length_matched$geneid, , drop = FALSE]  # 确保顺序一致
  
  # 计算FPKM
  fpkm <- as.data.frame(apply(exp, 2, counts2FPKM, efflength = effLen))
  
  # 生成输出文件名
  output_file <- sub("_tmp\\.xlsx$", "_fpkm.txt", expression_file)
  
  # 写入FPKM结果
  write.table(fpkm, output_file, sep = "\t", row.names = TRUE)
  
  message("Finished: ", output_file)
}

message("All files processed successfully!")


```