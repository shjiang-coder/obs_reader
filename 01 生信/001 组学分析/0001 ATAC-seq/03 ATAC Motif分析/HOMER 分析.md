
#ATAC
[[ATAC-seq【上游分析】]]
## html报告结果
https://mp.weixin.qq.com/s/UdrWbh1Q9F0Yzne31KiFSg


## 脚本
```
module load homer/4.11

  
  

INPUTGTF=/public/home/shjiang/project/wox9/ATAC-seq/genome/Ref.fa

  

findMotifsGenome.pl BFFS_1_results/BFFS_1_peaks.narrowPeak $INPUTGTF BFFS_1_homer -size 200 -mask

findMotifsGenome.pl BFFS_2_results/BFFS_2_peaks.narrowPeak $INPUTGTF BFFS_2_homer -size 200 -mask

findMotifsGenome.pl CHA1_1_results/CHA1_1_peaks.narrowPeak $INPUTGTF CHA1_1_homer -size 200 -mask

findMotifsGenome.pl CHA1_2_results/CHA1_2_peaks.narrowPeak $INPUTGTF CHA1_2_homer -size 200 -mask
```


## 使用 annotatePeaks.pl 对peaks进行注释

```
命令使用格式：  

annotatePeaks.pl <Homer Peak/Positions file> <genome>  1>output.peakAnn.xls 2>output.annLog.txt   

使用实例：注释**`ChIP-Seq_H3K4Me3_1_homer.bed`**的 **`peaks`** 使用命令：

annotatePeaks.pl ChIP-Seq_H3K4Me3_1_homer.bed hg19  1>ChIP-Seq_H3K4Me3_1_peakAnn.xls 2>
```

## 可视化
```

# 安装并加载devtools包（如果未安装）
# 通过GitHub安装JunJunZai包
install.packages("devtools")
library(devtools)
devtools::install_github("junjunlab/JunJunZai")


#源码安装https://github.com/junjunlab/JunJunZai
#解压JunJunZai-master.zip
getwd()
install.packages("remotes")  # 如果没装
library(remotes)
install_local("D:/File/tmp/JunJunZai-master")
install.packages("D:/File/tmp/JunJunZai-master", repos = NULL, type = "source")


# 或者使用remotes包安装
setwd("E:\\baimaike_peak\\1.IDR\\output_dir")
# 加载Homer结果，指定目录和motif索引范围#源代码输出文件目录
hr <- loadHomerRes(homerDir = "E:/baimaike_peak/1.IDR/output_dir/", motifIndex = 1:25)

# 查看hr对象内容（homerResult），显示已知motif信息
print(hr)
# 输出示例：
# consensus   TF              experiment                  matchScore  Pvalue  neglogPvalue  Qvalue
# Fra1        NNATGASTCATH    Fra1 BT549-Fra1-ChIP-Seq...  0           1e-341  786.8226      0
# Atf3        DATGASTCATHN    Atf3 GBM-ATF3-ChIP-Seq...   0           1e-336  775.6706      0
# Fos         NDATGASTCAYN    Fos  TSC-Fos-ChIP-Seq...    0           1e-334  770.7180      0
# TargetPercent BackgroundPercent ratio  log2Ratio
# Fra1          9.28             2.10   4.419048 2.143735
# Atf3         10.05             2.49   4.036145 2.012978
# Fos           9.42             2.21   4.262443 2.091681

# 查看已知motif结果的前3行
head(hr@`known res`, 3)

# 查看新发现（novo）motif结果的前3行
head(hr@`novo res`, 3)

# 绘制novo motif的logo，5列排列
gglogo(object = hr, type = "novo", ncol = 5)

# 绘制novo motif的logo，使用概率法
gglogo(object = hr, type = "novo", ncol = 5, method = "probability")

# 绘制已知motif的logo，使用概率法
gglogo(object = hr, type = "known", ncol = 5, method = "probability")

# 绘制已知motif的热图
plotMotifHeatmap(object = hr, type = "known")

# 绘制novo motif的热图，设置条形宽度为3
plotMotifHeatmap(object = hr, type = "novo", barWidth = 3)

# 绘制已知motif热图，开启motif聚类，调整右侧注释宽度
plotMotifHeatmap(object = hr, type = "known",
                 clustForMotif = TRUE,
                 rightAnnoWidth = 1)

# 绘制已知motif热图，开启motif聚类，调整右侧注释宽度，关闭信息量缩放
plotMotifHeatmap(object = hr, type = "known",
                 clustForMotif = TRUE,
                 rightAnnoWidth = 1,
                 ic.scale = FALSE)

```

![[Pasted image 20250722223833.png]]

![[Pasted image 20250722223849.png]]



# 可视化
```
# 加载必要的库
library(gridExtra)
library(ggplot2)
library(png)
library(grid)
library(cowplot)
getwd()
# 设置示例数据 - 统一为10个motif
motif_names <- c("Motif1", "Motif2", "Motif3", "Motif4", "Motif5", 
                 "Motif6", "Motif7", "Motif8", "Motif9", "Motif10")
e_values <- c(1e-9153, 1e-1267, 1e-925, 1e-742, 1e-530, 
              1e-427, 1e-427, 1e-394, 1e-258, 1e-925)

# 创建临时的motif logo图像文件(10个)
temp_dir <- tempdir()
for (i in 1:10) {
  png(file.path(temp_dir, paste0("motif", i, ".png")), width=200, height=100)
  par(mar=c(0,0,0,0))
  plot(1, type="n", xlab="", ylab="", xlim=c(0,1), ylim=c(0,1), axes=FALSE)
  text(0.5, 0.5, paste("Motif", i, "Logo"), cex=1.5)
  dev.off()
}





####test
# 获取当前目录下所有motif图像文件
get_motif_images <- function(motif_names) {
  # 支持的图像扩展名
  img_exts <- c("\\.svg$", "\\.png$", "\\.jpg$", "\\.jpeg$")
  
  lapply(motif_names, function(motif_name) {
    # 查找匹配的文件（不区分大小写）
    matched_files <- list.files(
      path = getwd(), 
      pattern = paste0("^", motif_name, "(", paste(img_exts, collapse = "|"), ")"),
      ignore.case = TRUE,
      full.names = TRUE
    )
    
    if (length(matched_files) > 0) {
      # 优先使用SVG格式
      img_file <- ifelse(
        any(grepl("\\.svg$", matched_files, ignore.case = TRUE)),
        matched_files[grep("\\.svg$", matched_files, ignore.case = TRUE)[1]],
        matched_files[1]  # 如果没有SVG，使用第一个匹配的文件
      )
      
      # 根据文件类型处理
      if (grepl("\\.svg$", img_file, ignore.case = TRUE)) {
        tmp_png <- tempfile(fileext = ".png")
        rsvg_png(img_file, tmp_png)
        img <- image_read(tmp_png)
        file.remove(tmp_png)
      } else {
        img <- image_read(img_file)
      }
      
      # 标准化图像大小
      img <- image_scale(img, "200x100")
      ggdraw() + draw_image(img)
    } else {
      # 没有找到图像文件时的处理
      ggdraw() + 
        draw_text(paste("No Image for", motif_name), 
                  size = 10, color = "gray50") +
        theme(plot.background = element_rect(fill = "white", color = NA))
    }
  })
}

# 使用示例
# 替换为你的实际motif名称
motif_names <- c("Motif1", "Motif2", "Motif3", "Motif4", "Motif5", 
                 "Motif6", "Motif7", "Motif8", "Motif9", "Motif10")
motif_images <- get_motif_images(motif_names)

# 检查结果
length(motif_images)  # 应该等于length(motif_names)


##
# 创建数据框
df <- data.frame(
  Motif = motif_names,  # 使用实际名称
  E_value = format(e_values, scientific=TRUE, digits=2),
  stringsAsFactors = FALSE
)

# 创建一个自定义函数来绘制表格
create_motif_table <- function(data, images) {
  # 创建表头
  header <- c("Motif", "E-value")
  
  # 创建主题设置
  my_theme <- ttheme_default(
    core = list(
      bg_params = list(fill = c(rep(c("grey95", "grey90"), length.out=nrow(data))), col=NA),
      fg_params = list(hjust=0, x=0.1)
    ),
    colhead = list(
      bg_params = list(fill="grey70"),
      fg_params = list(col="black", fontface="bold")
    )
  )
  
  # 创建一个空的grob列表来存储所有元素
  grobs <- list()
  
  # 添加表头
  grobs[[1]] <- textGrob(header[1], gp=gpar(fontface="bold"))
  grobs[[2]] <- textGrob(header[2], gp=gpar(fontface="bold"))
  
  # 添加数据行
  for (i in 1:nrow(data)) {
    # 添加motif图像
    grobs[[length(grobs)+1]] <- ggplotGrob(images[[i]])
    # 添加E值
    grobs[[length(grobs)+1]] <- textGrob(data$E_value[i])
  }
  
  # 设置布局
  ncol <- 2
  nrow <- nrow(data) + 1  # 包括表头
  
  # 创建表格
  grid.arrange(
    grobs = grobs,
    ncol = ncol,
    nrow = nrow,
    widths = c(0.5, 1),  # 第一列宽度较大以显示图像
    heights = rep(1, nrow),
    top = textGrob("Motif Analysis Results", gp=gpar(fontsize=16, fontface="bold"))
  )
}
length(motif_images)

nrow(df)
# 绘制表格
create_motif_table(df, motif_images)







```

## 可视化结果



# FPKM
```
setwd("E:\\baimaike_peak\\4.Different")
setwd("D:\\mouse\\motif")
library(ggplot2)
library(ggpubr)
library(reshape2)  # 用于数据重塑

# 读取数据
motif_data <- read.csv("motif_results.csv", stringsAsFactors = FALSE)
fpkm_data <- read.csv("fpkm_values.csv", stringsAsFactors = FALSE)

motif_data
fpkm_data
# 合并数据（假设fpkm_data包含BFFS_rep1, BFFS_rep2, CHA1_1, CHA1_2四列）
plot_data <- merge(motif_data, fpkm_data, by = "Motif")
plot_data$logP <- -log10(plot_data$PValue)  # 计算-log10(p)

# 将数据从宽格式转换为长格式，便于分组展示
plot_data_long <- melt(plot_data, 
                       id.vars = c("Motif", "PValue", "logP"), 
                       measure.vars = c("UUO_1", "UUO_2", "UUO_3", "UUO_4", "Sham_1", "Sham_2", "Sham_3", "Sham_4"),
                       variable.name = "Sample",
                       value.name = "Expression")

# 创建分组气泡图
bubble_plot <- ggplot(plot_data_long, aes(x = Sample, y = reorder(Motif, logP))) +
  geom_point(aes(size = logP, color = Expression), alpha = 0.8) +
  
  # 设置气泡大小（基于-log10(P-value)）
  scale_size_continuous(
    name = "Motif enrichment\n-log10P",
    range = c(3, 10),
    breaks = seq(50, 200, by = 50)
  ) +
  
  # 设置颜色映射（基于表达量）
  scale_color_gradient2(
    name = "Expression\nFPKM",
    low = "#5aae61", 
    mid = "#e7d4e8",
    high = "#762a83",
    midpoint = median(plot_data_long$Expression, na.rm = TRUE)
  ) +
  
  # 自定义坐标轴和主题
  labs(x = "Pro Bloom vs After Bloom", y = " ") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    panel.border = element_rect(          # 添加边框
      colour = "grey70",                  # 浅灰色
      fill = NA,                          # 无填充色
      linewidth = 0.5                     # 边框线宽
    ),
    legend.position = "bottom"
  )

# 显示图形
print(bubble_plot)

# 保存图形
ggsave("motif_expression_bubble_plot.pdf", bubble_plot, width = 12, height = 15)


```

# 结果可视化

![[Pasted image 20250729090736.png]]






# Down_up  同时motif logo图
```R
setwd("E:\\baimaike_peak\\2.peak注释\\名称注释\\Down_logo")
setwd("E:\\baimaike_peak\\2.peak注释\\名称注释\\Up_logo")
# 加载必要的库
library(gridExtra)
library(ggplot2)
library(png)
library(grid)
library(cowplot)
getwd()
# 设置示例数据 - 统一为10个motif
#down
motif_names <- c("motif1", "motif2", "motif3", "motif4", "motif5", "motif6", "motif7", "motif8", "motif9", "motif10")
e_values <- c(5.50e-14, 2.47e-18, 1.05e-11, 3.16e-13, 6.90e-18, 8.18e-11, 7.32e-15, 1.88e-16, 4.44e-9, 7.97e-11)
#up
motif_names <- c("motif1", "motif2", "motif3", "motif4", "motif5", "motif6", "motif7", "motif8", "motif9", "motif10")
e_values <- c(1.05e-11, 6.6e-1, 1.05e-7, 1.05e-11, 1.88e-16, 4.44e-9, 1.05e-9, 7.97e-11, 1.05e-11, 1.05e-6)

# 创建临时的motif logo图像文件(10个)
temp_dir <- tempdir()
for (i in 1:10) {
  png(file.path(temp_dir, paste0("motif", i, ".png")), width=200, height=100)
  par(mar=c(0,0,0,0))
  plot(1, type="n", xlab="", ylab="", xlim=c(0,1), ylim=c(0,1), axes=FALSE)
  text(0.5, 0.5, paste("Motif", i, "Logo"), cex=1.5)
  dev.off()
}





####test
# 获取当前目录下所有motif图像文件
get_motif_images <- function(motif_names) {
  # 支持的图像扩展名
  img_exts <- c("\\.svg$", "\\.png$", "\\.jpg$", "\\.jpeg$")
  
  lapply(motif_names, function(motif_name) {
    # 查找匹配的文件（不区分大小写）
    matched_files <- list.files(
      path = getwd(), 
      pattern = paste0("^", motif_name, "(", paste(img_exts, collapse = "|"), ")"),
      ignore.case = TRUE,
      full.names = TRUE
    )
    
    if (length(matched_files) > 0) {
      # 优先使用SVG格式
      img_file <- ifelse(
        any(grepl("\\.svg$", matched_files, ignore.case = TRUE)),
        matched_files[grep("\\.svg$", matched_files, ignore.case = TRUE)[1]],
        matched_files[1]  # 如果没有SVG，使用第一个匹配的文件
      )
      
      # 根据文件类型处理
      if (grepl("\\.svg$", img_file, ignore.case = TRUE)) {
        tmp_png <- tempfile(fileext = ".png")
        rsvg_png(img_file, tmp_png)
        img <- image_read(tmp_png)
        file.remove(tmp_png)
      } else {
        img <- image_read(img_file)
      }
      
      # 标准化图像大小
      img <- image_scale(img, "300x150")
      ggdraw() + draw_image(img)
    } else {
      # 没有找到图像文件时的处理
      ggdraw() + 
        draw_text(paste("No Image for", motif_name), 
                  size = 10, color = "gray50") +
        theme(plot.background = element_rect(fill = "white", color = NA))
    }
  })
}

# 使用示例
# 替换为你的实际motif名称
motif_names <- c("Motif1", "Motif2", "Motif3", "Motif4", "Motif5", 
                 "Motif6", "Motif7", "Motif8", "Motif9", "Motif10")
motif_images <- get_motif_images(motif_names)

# 检查结果
length(motif_images)  # 应该等于length(motif_names)


##
# 创建数据框
df <- data.frame(
  Motif = motif_names,  # 使用实际名称
  E_value = format(e_values, scientific=TRUE, digits=2),
  stringsAsFactors = FALSE
)

# 创建一个自定义函数来绘制表格
create_motif_table <- function(data, images) {
  # 创建表头
  header <- c("Motif", "E-value")
  
  # 创建主题设置
  my_theme <- ttheme_default(
    core = list(
      bg_params = list(fill = c(rep(c("grey95", "grey90"), length.out=nrow(data))), col=NA),
      fg_params = list(hjust=0, x=0.1)
    ),
    colhead = list(
      bg_params = list(fill="grey70"),
      fg_params = list(col="black", fontface="bold")
    )
  )
  
  # 创建一个空的grob列表来存储所有元素
  grobs <- list()
  
  # 添加表头
  grobs[[1]] <- textGrob(header[1], gp=gpar(fontface="bold"))
  grobs[[2]] <- textGrob(header[2], gp=gpar(fontface="bold"))
  
  # 添加数据行
  for (i in 1:nrow(data)) {
    # 添加motif图像
    grobs[[length(grobs)+1]] <- ggplotGrob(images[[i]])
    # 添加E值
    grobs[[length(grobs)+1]] <- textGrob(data$E_value[i])
  }
  
  # 设置布局
  ncol <- 2
  nrow <- nrow(data) + 1  # 包括表头
  
  # 创建表格
  grid.arrange(
    grobs = grobs,
    ncol = ncol,
    nrow = nrow,
    widths = c(3, 1),  # 第一列宽度较大以显示图像
    heights = rep(1, nrow),
    top = textGrob("Motif Analysis Results", gp=gpar(fontsize=16, fontface="bold"))
  )
}
length(motif_images)

nrow(df)
# 绘制表格
create_motif_table(df, motif_images)

```
# 差异分析Homer


## 提取差异基因启动子序列

## 建立Homer基因组
```
loadGenome.pl -name cotton -fasta Ref.fa -gtf Jin668.gtf -org cotton
```


# Homer 单基因获得motif

