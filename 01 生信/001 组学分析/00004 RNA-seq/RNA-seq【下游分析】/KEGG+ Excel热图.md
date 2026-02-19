教程连接
https://mp.weixin.qq.com/s/Vy8d3T6PjNsWnmU8RCQQog

# Excel热图绘制
## 展示图
![[Pasted image 20250815220914.png]]

## 准备表达量文件
![[Pasted image 20250815221045.png]]

## 新建规则→三色刻度
![[Pasted image 20250815221542.png]]

## 上色
![[Pasted image 20250815222535.png]]

## 粘贴图例+备注最大值和最小值
![[Pasted image 20250815224521.png]]

## 划分基因表格
![[Pasted image 20250815223628.png]]

## 出图
![[Pasted image 20250815224552.png]]


# KEGG通路绘制
## 通路图链接
[KEGG Mapper Color](https://www.genome.jp/kegg/mapper/color.html)

知乎教程
[(20 封私信) 生信益站 - 知乎](https://www.zhihu.com/people/fang-niu-ban-de-san-wa-zi)
生信技能树教程
https://mp.weixin.qq.com/s/GZ4mILvzM6LuaaNa7feAOg




```
#!/usr/bin/env Rscript

## ===================== 1. 依赖安装与加载 =====================
suppressWarnings({
  # 检查并安装CRAN包
  cran_pkgs <- c("tidyverse", "devtools")
  to_install_cran <- cran_pks[!sapply(cran_pkgs, requireNamespace, quietly = TRUE)]
  if(length(to_install_cran) > 0) {
    install.packages(to_install_cran)
  }
  
  # 检查并安装Bioconductor包
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
  }
  
  # 安装ggprism
  if (!requireNamespace("ggprism", quietly = TRUE)) {
    BiocManager::install("ggprism")
  }
  
  # 安装github包
  if (!requireNamespace("gground", quietly = TRUE)) {
    if (!requireNamespace("devtools", quietly = TRUE)) {
      install.packages("devtools")
    }
    devtools::install_github("dxsbiocc/gground")
  }
})

# 加载包
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggprism)
  library(gground)
})

## ===================== 2. 数据读入与验证 =====================
setwd("D:/")  # 修正路径

# 检查文件是否存在
if(!file.exists("GO_enrich.tsv")) {
  stop("错误: GO_enrich.tsv 文件不存在！")
}
if(!file.exists("KEGG_enrich.tsv")) {
  stop("错误: KEGG_enrich.tsv 文件不存在！")
}

# 读取数据
go_df <- read.table("GO_enrich.tsv", sep = "\t", header = TRUE,
                    quote = "", stringsAsFactors = FALSE, check.names = FALSE)
kegg_df <- read.table("KEGG_enrich.tsv", sep = "\t", header = TRUE,
                      quote = "", stringsAsFactors = FALSE, check.names = FALSE)

# 检查必要列是否存在
required_cols <- c("ID", "Description", "p.adjust", "geneID")
if(!all(required_cols %in% colnames(go_df))) {
  stop("GO_enrich.tsv 缺少必要列: ", paste(required_cols, collapse = ", "))
}
if(!all(required_cols %in% colnames(kegg_df))) {
  stop("KEGG_enrich.tsv 缺少必要列: ", paste(required_cols, collapse = ", "))
}

## ===================== 3. 目标通路筛选 =====================
go_ids <- c("GO:0000398", "GO:0006520", "GO:0009851", "GO:0006096", "GO:0009850",
            "GO:0005681", "GO:0071013", "GO:0090575", "GO:0000151", "GO:0005669",
            "GO:0004812", "GO:0016874", "GO:0005524", "GO:0017076", "GO:0032553")
kegg_ids <- c("ko01200", "ko04722", "ko04010", "ko04621", "ko03040")
ontology_level <- c("BP", "CC", "MF", "KEGG")

use_pathway <- bind_rows(
  go_df %>% filter(ID %in% go_ids),
  kegg_df %>% filter(ID %in% kegg_ids) %>% mutate(ONTOLOGY = "KEGG")
) %>%
  mutate(ONTOLOGY = factor(ONTOLOGY, levels = ontology_level)) %>%
  arrange(ONTOLOGY, p.adjust) %>%
  # 限制显示的基因数量，避免文本重叠
  mutate(
    geneID = map_chr(str_split(geneID, "/"), ~ {
      genes <- head(.x, 5)  # 减少到5个基因，避免重叠
      if(length(.x) > 5) paste0(paste(genes, collapse = "/"), "/...") 
      else paste(genes, collapse = "/")
    }),
    Description = factor(Description, levels = unique(Description))
  ) %>%
  tibble::rowid_to_column("index")

# 检查是否找到目标通路
if(nrow(use_pathway) == 0) {
  stop("错误: 未找到指定的GO或KEGG ID！")
}

cat("成功筛选出", nrow(use_pathway), "个富集通路\n")

## ===================== 4. 绘图参数设置 =====================
# 根据实际分类数量调整颜色
category_count <- length(unique(use_pathway$ONTOLOGY))
pal <- c("#eaa052", "#b74147", "#90ad5b", "#23929c")[1:category_count]

width <- 5
xaxis_max <- max(-log10(use_pathway$p.adjust)) * 1.1  # 增加10%的边距

## ===================== 5. 左侧分类框数据准备 =====================
rect.data <- use_pathway %>%
  count(ONTOLOGY, name = "n") %>%
  mutate(
    xmin = -4 * width,
    xmax = -2 * width,
    ymax = cumsum(n),
    ymin = lag(ymax, default = 0),
    ymin = ymin + 0.6,
    ymax = ymax + 0.4,
    y_center = (ymin + ymax) / 2
  )

## ===================== 6. 绘图 =====================
p <- ggplot(use_pathway, aes(x = -log10(p.adjust), y = index)) +
  # 主要条形
  geom_round_col(aes(fill = ONTOLOGY), width = 0.6, alpha = 0.8) +
  
  # 通路描述文本
  geom_text(aes(x = 0.1, label = Description), 
            hjust = 0, size = 4, check_overlap = TRUE) +
  
  # 基因列表（减小字号，避免重叠）
  geom_text(aes(x = 0.1, label = geneID, colour = ONTOLOGY),
            hjust = 0, vjust = 2.8, size = 2.8,
            fontface = "italic", show.legend = FALSE,
            check_overlap = FALSE) +
  
  # 基因数量点
  geom_point(aes(x = -width, size = Count), shape = 21, fill = "white") +
  geom_text(aes(x = -width, label = Count), size = 2.8) +
  
  # 左侧分类面板
  geom_round_rect(aes(xmin = xmin, xmax = xmax,
                      ymin = ymin, ymax = ymax, fill = ONTOLOGY),
                  data = rect.data,
                  radius = unit(2, "mm"), inherit.aes = FALSE) +
  geom_text(aes(x = (xmin + xmax) / 2,
                y = y_center, label = ONTOLOGY),
            data = rect.data, angle = 90, size = 4, inherit.aes = FALSE) +
  
  # 坐标轴和刻度线
  annotate("segment",
           x = 0, xend = xaxis_max, y = 0, yend = 0,
           linewidth = 1) +
  
  # 标尺和主题
  labs(y = NULL, x = "-log10(Adjust P-value)") +
  scale_fill_manual(values = pal, name = "Ontology") +
  scale_colour_manual(values = pal) +
  scale_size_continuous(name = "Gene Count", range = c(3, 8)) +
  scale_x_continuous(breaks = seq(0, ceiling(xaxis_max), by = 5),
                     expand = expansion(mult = c(0.02, 0.05))) +
  guides(fill = guide_legend(reverse = TRUE)) +
  theme_prism() +
  theme(
    axis.text.y = element_blank(),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor.y = element_blank()
  )

## ===================== 7. 保存图片 =====================
ggsave("KEGG_GO_barplot.pdf", p, width = 12, height = 10)  # 调整尺寸适应内容
ggsave("KEGG_GO_barplot.png", p, width = 12, height = 10, dpi = 300)

cat("绘图完成！输出文件: KEGG_GO_barplot.pdf 和 KEGG_GO_barplot.png\n")

```