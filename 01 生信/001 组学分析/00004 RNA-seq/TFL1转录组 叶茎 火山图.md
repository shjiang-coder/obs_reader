

```
rm(list = ls())

####----load R Package----####
# install.packages("ggfun")
# install.packages("readxl")
# install.packages("tidyverse")
# install.packages("ggrepel")

library(tidyverse)
library(ggfun)
library(ggrepel)
library(readxl)

####----load Data----####
setwd("E:\\RNA-result\\12.TFL1转录组数据")
# 修正数据读取方式
DEG <- read_excel("火山图数据.xlsx", sheet = "Sheet1") %>%
  dplyr::mutate(Change = case_when(
    log2FoldChange1 > 0.25 & log2FoldChange2 > 0.25 ~ "Up",
    log2FoldChange1 < -0.25 & log2FoldChange2 < -0.25 ~ "Down",
    .default = "Normal"
  )) %>%
  dplyr::mutate(value = 0.5*(log2FoldChange1 + log2FoldChange2))

table(DEG$Change)

####----Plot----####
# 根据数据范围调整坐标轴限制
p <- ggplot(data = DEG) + 
  geom_point(aes(x = log2FoldChange1, y = log2FoldChange2, color = Change), alpha = 0.7, size = 1.5) + 
  geom_density_2d(aes(x = log2FoldChange1, y = log2FoldChange2), color = "#000000", alpha = 0.5) + 
  geom_hline(yintercept = 0, linetype = "dashed") + 
  geom_vline(xintercept = 0, linetype = 2) + 
  geom_text_repel(
    data = DEG %>% 
      dplyr::arrange(desc(value)) %>% 
      dplyr::filter(Change == "Up") %>%
      dplyr::slice(1:10),
    mapping = aes(x = log2FoldChange1, y = log2FoldChange2, label = Gene),
    nudge_x = 0.15,
    nudge_y = 0.15,
    box.padding = 0.25,
    segment.curvature = 0.1,
    segment.angle = 20,
    size = 3,
    max.overlaps = 20
  ) + 
  geom_text_repel(
    data = DEG %>% 
      dplyr::arrange(desc(value)) %>% 
      dplyr::filter(Change == "Down") %>%
      dplyr::slice_tail(n = 10),
    mapping = aes(x = log2FoldChange1, y = log2FoldChange2, label = Gene),
    nudge_x = -0.15,
    nudge_y = -0.15,
    box.padding = 0.25,
    segment.curvature = 0.1,
    segment.angle = 20,
    size = 3,
    max.overlaps = 20
  ) + 
  scale_color_manual(values = c("Up" = "#f4a582",
                                "Down" = "#92c5de",
                                "Normal" = "#bababa")) + 
  # 根据实际数据范围调整坐标轴
  ylim(min(DEG$log2FoldChange2, na.rm = TRUE) - 1, max(DEG$log2FoldChange2, na.rm = TRUE) + 1) + 
  xlim(min(DEG$log2FoldChange1, na.rm = TRUE) - 1, max(DEG$log2FoldChange1, na.rm = TRUE) + 1) + 
  labs(x = "log2FoldChange1", y = "log2FoldChange2", color = "Expression") +
  theme_bw() + 
  theme(
    panel.border = element_rect(linewidth = 1),
    axis.text = element_text(color = "#000000", size = 12),
    axis.title = element_text(color = "#000000", size = 14),
    legend.background = element_roundrect(color = "#737373"),
    legend.position = c(0.15, 0.8)
  )

p

# 创建输出目录（如果不存在）
if(!dir.exists("Output")) {
  dir.create("Output")
}

ggsave(filename = "Output/火山图.pdf",
       plot = p,
       height = 8,
       width = 10)

####----sessionInfo----####
```
sessionInfo()
```
```