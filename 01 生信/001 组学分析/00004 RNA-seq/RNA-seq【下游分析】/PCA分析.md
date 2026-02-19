#RNA
[[RNA-seq]]
```
rm(list = ls())

# 需要安装的包列表
packages <- c("tidyverse", "FactoMineR", "factoextra", "ggfun", "ggforce",
              "plyr", "patchwork", "aplot", "ggpubr", "ggsignif")

# 检查哪些包未安装
new_packages <- packages[!(packages %in% installed.packages()[,"Package"])]

# 安装未安装的包
if(length(new_packages)) {
  install.packages(new_packages)
}

# 加载所有包
lapply(packages, library, character.only = TRUE)



####----load R Package----####
library(tidyverse)
library(FactoMineR)
library(factoextra)
library(ggfun)
library(ggforce)
library(plyr)
library(patchwork)
library(aplot)
library(ggpubr)
library(ggsignif)


####----load Data----####
OTU_table <- read_delim(file = "D:\\File\\tmp\\在模仿中精进数据可视化_29.一文搞定PCA及其美化\\Input\\test.file.csv", delim = ",") %>%
  tibble::column_to_rownames(var = "...1")

colnames(OTU_table)
OTU_table[1:3, 1:3]

group_list <- str_split(string = colnames(OTU_table),
                        pattern = "_",
                        simplify = T
)[,1]

group_list

# PCA 分析
OTU_table1 <- t(OTU_table[rownames(OTU_table) %in% 
                            names(sort(apply(OTU_table, 1, function(x){sd(x)}), decreasing = T))[1:15000],]) %>%
  as.data.frame()

dim(OTU_table1)

PCA_df <- cbind(OTU_table1, group_list)

dat.pca <- PCA(PCA_df[, -ncol(PCA_df)],
               graph = F)


dat.pca$eig

dat.pca$ind$coord

dat.pca$ind$contrib

data_pca_out <- dat.pca$ind$coord[,c(1:2)] %>%
  as.data.frame() %>%
  tibble::rownames_to_column(var = "Sample") %>%
  dplyr::mutate(Group = str_remove(string = Sample, pattern = "_\\d+$"))

head(data_pca_out)


####----Plot----####

#####-----PCA-----#####
p1 <- ggplot(data = data_pca_out, aes(x = Dim.1, y = Dim.2)) + 
  geom_vline(xintercept = 0, col = "#708090", linetype = 5) + 
  geom_hline(yintercept = 0, col = "#708090", linetype = 5) + 
  geom_point(aes(fill = Group), shape = 21, size = 6, position = "jitter", color = "#000000") + 
  labs(x = paste0("PC1 (", round(dat.pca$eig[1,2], 1), "%)"),
       y = paste0("PC2 (", round(dat.pca$eig[2,2], 1), "%)")) + 
  ggtitle(label = "PCA") + 
  scale_x_continuous(limits = c(-175, 175), 
                     breaks = c(-150, -100, -50, 0, 50, 100, 150),
                     labels = c(-150, -100, -50, 0, 50, 100, 150)) + 
  scale_y_continuous(limits = c(-100, 100),
                     breaks = c(-100, -50, 0, 50, 100),
                     labels = c(-100, -50, 0, 50, 100)) + 
  scale_fill_manual(values = c("#225ea8","#1d91c0","#41b6c4","#7fcdbb","#fdb863"))+
  theme_bw() + 
  theme(
    axis.text = element_text(size = 10, color = "#000000"),
    axis.title = element_text(size = 12, color = "#000000"),
    plot.title = element_text(size = 15, color = "#000000", hjust = 0.5)
  )

p1

#####-----add ellpse method 1-----#####
p2 <- ggplot(data = data_pca_out, aes(x = Dim.1, y = Dim.2)) + 
  geom_vline(xintercept = 0, col = "#708090", linetype = 5) + 
  geom_hline(yintercept = 0, col = "#708090", linetype = 5) + 
  geom_point(aes(fill = Group), shape = 21, size = 6, position = "jitter", color = "#000000") + 
  geom_mark_ellipse(aes(x = Dim.1, y = Dim.2, color = Group, fill = Group),
                    expand = unit(4, "mm"),
                    alpha = 0.15,
                    n = 200) + 
  labs(x = paste0("PC1 (", round(dat.pca$eig[1,2], 1), "%)"),
       y = paste0("PC2 (", round(dat.pca$eig[2,2], 1), "%)")) + 
  ggtitle(label = "PCA add ellips method1") + 
  scale_x_continuous(limits = c(-175, 175), 
                     breaks = c(-150, -100, -50, 0, 50, 100, 150),
                     labels = c(-150, -100, -50, 0, 50, 100, 150)) + 
  scale_y_continuous(limits = c(-100, 100),
                     breaks = c(-100, -50, 0, 50, 100),
                     labels = c(-100, -50, 0, 50, 100)) + 
  scale_fill_manual(values = c("#225ea8","#1d91c0","#41b6c4","#7fcdbb","#fdb863"))+
  scale_color_manual(values = c("#225ea8","#1d91c0","#41b6c4","#7fcdbb","#fdb863"))+
  theme_bw() + 
  theme(
    axis.text = element_text(size = 10, color = "#000000"),
    axis.title = element_text(size = 12, color = "#000000"),
    plot.title = element_text(size = 15, color = "#000000", hjust = 0.5),
    legend.background = element_roundrect(color = "#979797")
  )

p2


#####-----add ellpse method 2-----#####
p3 <- ggplot(data = data_pca_out, aes(x = Dim.1, y = Dim.2)) + 
  geom_vline(xintercept = 0, col = "#708090", linetype = 5) + 
  geom_hline(yintercept = 0, col = "#708090", linetype = 5) + 
  geom_point(aes(fill = Group), shape = 21, size = 6, position = "jitter", color = "#000000") + 
  stat_ellipse(aes(x = Dim.1, y = Dim.2, color = Group, fill = Group),
               geom = "polygon",
               alpha = 0.15,
               level = 0.99) + 
  labs(x = paste0("PC1 (", round(dat.pca$eig[1,2], 1), "%)"),
       y = paste0("PC2 (", round(dat.pca$eig[2,2], 1), "%)")) + 
  ggtitle(label = "PCA add ellipse method2") + 
  scale_x_continuous(limits = c(-175, 175), 
                     breaks = c(-150, -100, -50, 0, 50, 100, 150),
                     labels = c(-150, -100, -50, 0, 50, 100, 150)) + 
  scale_y_continuous(limits = c(-100, 100),
                     breaks = c(-100, -50, 0, 50, 100),
                     labels = c(-100, -50, 0, 50, 100)) + 
  scale_fill_manual(values = c("#225ea8","#1d91c0","#41b6c4","#7fcdbb","#fdb863"))+
  scale_color_manual(values = c("#225ea8","#1d91c0","#41b6c4","#7fcdbb","#fdb863"))+
  theme_bw() + 
  theme(
    axis.text = element_text(size = 10, color = "#000000"),
    axis.title = element_text(size = 12, color = "#000000"),
    plot.title = element_text(size = 15, color = "#000000", hjust = 0.5),
    legend.background = element_roundrect(color = "#979797")
  )

p3

#####-----add line-----#####
group_border <- ddply(data_pca_out, "Group", function(df) {df[chull(df[[2]], df[[3]]) ,]})

p4 <- ggplot(data = data_pca_out, aes(x = Dim.1, y = Dim.2)) + 
  geom_vline(xintercept = 0, col = "#708090", linetype = 5) + 
  geom_hline(yintercept = 0, col = "#708090", linetype = 5) + 
  geom_point(aes(fill = Group), shape = 21, size = 6, position = "jitter", color = "#000000") + 
  geom_polygon(data = group_border, 
               aes(x = Dim.1, y = Dim.2,fill = Group),
               alpha = 0.25) + 
  labs(x = paste0("PC1 (", round(dat.pca$eig[1,2], 1), "%)"),
       y = paste0("PC2 (", round(dat.pca$eig[2,2], 1), "%)")) + 
  ggtitle(label = "PCA add group border") + 
  scale_x_continuous(limits = c(-175, 175), 
                     breaks = c(-150, -100, -50, 0, 50, 100, 150),
                     labels = c(-150, -100, -50, 0, 50, 100, 150)) + 
  scale_y_continuous(limits = c(-100, 100),
                     breaks = c(-100, -50, 0, 50, 100),
                     labels = c(-100, -50, 0, 50, 100)) + 
  scale_fill_manual(values = c("#225ea8","#1d91c0","#41b6c4","#7fcdbb","#fdb863"))+
  scale_color_manual(values = c("#225ea8","#1d91c0","#41b6c4","#7fcdbb","#fdb863"))+
  theme_bw() + 
  theme(
    axis.text = element_text(size = 10, color = "#000000"),
    axis.title = element_text(size = 12, color = "#000000"),
    plot.title = element_text(size = 15, color = "#000000", hjust = 0.5),
    legend.background = element_roundrect(color = "#979797")
  )

p4


#####-----add PC1 and PC2 stat-----#####
p_density <- ggplot(data = data_pca_out, aes(x = Dim.1)) + 
  geom_density(aes(fill = Group), alpha = 0.6) + 
  scale_fill_manual(values = c("#225ea8","#1d91c0","#41b6c4","#7fcdbb","#fdb863")) + 
  scale_y_continuous(expand = c(0, 0)) + 
  labs(x = "") + 
  theme_classic() + 
  theme(
    axis.text.x = element_blank(),
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 10, color = "#000000"),
    axis.title.y = element_text(size = 12, color = "#000000"),
    legend.position = "none"
  )

p_density

# 统计显著性
my_comparisons <- list(
  c("LocationA", "LocationB"),
  c("LocationB", "LocationC"),
  c("LocationC", "LocationD"),
  c("LocationD", "LocationE")
)


p_boxplot <- ggplot(data = data_pca_out, aes(x = Group, y = Dim.2)) + 
  geom_boxplot(aes(fill = Group), alpha = 0.75, width = 0.5) + 
  stat_compare_means(comparisons = my_comparisons) + 
  scale_fill_manual(values = c("#225ea8","#1d91c0","#41b6c4","#7fcdbb","#fdb863")) + 
  labs(x = "", y = "") + 
  theme_bw() + 
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 90, vjust = 0.5, size = 10, color = "#000000"),
    axis.text.y = element_blank(),
    panel.border = element_rect(linewidth = 1)
  )


p2_2 <- ggplot(data = data_pca_out, aes(x = Dim.1, y = Dim.2)) + 
  geom_vline(xintercept = 0, col = "#708090", linetype = 5) + 
  geom_hline(yintercept = 0, col = "#708090", linetype = 5) + 
  geom_point(aes(fill = Group), shape = 21, size = 6, position = "jitter", color = "#000000") + 
  geom_mark_ellipse(aes(x = Dim.1, y = Dim.2, color = Group, fill = Group),
                    expand = unit(4, "mm"),
                    alpha = 0.15,
                    n = 200) + 
  labs(x = paste0("PC1 (", round(dat.pca$eig[1,2], 1), "%)"),
       y = paste0("PC2 (", round(dat.pca$eig[2,2], 1), "%)")) + 
  # ggtitle(label = "PCA add ellips method1") + 
  scale_x_continuous(limits = c(-175, 175), 
                     breaks = c(-150, -100, -50, 0, 50, 100, 150),
                     labels = c(-150, -100, -50, 0, 50, 100, 150)) + 
  scale_y_continuous(limits = c(-140, 140),
                     breaks = c(-100, -50, 0, 50, 100),
                     labels = c(-100, -50, 0, 50, 100)) + 
  scale_fill_manual(values = c("#225ea8","#1d91c0","#41b6c4","#7fcdbb","#fdb863"))+
  scale_color_manual(values = c("#225ea8","#1d91c0","#41b6c4","#7fcdbb","#fdb863"))+
  theme_bw() + 
  theme(
    axis.text = element_text(size = 10, color = "#000000"),
    axis.title = element_text(size = 12, color = "#000000"),
    plot.title = element_text(size = 15, color = "#000000", hjust = 0.5),
    legend.background = element_roundrect(color = "#979797"),
    panel.border = element_rect(linewidth = 1)
  )

p2_2


p_combine <- p2_2 %>%
  insert_top(p_density, height = 0.3) %>%
  insert_right(p_boxplot, width = 0.45)


p_combine


ggsave(filename = "Output/直播.pdf",
       plot = p_combine,
       height = 8,
       width = 10.5)




####----sessionInfo----####
sessionInfo()

```


## 可视化
![[Pasted image 20250702143643.png]]