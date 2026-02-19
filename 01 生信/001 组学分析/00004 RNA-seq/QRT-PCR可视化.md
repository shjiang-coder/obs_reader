




# 可视化结果
![[Pasted image 20251013141604.png]]



# 代码

```
setwd("E:\\ATAC-result\\15.QRT-PCR")

library(tidyverse)
library(readxl)
# 读取 Excel 文件
data <- read_excel("qPCR_demo.xlsx")
#（如有需要可以利用sheet = "*"，进行指定）

# 获取每组内参基因的 Ct 均值
ck_tub2_ct <- mean(data$Ct[data$Group == "ck" & data$Gene == "TUB2"])
treat_tub2_ct <- mean(data$Ct[data$Group == "treat" & data$Gene == "TUB2"])

# 计算每组的 ▲Ct 值
data <- data %>%
  mutate(`delataCt` = ifelse(Group == "ck", Ct - ck_tub2_ct, Ct - treat_tub2_ct))


# 获取每个基因在ck组的delataCt均值
ck_delataCt_means <- data %>%
  filter(Group == "ck") %>%
  group_by(Gene) %>%
  summarize(`delataCt_mean` = mean(`delataCt`))

# 输出 ck_delataCt_means
print(ck_delataCt_means)

# 获取每个基因在treat组的delataCt均值
treat_delataCt_means <- data %>%
  filter(Group == "treat") %>%
  group_by(Gene) %>%
  summarize(`delataCt_mean` = mean(`delataCt`))

# 输出 treat_delataCt_means
print(treat_delataCt_means)

# 将每个基因在ck组的▲Ct均值保存到列表中
ck_dict <- setNames(ck_delataCt_means$`delataCt_mean`, ck_delataCt_means$Gene)

# 计算每个样本的 ▲▲Ct 值
data <- data %>%
  mutate(`delatadelataCt` = `delataCt` - ck_dict[Gene])

# 计算每个样本的相对表达量
data <- data %>%
  mutate(`Rel Exp` = 2 ^ (-`delatadelataCt`))


#至此基因相对表达量已经计算完毕，现在data数据存在6列分别为"Group"，"Gene"，"Ct"，“delataCt"，"delatadelataCt"，"Rel Exp"
可视化
#将基因提取出来
data1 <- filter(data,Gene %in% c("gene1","gene2"))

# 在这里我们指定了1组比较："CK" 和 "Treat"
comparisons <- list(c("CK", "Treat"))  

# step3 指定检验方法，支持t.test, wilcox.test等 
test <- "t.test"

library(ggplot2)
library(ggsignif)
library(ggpubr)
ggbarplot(data1,x= "Group",
          y = "Rel Exp",
          color = "Gene",
          fill = "Gene",
          alpha = 0.8,
          width = 0.5,
          position = position_dodge(0.5),
          add = "mean_se")+
  facet_grid(.~Gene)+
  scale_y_continuous(limits = c(0,max(data$`Rel Exp`)+0.1),expand = c(0,0))+
  labs(y = "Relative expression",x = "")+
  geom_signif(comparisons = comparisons, test = test,
              map_signif_level = TRUE, textsize = 4)+
  theme_bw(base_size = 12,
           base_family = "serif")+
  theme(panel.grid = element_blank(),
        legend.position = "")

```