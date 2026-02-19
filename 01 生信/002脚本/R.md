# 快速安包调包
```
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

```
