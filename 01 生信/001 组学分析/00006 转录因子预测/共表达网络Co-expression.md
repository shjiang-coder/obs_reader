
# 技术路线

搜索Cottonmd co-expression
↓
找到TM-1-WHU
↓
提取id
↓
提取蛋白质ID
↓
STRING蛋白注释
↓
替换Symbol名称
↓
替换Gene name







# 绘制共表达网络图
WUS  代码
```R
# 安装并加载必要的包
if (!require(igraph)) install.packages("igraph")
library(igraph)

# 读取数据
data <- read.table("Gh_A10G0884_Co_expression.txt", header = TRUE, sep = "\t")

# 查看数据结构
head(data)

# 构建图对象
g <- graph_from_data_frame(data, directed = FALSE)

# 设置边的权重（使用Pearson相关系数）
E(g)$weight <- data$Pearson_correlation_coefficient

# 设置节点属性（可选）
V(g)$label <- V(g)$name
V(g)$size <- 20
V(g)$color <- "lightblue"
V(g)$label.cex <- 0.9
V(g)$label.color <- "black"

# 设置边的属性（根据权重设置颜色和宽度）
E(g)$color <- ifelse(E(g)$weight > 0.95, "#FA9B99", 
                     ifelse(E(g)$weight > 0.9, "#FEA042", "#FFFF99"))
E(g)$width <- E(g)$weight * 5

# 绘制网络图
set.seed(123)  # 保证图形可重现
plot(g,
     layout = layout_with_fr(g),  # Fruchterman-Reingold 布局
     vertex.frame.color = "white",
     main = "Co-expression Network ",
     edge.arrow.size = 0.5)

# 添加图例
legend("bottomleft",
       legend = c("r > 0.95", "0.9 < r ≤ 0.95", "r ≤ 0.9"),
       col = c("#FA9B99", "#FEA042", "#FFFF99"),
       lty = 1,
       lwd = 3,
       bty = "n",
       title = "Pearson Correlation")


```


# WOX11
```R
# 安装并加载必要的包
if (!require(igraph)) install.packages("igraph")
library(igraph)
setwd("E:\\ATAC-result\\23.WOX-motif-co-exprssion\\Gh_A11G2676")
# 读取数据
data <- read.table("Gh_A11_co_expression.txt", header = TRUE, sep = "\t")

# 查看数据结构
head(data)

# 构建图对象
g <- graph_from_data_frame(data, directed = FALSE)

# 设置边的权重（使用Pearson相关系数）
E(g)$weight <- data$Pearson_correlation_coefficient

# 设置节点属性（可选）
V(g)$label <- V(g)$name
V(g)$size <- 20
V(g)$color <- "lightblue"
V(g)$label.cex <- 0.9
V(g)$label.color <- "black"

# 设置边的属性（根据权重设置颜色和宽度）
E(g)$color <- ifelse(E(g)$weight > 0.95, "#FA9B99", 
                     ifelse(E(g)$weight > 0.9, "#FEA042", "#FFFF99"))
E(g)$width <- E(g)$weight * 5

# 绘制网络图
set.seed(123)  # 保证图形可重现
plot(g,
     layout = layout_with_fr(g),  # Fruchterman-Reingold 布局
     vertex.frame.color = "white",
     main = "Co-expression Network ",
     edge.arrow.size = 0.5)

# 添加图例
legend("bottomright",
       legend = c("r > 0.95", "0.9 < r ≤ 0.95", "r ≤ 0.9"),
       col = c("#FA9B99", "#FEA042", "#FFFF99"),
       lty = 1,
       lwd = 3,
       bty = "n",
       title = "Pearson Correlation")


```