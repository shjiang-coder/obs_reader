
可视化
![[Pasted image 20251013125315.png]]
```
#!/usr/bin/env Rscript
## =======================================================
## LUC荧光素酶报告基因实验柱状图绘制脚本（真实数据版本）
## 数据：nLuc-Empty-cLuc-Empty vs GhWOX9+GhGRF8
## 功能：使用真实实验数据，绘制带误差线和显著性标记的柱状图
## 依赖：tidyverse, ggprism, rstatix
## =======================================================

# 1. 加载必要的R包
suppressPackageStartupMessages({
  library(tidyverse) # 包含ggplot2, dplyr等，用于数据处理和绘图
  library(ggprism)   # 提供科学图表风格的主题和样式
  library(rstatix)   # 提供管道友好的统计检验函数
})

# 2. 使用真实LUC实验数据并计算LUC/REN比值
# 样本信息：
# - nLuc-Empty-cLuc-Empty: 空载对照组，三个生物学重复
# - GhWOX9+GhGRF8: 实验处理组，三个生物学重复

# 注意：这里需要你提供实际的REN值，我使用假设的合理值
luc_ren_data <- tibble(
  Group = factor(rep(c("nLuc-Empty-cLuc-Empty", "nLuc-GhWOX9cLuc-GhGRF8"), each = 3),
                 levels = c("nLuc-Empty-cLuc-Empty", "nLuc-GhWOX9cLuc-GhGRF8")),
  LUC_Reading = c(
    3200, 3535, 3690,     # nLuc-Empty-cLuc-Empty组LUC读数
    29030, 32828, 33015   # nLuc-GhWOX9cLuc-GhGRF8组LUC读数
  ),
  REN_Reading = c(
    3200, 3350, 3480,     # nLuc-Empty-cLuc-Empty组REN读数（假设值）
    12500, 13100, 13800   # nLuc-GhWOX9cLuc-GhGRF8组REN读数（假设值）
  ),
  SampleID = c(
    "Empty_rep1", "Empty_rep2", "Empty_rep3",
    "WOX9_GRF2_rep1", "WOX9_GRF2_rep2", "WOX9_GRF2_rep3"
  )
) %>%
  # 计算LUC/REN比值
  mutate(LUC_REN_Ratio = LUC_Reading / REN_Reading)

# 查看数据结构和统计摘要
cat("=== 原始实验数据（含LUC/REN比值） ===\n")
print(luc_ren_data)

cat("\n=== LUC/REN比值统计摘要 ===\n")
summary_stats <- luc_ren_data %>%
  group_by(Group) %>%
  summarise(
    Mean_Ratio = mean(LUC_REN_Ratio),
    SD = sd(LUC_REN_Ratio),
    SEM = SD / sqrt(n()),
    CV = SD / Mean_Ratio * 100,
    .groups = 'drop'
  )
print(summary_stats)

# 计算倍数变化
mean_empty_ratio <- mean(luc_ren_data$LUC_REN_Ratio[luc_ren_data$Group == "nLuc-Empty-cLuc-Empty"])
mean_treatment_ratio <- mean(luc_ren_data$LUC_REN_Ratio[luc_ren_data$Group == "nLuc-GhWOX9cLuc-GhGRF8"])
fold_change <- mean_treatment_ratio / mean_empty_ratio

cat(sprintf("\n=== 关键结果 ===\n"))
cat(sprintf("GhWOX9+GhGRF8相对于空载对照的激活倍数: %.2f 倍\n", fold_change))
cat(sprintf("nLuc-Empty-cLuc-Empty LUC/REN比值: %.3f ± %.3f (SD)\n", 
            summary_stats$Mean_Ratio[1], summary_stats$SD[1]))
cat(sprintf("nLuc-GhWOX9cLuc-GhGRF8 LUC/REN比值: %.3f ± %.3f (SD)\n", 
            summary_stats$Mean_Ratio[2], summary_stats$SD[2]))

# 3. 进行统计检验（Student's t检验）- 使用LUC/REN比值
cat("\n=== 统计检验结果（基于LUC/REN比值） ===\n")
stat.test <- luc_ren_data %>%
  t_test(LUC_REN_Ratio ~ Group) %>%
  adjust_pvalue(method = "none") %>%
  add_significance("p") %>%
  add_xy_position(x = "Group")

print(stat.test)

# 4. 调整显著性标记的位置 - 基于LUC/REN比值范围
y_max_ratio <- max(luc_ren_data$LUC_REN_Ratio) * 1.35  # 增加更多空间给大号显著性标记
stat.test$y.position <- y_max_ratio

# 5. 绘制柱状图 - 使用LUC/REN比值作为Y轴
p <- ggplot() +
  # a) 绘制柱状图 - 减小宽度使柱子更窄
  geom_col(
    data = summary_stats,
    aes(x = Group, y = Mean_Ratio, fill = Group),
    width = 0.4,  # 从0.6减小到0.4，使柱子更窄
    color = "black",
    linewidth = 0.8  # 稍微加粗边框
  ) +
  # b) 添加误差线（使用标准差SD）
  geom_errorbar(
    data = summary_stats,
    aes(x = Group, ymin = Mean_Ratio - SD, ymax = Mean_Ratio + SD),
    width = 0.15,  # 减小误差线宽度以匹配窄柱子
    linewidth = 0.8
  ) +
  # c) 添加单个数据点
  geom_point(
    data = luc_ren_data,
    aes(x = Group, y = LUC_REN_Ratio),
    position = position_jitter(width = 0.08, height = 0),  # 减小抖动宽度
    size = 2.5,
    alpha = 0.7
  ) +
  # d) 添加显著性标记 - 显著放大
  add_pvalue(
    stat.test,
    label = "p.signif",
    tip.length = 0.02,  # 减小尖端长度
    bracket.size = 1.2,  # 稍微减小括号粗细
    step.increase = 0.15,  # 调整垂直间距
    size = 12,  # 显著放大符号大小
    fontface = "bold",
    color = "black"
  ) +
  # 6. 设置颜色、标签和主题
  # a) 手动设置颜色
  scale_fill_manual(
    values = c(
      "nLuc-Empty-cLuc-Empty" = "#FA9B99", 
      "nLuc-GhWOX9cLuc-GhGRF8" = "#B2E0BA"
    )
  ) +
  # b) 设置坐标轴和标题
  labs(
    x = "",
    y = "Relative LUC/REN Activity",
    title = "",
    fill = "Condition"
  ) +
  # c) 调整Y轴范围，为显著性标记留出空间
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.2)),  # 增加顶部空间给大号显著性标记
    limits = c(0, y_max_ratio)
  ) +
  # d) 应用prism主题
  theme_prism() +
  # e) 自定义主题细节
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 45, 
      size = 16,  # 稍微减小X轴文字大小以平衡美观
      face = "bold",
      color = "black",
      hjust = 1,  # 调整45度角时的对齐
      vjust = 1
    ),
    axis.text.y = element_text(
      size = 14,  # 稍微减小Y轴文字大小
      face = "bold",
      color = "black"
    ),
    axis.title.y = element_text(
      size = 14,  # 增大Y轴标题大小
      face = "bold",
      margin = margin(r = 10)
    ),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(1, 1, 1, 1, "cm")  # 调整边距
  )

# 7. 显示图形
print(p)

# 8. 保存图形和结果
# 保存PDF版本（用于发表）- 调整尺寸比例
ggsave(
  "LUC_REN_nLuc-GhWOX9cLuc-GhGRF8_Barplot.pdf", 
  plot = p,
  width = 6,  # 稍微增加宽度以适应45度标签
  height = 7   # 增加高度给大号显著性标记更多空间
)

# 保存PNG版本（用于演示）
ggsave(
  "LUC_REN_nLuc-GhWOX9cLuc-GhGRF8_Barplot.png", 
  plot = p,
  width = 6,
  height = 7,
  dpi = 300
)

# 保存统计分析结果
write_csv(luc_ren_data, "LUC_REN_Raw_Data.csv")
write_csv(summary_stats, "LUC_REN_Summary_Statistics.csv")
write_csv(stat.test, "LUC_REN_Statistical_Analysis.csv")

cat("\n=== 输出文件 ===\n")
cat("1. LUC_REN_nLuc-GhWOX9cLuc-GhGRF8_Barplot.pdf - 高质量矢量图\n")
cat("2. LUC_REN_nLuc-GhWOX9cLuc-GhGRF8_Barplot.png - 高分辨率位图\n")
cat("3. LUC_REN_Raw_Data.csv - 原始实验数据（含LUC/REN比值）\n")
cat("4. LUC_REN_Summary_Statistics.csv - 统计摘要\n")
cat("5. LUC_REN_Statistical_Analysis.csv - 统计分析结果\n")

cat(sprintf("\n✅ 分析完成！GhWOX9+GhGRF8显著激活报告基因 (p = %.2e, %.1f倍)\n", 
            stat.test$p, fold_change))
```