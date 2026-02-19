# 启动环境
```
module load pyGenomeTracks/3.5
```

# 检查软件安装
```
pyGenomeTracks --help
```

# 写入tracks.ini
```
#单轨道写入
make_tracks_file --trackFiles sham1_RNA.bw -o tracks.ini
```



# 美化tracks.ini配置文件
## tracks.ini美化教程
![[Pasted image 20250730153150.png]]
```
# 轨道通用配置示例
[track_name]  # 轨道名称，可自定义
file = path/to/your/data.bw  # 数据文件路径，支持bigWig、bed、gtf等多种格式
title = 轨道标题  # 显示在轨道上方的标题
height = 5  # 轨道高度，单位为cm
color = red  # 轨道颜色，支持颜色名称、十六进制或RGB格式
show_data_range = true  # 是否显示数据范围
min_value = 0  # 数据最小值，用于颜色映射
max_value = 100  # 数据最大值，用于颜色映射


[genes]
file = genes.gtf
title = 基因结构
height = 7
fontsize = 10  # 字体大小
style = UCSC  # 显示风格：UCSC、normal、flybase
arrow_interval = 1000  # 箭头间隔，单位为bp
show_introns = true  # 是否显示内含子
collapsed = true  # 是否显示为压缩模式

[matrix]
file = matrix.cool
title = 染色质交互热图
height = 10
colormap = RdBu_r  # 颜色映射
min_value = 0  # 最小值
max_value = auto  # 最大值，auto表示自动计算
transform = log10  # 数据转换：log10、log2等

[scatter]
file = peaks.bed
title = ChIP-seq峰
height = 4
color = #FF5733  # 自定义颜色
marker = o  # 标记形状：o(圆形)、s(方形)、^(三角形)
size = 10  # 标记大小


[bam]
file = alignment.bam
title = 测序覆盖度
height = 6
color = darkgreen  # 正向链颜色
color_negative = darkred  # 负向链颜色
min_mapping_quality = 30  # 最小比对质量过滤
show_coverage = mean  # 覆盖度计算方式：mean(均值)、median(中位数)

```


插入序列




## 完整3ATAC vs 4RNA组
```
[x-axis]

#optional

fontsize = 12.0

# default is bottom meaning below the axis line

where = top

  
  
  
  

[spacer]

# height of space in cm (optional)

height = 0.5

  
  

[Sham_1]

file = Sham_1.bw

  

# title of track (plotted on the right side)

title = Sham_1_ATAC

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #b3d9ff

#type =line:0.6  # 半透明填充+线条勾勒，增强信号轮廓

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[Sham_2]

file = Sham_2.bw

  

# title of track (plotted on the right side)

title = Sham_2_ATAC

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #80bfff

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[Sham_3]

file = Sham_3.bw

  

# title of track (plotted on the right side)

title = Sham_3_ATAC

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #4da6ff

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[UUO_1]

file = UUO_1.bw

  

# title of track (plotted on the right side)

title = UUO_1_ATAC

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #b3f0ff

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[UUO_2]

file = UUO_2.bw

  

# title of track (plotted on the right side)

title = UUO_2_ATAC

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #80e6ff

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[UUO_3]

file = UUO_3.bw

  

# title of track (plotted on the right side)

title = UUO_3_ATAC

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #4ddbff

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[Uuo1_RNA]

file = Uuo1_RNA.bw

  

# title of track (plotted on the right side)

title = Uuo1_RNA

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #ffd6cc

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[Uuo2_RNA]

file = Uuo2_RNA.bw

  

# title of track (plotted on the right side)

title = Uuo2_RNA

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #ffb399

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[Uuo3_RNA]

file = Uuo3_RNA.bw

  

# title of track (plotted on the right side)

title = Uuo3_RNA

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #ff8c66

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[Uuo4_RNA]

file = Uuo4_RNA.bw

  

# title of track (plotted on the right side)

title = Uuo4_RNA

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #ff8c51

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[sham1_RNA]

file = sham1_RNA.bw

  

# title of track (plotted on the right side)

title = sham1_RNA

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #ffcceb

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[sham2_RNA]

file = sham2_RNA.bw

  

# title of track (plotted on the right side)

title = sham2_RNA

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #ff99d6

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[sham3_RNA]

file = sham3_RNA.bw

  

# title of track (plotted on the right side)

title = sham3_RNA

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #ff66b3

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[sham4_RNA]

file = sham4_RNA.bw

  

# title of track (plotted on the right side)

title = sham4_RNA

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

color = #ff3399

#type =line:0.6

# To use a different color for negative values

#negative_color = red

# To use transparency, you can use alpha

# default is 1

# alpha = 0.5

# the default for min_value and max_value is 'auto' which means that the scale will go

# roughly from the minimum value found in the region plotted to the maximum value found.

min_value = 0

#max_value = auto

# The number of bins takes the region to be plotted and divides it

# into the number of bins specified

# Then, at each bin the bigwig mean value is computed and plotted.

# A lower number of bins produces a coarser tracks

number_of_bins = 700

# to convert missing data (NaNs) into zeros. Otherwise, missing data is not plotted.

nans_to_zeros = true

# The possible summary methods are given by pyBigWig:

# mean/average/stdev/dev/max/min/cov/coverage/sum

# default is mean

summary_method = mean

# for type, the options are: line, points, fill. Default is fill

# to add the preferred line width or point size use:

# type = line:lw where lw (linewidth) is float

# similarly points:ms sets the point size (markersize (ms) to the given float

# type = line:0.5

# type = points:0.5

# set show_data_range to false to hide the text on the left showing the data range

show_data_range = true

# to compute operations on the fly on the file

# or between 2 bigwig files

# operation will be evaluated, it should contains file or

# file and second_file,

# we advice to use nans_to_zeros = true to avoid unexpected nan values

#operation = 0.89 * file

#operation = - file

#operation = file - second_file

#operation = log2((1 + file) / (1 + second_file))

#operation = max(file, second_file)

#second_file = path for the second file

# To log transform your data you can also use transform and log_pseudocount:

# For the transform values:

# 'log1p': transformed_values = log(1 + initial_values)

# 'log': transformed_values = log(log_pseudocount + initial_values)

# 'log2': transformed_values = log2(log_pseudocount + initial_values)

# 'log10': transformed_values = log10(log_pseudocount + initial_values)

# '-log': transformed_values = - log(log_pseudocount + initial_values)

# For example:

#tranform = log

#log_pseudocount = 2

# When a transformation is applied, by default the y axis

# gives the transformed values, if you prefer to see

# the original values:

#y_axis_values = original

# If you want to have a grid on the y-axis

#grid = true

file_type = bigwig

[Ref]

file = Ref.gtf

  

# title of track (plotted on the right side)

title = Reference Genes

# height of track in cm (ignored if the track is overlay on top the previous track)

height = 2

# if you want to plot the track upside-down:

# orientation = inverted

# if you want to plot the track on top of the previous track. Options are 'yes' or 'share-y'.

# For the 'share-y' option the y axis values is shared between this plot and the overlay plot.

# Otherwise, each plot use its own scale

#overlay_previous = yes

  

# By default the transcript_name is used.

# If you want to use the gene_name:

prefered_name = gene_name

# By default, the gtf is transformed to transcripts

# If you want to use see only one structure per gene

merge_transcripts = true

# You can change the color of coding sequences by:

color = #3cb371

# height of track in cm

height = 5

# whether printing the labels

labels = false

# optional:

# by default the labels are not printed if you have more than 60 features.

# to change it, just increase the value:

#max_labels = 60

# optional: font size can be given to override the default size

fontsize = 10

# optional: line_width

#line_width = 0.5

# the display parameter defines how the gtf file is plotted.

# Default is 'stacked' where regions are plotted on different lines so

# we can see all regions and all labels.

# The other options are ['collapsed', 'interleaved', 'triangles']

# These options assume that the regions do not overlap.

# `collapsed`: The gtf regions are plotted one after the other in one line.

# `interleaved`: The gtf regions are plotted in two lines, first up, then down, then up etc.

# optional, default is black. To remove the border, simply set 'border_color' to none

# Not used in tssarrow style

border_color = none

# style to plot the genes when the display is not triangles

#style = UCSC

style = flybase

#style = tssarrow

# maximum number of gene rows to be plotted. This

# field is useful to limit large number of close genes

# to be printed over many rows. When several images want

# to be combined this must be set to get equal size

# otherwise, on each image the height of each gene changes

#gene_rows = 10

# by default the ymax is the number of

# rows occupied by the genes in the region plotted. However,

# by setting this option, the global maximum is used instead.

# This is useful to combine images that are all consistent and

# have the same number of rows.

#global_max_row = true

# If you want to plot all labels inside the plotting region:

#all_labels_inside = true

# If you want to display the name of the gene which goes over the plotted

# region in the right margin put:

labels_in_margin = true

# if you use UCSC style, you can set the relative distance between 2 arrows on introns

# default is 2

#arrow_interval = 2

# if you use tssarrow style, you can choose the length of the arrow in bp

# (default is 4% of the plotted region)

#arrow_length = 5000

# if you use flybase or tssarrow style, you can choose the color of non-coding intervals:

#color_utr = grey

# as well as the proportion between their height and the one of coding

# (by default they are the same height):

#height_utr = 1

# By default, for oriented intervals in flybase style,

# or bed files with less than 12 columns, the arrowhead is added

# outside of the interval.

# If you want that the tip of the arrow correspond to

# the extremity of the interval use:

# arrowhead_included = true

# optional. If not given is guessed from the file ending.

file_type = gtf
```


# 运行
```
pyGenomeTracks --tracks tracks.ini --region chr1:3051951-3052206 -o bigwig.png
```