
## 运行
```

```


## 脚本
```
  

module load deepTools/3.5.5

bamCoverage -p 1 \

  --bam /public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/BFFS-1.sorted.bam \

  -o BFFS_1_ATAC.bw \

  --effectiveGenomeSize 2.4e9 \

  --binSize 50 \

  --normalizeUsing CPM \
```

## 注释转录组的pytrack

```
  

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
```


# 基因结构可视化
[Gviz - 基因组数据可视化](https://mp.weixin.qq.com/s/YrMOE25dgyceVgVkv9DKpg)

## Gviz包介绍

**Gviz软件包简介**

Gviz作为一款R包，旨在提供一个结构化的可视化框架，以沿着基因组坐标绘制任何类型的数据。它还允许整合来自_UCSC_或_ENSEMBL_等来源的公开基因组注释数据。

与大多数基因组浏览器一样，单独类型的基因组特征或数据由单独的_Track_表示。

**由于内容较多，将分为上/下两部分推送，欢迎关注**

```
library(Gviz)  
library(GenomicRanges)  
#加载数据 : class = GRanges  
data(cpgIslands)  
cpgIslands
atrack <- AnnotationTrack(cpgIslands, name = "CpG")  
p<-plotTracks(atrack)
## 基因组坐标  
gtrack <- GenomeAxisTrack()  
plotTracks(list(gtrack, atrack))
# genome : "hg19"   
gen<-genome(cpgIslands)  
# Chromosme name : "chr7"  
chr <- as.character(unique(seqnames(cpgIslands)))  
# Ideogram track  
itrack <- IdeogramTrack(genome = gen, chromosome = chr)  
plotTracks(list(itrack, gtrack, atrack))
data(geneModels)  
head(geneModels)  
  
# 画图  
grtrack <- GeneRegionTrack(geneModels, genome = gen,  
                           chromosome = chr, name = "Gene Model")  
plotTracks(list(itrack, gtrack, atrack, grtrack))

# 使用 from 和 to 参数进行缩放  
plotTracks(list(itrack, gtrack, atrack, grtrack),  
           from = 26700000, to = 26750000)  
  
# 使用 extend.left 和 extend.right 进行缩放  
# 这些参数是相对于当前显示的范围，  
# 并且可用于在绘图的一端或两端快速扩展视图。  
plotTracks(list(itrack, gtrack, atrack, grtrack),  
           extend.left = 0.5, extend.right = 500000)  
  
# 删除外显子的边界,更好的展示图片  
plotTracks(list(itrack, gtrack, atrack, grtrack),  
           extend.left = 0.5, extend.right = 500000, col = NULL)
```