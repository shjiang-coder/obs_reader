[[功能注释]]
#功能注释
[[RNA-seq]]

# 注释流程

![[Pasted image 20250702115159.png]]

# 注释文件
#Ghi_TF_list txt
![[Ghi_TF_list.txt]]

# 注释脚本
## 脚本
### extract_tf_info.py
```python
#!/usr/bin/env python3

import argparse

def main():
    # 设置命令行参数
    parser = argparse.ArgumentParser(description='根据基因ID从Ghi_TF_list.txt中提取对应信息')
    parser.add_argument('-d', '--diff_file', required=True, help='差异基因文件 (diff_gene.txt)')
    parser.add_argument('-t', '--tf_file', required=True, help='转录因子列表文件 (Ghi_TF_list.txt)')
    parser.add_argument('-o', '--output', help='输出文件路径，默认打印到标准输出')
    args = parser.parse_args()v
    # 读取差异基因文件，提取所有基因ID
    with open(args.diff_file, 'r') as f:
        # 假设每行一个基因ID，去除首尾空白字符
        gene_ids = {line.strip() for line in f if line.strip()}
    # 读取转录因子列表文件，提取匹配的行
    results = [] 
    with open(args.tf_file, 'r') as f:
        for line in f:
            fields = line.strip().split('\t')  # 假设文件使用制表符分隔
            if not fields:  # 跳过空行
                continue
            gene_id = fields[0]
            if gene_id in gene_ids:
                # 提取第二列和第三列（索引1和2）
                if len(fields) >= 3:
                    results.append((fields[1], fields[2]))
                elif len(fields) == 2:
                    results.append((fields[1], ''))  # 第三列不存在时用空字符串填充
                else:
                    # 数据格式异常，至少需要两列
                    print(f"警告: 行 '{line.strip()}' 格式不完整，跳过", file=sys.stderr)
    # 输出结果
    if args.output:
        with open(args.output, 'w') as f:
            for col2, col3 in results:
                f.write(f"{col2}\t{col3}\n")
        print(f"结果已保存到 {args.output}")
    else:
        # 直接打印到标准输出
        for col2, col3 in results:
            print(f"{col2}\t{col3}")
if __name__ == "__main__":

    main()
```
### 输出屏幕
```python
python3 extract_tf_info.py -d diff_gene.txt -t Ghi_TF_list.txt
```
### 输出文件
```python
python3 extract_tf_info.py -d diff_gene.txt -t Ghi_TF_list.txt -o TM1_NBI_top50_DFG.txt
```

## 结果文件
![[output.txt]]
# 统计词频
### word_freq.py 脚本
```python
#!/usr/bin/env python3

from collections import Counter

def main():
    input_file = "output.txt"
    output_file = "word_freq.txt"
    
    # 初始化词频计数器
    word_counts = Counter()
    
    # 读取输入文件并统计第二列词频
    with open(input_file, 'r', encoding='utf-8') as f:
        for line in f:
            # 去除首尾空白并分割，默认按空白字符分割
            fields = line.strip().split()
            
            # 确保该行至少有两列数据
            if len(fields) >= 2:
                word = fields[1]
                word_counts[word] += 1
    
    # 按词频从高到低排序
    sorted_words = word_counts.most_common()
    
    # 将统计结果写入输出文件，格式为“词\t频数”
    with open(output_file, 'w', encoding='utf-8') as f:
        for word, count in sorted_words:
            f.write(f"{word}\t{count}\n")
    
    print(f"词频统计完成，结果已保存到 {output_file}")

if __name__ == "__main__":
    main()

```
### 运行脚本
```
python word_freq.py
```
# 词云图可视化

## 脚本
```R
#下调基因蓝色
setwd("E:\\PlantTB")
library(wordcloud2)
library(scales)  # 用于颜色映射

# 读取词频数据
word_list <- read.table("frq_word.txt", header = FALSE, sep = "\t", stringsAsFactors = FALSE)

# 定义颜色映射函数（例如从绿色到黄色到红色）
color_func <- colorRampPalette(c("#d1e5f0", "#92c5de", "#2166ac"))

# 归一化词频到0-1范围
freq_norm <- scales::rescale(word_list[,2], to = c(1, 100))  # 映射到1-100区间

# 为每个词分配颜色
word_list$color <- color_func(100)[as.integer(freq_norm)]

# 绘制词云
wordcloud2(word_list,
           size = 1,
           fontFamily = 'Segoe UI',
           color = word_list$color,  # 使用自定义颜色
           backgroundColor = "white",
           shape = "circle"
)
）


#上调基因黄色
setwd("E:\\PlantTB")
library(wordcloud2)
library(scales)  # 用于颜色映射

# 读取词频数据
word_list <- read.table("up_fre.txt", header = FALSE, sep = "\t", stringsAsFactors = FALSE)

# 定义颜色映射函数（例如从绿色到黄色到红色）
#color_func <- colorRampPalette(c("#d1e5f0", "#92c5de", "#2166ac"))
color_func <- colorRampPalette(c("#fee090", "#fdae61", "#d73027"))
# 归一化词频到0-1范围
freq_norm <- scales::rescale(word_list[,2], to = c(1, 100))  # 映射到1-100区间

# 为每个词分配颜色
word_list$color <- color_func(100)[as.integer(freq_norm)]

# 绘制词云
wordcloud2(word_list,
           size = 1,
           fontFamily = 'Segoe UI',
           color = word_list$color,  # 使用自定义颜色
           backgroundColor = "white",
           shape = "circle"
)
）

```
### 可视化渐变
![[Pasted image 20250702113707.png]]


### 正常配色脚本
```R
library(wordcloud2)

# 读取词频数据，假设文件word.txt格式为两列：词语和频数
word_list <- read.table("word.txt", header = FALSE, sep = "\t", stringsAsFactors = FALSE)

wordcloud2(word_list,
           size = 1,                      # 字体大小，建议用数字，如1
           fontFamily = 'Segoe UI',       # 字体名称，注意大小写和拼写
           fontWeight = 'bold',           # 字体粗细
           color = 'random-dark',         # 字体颜色
           backgroundColor = "white",     # 背景颜色，注意大小写
           shape = "circle"               # 轮廓形状
)

```
### 可视化正常配色
![[Pasted image 20250702114044.png]]

### 调色网站
[ColorBrewer: Color Advice for Maps](https://colorbrewer2.org/#type=diverging&scheme=PRGn&n=8)