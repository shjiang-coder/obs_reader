#RNA
[[RNA-seq]]
#### 注意事项
##### 注释文件后缀是gtf文件还是gff文件 
##### fastq格式还是fq格式
##### 环境变量路径后面是含有/
##### 脚本中的/是否已经含有
##### hiseq定量注释文件用含有gene_id
---


# 数据质控
## 软件调用
```
module load  FastQC
```
## 运行
```
fastqc *.gz
```

# 质控html查看
![[Pasted image 20250701212006.png]]

# 参考基因组建立索引
## 软件调用
```
module load hisat2/2.2.1
```
## 运行
```
hisat2-build -p 8 Ref.fa Ref
```


# 基因组比对
## 软件调用
```
module load hisat2/2.2.1
```
## 运行
```
hisat2 -p 8 -x '$genome_index' \
  -1 '${prefix}/${index}R1.fastq.gz' \
  -2 '${prefix}/${index}R2.fastq.gz' \
  -S '${index}.sam' \
  --un-conc-gz '${index}_unmapped.fq' || { echo '错误: hisat2比对失败'; exit 1; }
```


# 筛选比对唯一的Reads
```
grep -E '@|NH:i:1' '${index}.sam' > '${index}.uniq.sam
```

# bam文件排序
## 软件调用
```
module load SAMtools/1.9
```
## 运行
```
samtools sort -@ 2 '${index}.uniq.sam
```

# 定量
## 软件调用
```
module load HTSeq/0.11.2
```
## 运行
```
htseq-count -f bam -r pos '${bam_path}/${index}.Aligned.uniq.bam
```

# 脚本
sample_scan.lsf
```
#BSUB -J hisat2
#BSUB -n 1
#BSUB -R span[hosts=1]
#BSUB -o %J.out
#BSUB -e %J.err

#使用for循环语句，遍历指定目录下所有以_R1.fastq.gz结尾的文件
for sample in /public/home/shjiang/project/wox9/RNA-seq/*.R1.fastq.gz;do
#使用basename命令获取$sample变量的文件名部分，并使用sed命令将文件名中的_R1.fastq.gz替换为空字符串，最终将结果赋值给index变量
index=$(basename $sample |sed 's/.R1.fastq.gz//')
#使用sh命令执行名为RNA.sh的脚本，并将当前循环到的文件路径${sample}作为参数传递给脚本。&表示在后台运行脚本
sh Run_run.sh ${sample} &
#使用sleep命令暂停脚本的执行，以防止同时执行太多的脚本
sleep 10
done
#wait命令等待所有后台运行的脚本执行完毕
wait
#总体而言，该脚本的功能是循环遍历指定目录下的文件，并将每个文件路径作为参数传递给名为RNA.sh的脚本进行处理。通过使用&和wait命令，可以实现并行处理多个文件，提高处理速度
```


Run_run.sh
```bash
#!/bin/bash

set -e  # 遇错即退出

  

# 接收输入参数（fq文件路径）

sample=$1

if [ -z "$sample" ]; then

    echo "用法: $0 <样本_1.fq.gz路径>"

    exit 1

fi

  

# 提取样本名和路径

index=$(basename "$sample" | sed 's/_1.fq.gz//')

prefix=$(dirname "$sample")

  

# 定义常量路径

genome_index=/public/home/shjiang/project/cotton_genome/NAU/TM1_NBI/Ref

bam_path=/public/home/shjiang/project/wox9/RNA-seq/NBI_rna_analysis/bam/

Genecounts_path=/public/home/shjiang/project/wox9/RNA-seq/NBI_rna_analysis/Genecounts/

gtf=/public/home/shjiang/project/cotton_genome/NAU/TM1_NBI/Ref.gtf

  

# 创建输出目录

mkdir -p "$bam_path" "$Genecounts_path"

  

# 1. 比对（hisat2）

bsub -K -J hisat2_1 -n 8 -o %J.hisat2_1.out -e %J.hisat2_1.err -R "span[hosts=1]" bash -c "

module purge

echo '正在比对样本: $index'

hisat2 -p 8 -x '$genome_index' \

  -1 '${prefix}/${index}_1.fq.gz' \

  -2 '${prefix}/${index}_2.fq.gz' \

  -S '${index}.sam' \

  --un-conc-gz '${index}_unmapped.fq' || { echo '错误: hisat2比对失败'; exit 1; }

"

  

# 2. 筛选唯一比对的reads

bsub -K -J hisat2_2 -n 1 -o %J.hisat2_2.out -e %J.hisat2_2.err -R "span[hosts=1]" bash -c "

module purge

module load Python/3.8.6

echo '正在筛选唯一比对的reads: $index'

grep -E '@|NH:i:1' '${index}.sam' > '${index}.uniq.sam' || { echo '错误: grep筛选失败'; exit 1; }

"

  

# 3. 排序BAM文件

bsub -K -J hisat2_3 -n 2 -o %J.hisat2_3.out -e %J.hisat2_3.err -R "span[hosts=1]" bash -c "

module purge

module load SAMtools/1.9

echo '正在排序BAM文件: $index'

samtools sort -@ 2 '${index}.uniq.sam' -o '${bam_path}/${index}.Aligned.uniq.bam' || { echo '错误: samtools排序失败'; exit 1; }

echo '正在清理中间文件: $index'

rm '${index}.sam' '${index}.uniq.sam'

"

  

# 4. 基因计数

bsub -K -J hisat2_4 -n 1 -o %J.hisat2_4.out -e %J.hisat2_4.err -R "span[hosts=1]" bash -c "

module purge

module load HTSeq/0.11.2

echo '正在进行基因计数: $index'

htseq-count -f bam -r pos '${bam_path}/${index}.Aligned.uniq.bam' '$gtf' \

  > '${Genecounts_path}/${index}.Genecounts' 2> '${Genecounts_path}/${index}.htseq.log' || { echo '错误: htseq-count计数失败'; exit 1; }

echo '样本 $index 处理完成!'

"
```


# 批量FPKM处理
```
module load R/4.3.2

# 设置前缀路径，建议放在脚本开头统一定义
prefix=/public/home/shjiang/project/wox9/RNA-seq/NBI_rna_analysis/Genecounts/count/

mkdir -p logs

# 3. FPKM预处理，调用R脚本
ls ${prefix}*duck.Genecounts | while read -r id; do
    sampleSample=$(basename "$id")
    echo "处理样本文件：$sampleSample"
    sampleID=${sampleSample%%.*}
    echo "样本ID：$sampleID"
    Rscript 1.add_geneid_from.R "$id" 1>./logs/"$sampleID".log 2>&1
done

sleep 10
wait

# 4. FPKM转化，调用另一个R脚本，后台运行
ls ${prefix}*_tmp.xlsx | while read -r id; do
    echo "处理文件：$id"
    sampleSample=$(basename "$id")
    echo "样本文件名：$sampleSample"
    sampleID=${sampleSample%%.*}
    echo "样本ID：$sampleID"
    Rscript 2.RNA_fpkm.R "$id" gene_length.csv 1>./logs/"$sampleID".log 2>&1 &
    echo "已完成 $sampleSample"
done

wait

```






# 整合FPKM文件
## 含有id
```
# 先给 BFFS-1duck.Genecounts 第一列加标题 geneid
(echo geneid; cut -f1 BFFS-1duck.Genecounts) > tmp_geneid_col.txt

# 再用 paste 把新列和原文件横向合并，制表符分隔
paste tmp_geneid_col.txt 72_RNA_seq_fpkm.txt > output.txt

# 删除临时文件
rm tmp_geneid_col.txt

```




# 合并所有原始count
## 脚本
```
#!/usr/bin/env python3

import os

import argparse

import pandas as pd

from pathlib import Path

from typing import List, Dict, Tuple

  

def parse_arguments():

    """解析命令行参数"""

    parser = argparse.ArgumentParser(description='整合多个RNA-seq定量文件为表达矩阵')

    parser.add_argument('-i', '--input', required=True, help='输入目录，包含所有定量文件')

    parser.add_argument('-o', '--output', required=True, help='输出表达矩阵文件路径')

    parser.add_argument('-p', '--pattern', default='*.tsv', help='文件匹配模式，例如"*.tsv"或"*.counts"')

    parser.add_argument('--header', action='store_true', help='定量文件是否包含表头')

    parser.add_argument('--gene_col', type=int, default=0, help='基因ID所在列的索引（从0开始）')

    parser.add_argument('--count_col', type=int, default=1, help='表达量所在列的索引（从0开始）')

    parser.add_argument('--sep', default='\t', help='文件分隔符，默认为制表符')

    parser.add_argument('--skip_rows', type=int, default=0, help='跳过文件开头的行数')

    return parser.parse_args()

  

def read_counts_file(file_path: Path, gene_col: int, count_col: int,

                     header: bool, sep: str, skip_rows: int) -> pd.DataFrame:

    """读取单个定量文件并返回基因表达量数据框"""

    try:

        # 读取文件

        df = pd.read_csv(file_path, sep=sep, header=0 if header else None, skiprows=skip_rows)

        # 提取基因ID和表达量列

        if gene_col >= len(df.columns) or count_col >= len(df.columns):

            raise ValueError(f"列索引超出范围：文件 {file_path} 只有 {len(df.columns)} 列")

        # 使用样本名作为列名（去除文件扩展名）

        sample_name = file_path.stem

        # 选择基因ID列和表达量列，并设置列名

        counts_df = df.iloc[:, [gene_col, count_col]].copy()

        counts_df.columns = ['gene_id', sample_name]

        return counts_df

    except Exception as e:

        print(f"读取文件 {file_path} 时出错: {e}")

        return pd.DataFrame(columns=['gene_id'])

  

def merge_counts_files(file_paths: List[Path], gene_col: int, count_col: int,

                       header: bool, sep: str, skip_rows: int) -> pd.DataFrame:

    """整合多个定量文件为一个表达矩阵"""

    all_counts = []

    # 读取所有文件

    for file_path in file_paths:

        counts_df = read_counts_file(file_path, gene_col, count_col, header, sep, skip_rows)

        if not counts_df.empty:

            all_counts.append(counts_df)

    if not all_counts:

        raise ValueError("没有成功读取任何文件")

    # 合并所有数据框，使用outer join保留所有基因

    merged_df = all_counts[0]

    for df in all_counts[1:]:

        merged_df = pd.merge(merged_df, df, on='gene_id', how='outer')

    # 将基因ID列设置为索引

    merged_df.set_index('gene_id', inplace=True)

    # 按基因名排序

    merged_df.sort_index(inplace=True)

    # 将缺失值填充为0

    merged_df.fillna(0, inplace=True)

    return merged_df

  

def main():

    args = parse_arguments()

    # 获取所有匹配的文件

    input_dir = Path(args.input)

    file_paths = list(input_dir.glob(args.pattern))

    if not file_paths:

        raise FileNotFoundError(f"在目录 {args.input} 中未找到匹配 {args.pattern} 的文件")

    print(f"找到 {len(file_paths)} 个定量文件")

    # 整合表达矩阵

    try:

        merged_df = merge_counts_files(

            file_paths=file_paths,

            gene_col=args.gene_col,

            count_col=args.count_col,

            header=args.header,

            sep=args.sep,

            skip_rows=args.skip_rows

        )

        # 保存表达矩阵

        merged_df.to_csv(args.output, sep='\t', na_rep='nan')

        print(f"表达矩阵已保存至 {args.output}")

        print(f"矩阵维度: {merged_df.shape} (基因数 x 样本数)")

    except Exception as e:

        print(f"整合表达矩阵时出错: {e}")

  

if __name__ == "__main__":

    main()
```

## 运行脚本命令
```
python ./merge_expression_matrix.py -i /public/home/shjiang/project/wox9/RNA-seq/NBI_rna_analysis/Genecounts/dusk -o merged_counts.tsv -p "*.Genecounts" --gene_col 0 --count_col 1
```

## 输入文件
![[BFFS-1_dusk.genecounts]]

## 输出文件
![[merged_counts 1.tsv]]