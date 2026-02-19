#ATAC
[[ATAC-seq【上游分析】]]




## 软件调用
```
modulel load cutadapt/3.1-Python-3.6.5
```

## 循环脚本
```
#BSUB -J hisat2
#BSUB -n 1
#BSUB -R span[hosts=1]
#BSUB -o %J.out
#BSUB -e %J.err

bash cutseq.sh
```

## 运行脚本
```
#!/bin/bash

# 创建输出目录
mkdir -p trimmed_fastq

# 遍历所有符合 *.R1.fastq.gz 的文件
for R1 in *.R1.fastq.gz; do
    # 根据R1文件名推断对应的R2文件名
    R2=${R1/.R1./.R2.}

    # 定义输出文件路径，去掉 .fastq.gz 后缀并添加 .trimmed.fastq
    out_R1="trimmed_fastq/${R1%.fastq.gz}.trimmed.fastq"
    out_R2="trimmed_fastq/${R2%.fastq.gz}.trimmed.fastq"

    # 运行cutadapt，所有参数写在一行，日志重定向到文件
    cutadapt -a AGATCGGAAGAGC -A AGATCGGAAGAGC -q 20 -m 30 \
        -o "$out_R1" -p "$out_R2" "$R1" "$R2" --cores=4 \
        > "trimmed_fastq/${R1%.fastq.gz}.cutadapt.log" 2>&1

    # 输出处理完成的提示
    echo "已完成: $R1 和 $R2"
done

```