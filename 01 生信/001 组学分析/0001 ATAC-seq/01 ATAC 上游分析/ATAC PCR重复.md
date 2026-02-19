#ATAC
[[ATAC-seq【上游分析】]]

# 调用软件
```
module load picard/2.23.9
```

# PCR 去重

## 脚本
```
#调用软件
module load picard/2.23.9

  
#输入文件目录
INTDIR=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam


java -jar ${EBROOTPICARD}picard.jar MarkDuplicates \
  REMOVE_DUPLICATES=true \
  I=${INTDIR}/CHA1-1.sorted.bam \
  O=${INTDIR}/test_CHA1-1.sorted.bam \
  M=${INTDIR}/test_CHA1-1.log

  

java -jar ${EBROOTPICARD}picard.jar MarkDuplicates \
  REMOVE_DUPLICATES=true \
  I=${INTDIR}/CHA1-2.sorted.bam \
  O=${INTDIR}/test_CHA1-2.sorted.bam \
  M=${INTDIR}/test_CHA1-2.log
```


## 循环
```
module load picard/2.23.9

INTDIR=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/
PICARD_JAR=${EBROOTPICARD}/picard.jar

for sample in CHA1-1 CHA1-2; do
  java -jar "$PICARD_JAR" MarkDuplicates \
    REMOVE_DUPLICATES=true \
    I=${INTDIR}${sample}.sorted.bam \
    O=${INTDIR}test_${sample}.sorted.bam \
    M=${INTDIR}test_${sample}.log
done

```

## 批量脚本
```[#!/bin/bash

  

module load picard/2.23.9

module load SAMtools

  

INTDIR=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/

  

# 样本列表，根据实际修改

samples=("CHA1-1" "CHA1-2" "BFFS-1" "BFFS-2")

  

for sample in "${samples[@]}"; do

  echo "Processing sample: $sample"

  

  input_bam="${INTDIR}${sample}.raw.bam"

  dedup_bam="${INTDIR}tmp_${sample}.sorted.bam"

  final_bam="${INTDIR}${sample}.uniq_fin.bam"

  log_file="${INTDIR}uniq_fin${sample}.log"

  

  # 1. MarkDuplicates 去除重复

  java -jar ${EBROOTPICARD}picard.jar MarkDuplicates \

    REMOVE_DUPLICATES=true \

    I="$input_bam" \

    O="$dedup_bam" \

    M="$log_file"

  

  if [ $? -ne 0 ]; then

    echo "MarkDuplicates failed for $sample"

    continue

  fi

  

  # 2. 建立索引

  samtools index "$dedup_bam"

  if [ $? -ne 0 ]; then

    echo "samtools index failed for $dedup_bam"

    continue

  fi

  

  # 3. 过滤 chrM 和 chrP

  samtools view -h "$dedup_bam" | \

    grep -v -E 'chrM|chrP' | \

    samtools view -b -o "$final_bam" -

  

  if [ $? -ne 0 ]; then

    echo "Filtering failed for $dedup_bam"

    continue

  fi

  

  echo "Sample $sample processed successfully."

done](<#!/bin/bash

# 加载picard模块
echo "[$(date)] 开始加载picard模块" | tee -a picard_process.log
module load picard/2.23.9
echo "[$(date)] picard模块加载完成" | tee -a picard_process.log

# 输入文件目录
INTDIR=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam

# 处理CHA1-2样本
echo "[$(date)] 开始处理 CHA1-2.raw.bam" | tee -a picard_process.log
java -jar "${EBROOTPICARD}/picard.jar" MarkDuplicates \
  REMOVE_DUPLICATES=true \
  I="${INTDIR}/CHA1-2.raw.bam" \
  O="${INTDIR}/test_CHA1-2.raw.bam" \
  M="${INTDIR}/test_CHA1-2.log" 2%3E&1 | tee -a picard_process.log

if [ $? -eq 0 ]; then
  echo "[$(date)] CHA1-2样本去重完成" | tee -a picard_process.log
else
  echo "[$(date)] CHA1-2样本去重失败" | tee -a picard_process.log
fi

# 处理CHA1-1样本
echo "[$(date)] 开始处理 CHA1-1.raw.bam" | tee -a picard_process.log
java -jar "${EBROOTPICARD}/picard.jar" MarkDuplicates \
  REMOVE_DUPLICATES=true \
  I="${INTDIR}/CHA1-1.raw.bam" \
  O="${INTDIR}/test_CHA1-1.raw.bam" \
  M="${INTDIR}/test_CHA1-1.log" 2>&1 | tee -a picard_process.log

if [ $? -eq 0 ]; then
  echo "[$(date)] CHA1-1样本去重完成" | tee -a picard_process.log
else
  echo "[$(date)] CHA1-1样本去重失败" | tee -a picard_process.log
fi

echo "[$(date)] 所有样本处理完成" | tee -a picard_process.log>)
```