#ATAC
[[ATAC-seq【上游分析】]]


## 比对脚本
```
#!/bin/bash
# 用途：批量提交bowtie2比对作业到LSF集群

# 定义样本列表和核心数配置
declare -A SAMPLES=(
    ["BFFS-1"]=8
    ["BFFS-2"]=8
    ["CHA1-1"]=8
    ["CHA1-2"]=4
)

# bowtie2索引前缀（请根据实际路径修改）
BOWTIE2_INDEX="/public/home/shjiang/project/wox9/ATAC-seq/genome/Ref"

# 检查bowtie2索引文件是否存在（检查第一个索引文件）
if [ ! -f "${BOWTIE2_INDEX}.1.bt2" ] && [ ! -f "${BOWTIE2_INDEX}.1.bt2l" ]; then
    echo "错误：找不到bowtie2索引文件 ${BOWTIE2_INDEX}.* ，请确认索引已构建。"
    exit 1
fi

for SAMPLE in "${!SAMPLES[@]}"; do
    CORES=${SAMPLES[$SAMPLE]}
    R1="${SAMPLE}_output_R1_paired.fq.gz"
    R2="${SAMPLE}_output_R2_paired.fq.gz"

    # 检查输入文件是否存在
    if [ ! -f "$R1" ] || [ ! -f "$R2" ]; then
        echo "[错误] 输入文件 $R1 或 $R2 不存在！跳过样本 $SAMPLE"
        continue
    fi

    # 输出文件名
    OUT_SAM="${SAMPLE}.bowtie2.sam"

    # 提交LSF作业
    bsub -J "bowtie2_${SAMPLE}" \
         -n "$CORES" \
         -o "%J.${SAMPLE}.out" \
         -e "%J.${SAMPLE}.err" \
         -R "span[hosts=1]" \
         -q normal \
         "module purge && module load Bowtie2/2.5.2 && \
          bowtie2 -x $BOWTIE2_INDEX -1 $R1 -2 $R2 -p $CORES -S $OUT_SAM"

    echo "已提交样本 $SAMPLE (使用 $CORES 核) 进行bowtie2比对"
done

echo "所有bowtie2比对作业已提交！使用 bjobs 查看状态。"

```

