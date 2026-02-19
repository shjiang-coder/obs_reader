#ATAC
[[ATAC-seq【上游分析】]]
# 数据准备
### 储存
```

```

# 数据质控

```
#!/bin/bash
# 用途：批量提交Trimmomatic作业到LSF集群（单核版本）

declare -a SAMPLES=("BFFS-1" "BFFS-2" "CHA1-1" "CHA1-2")

ADAPTER_FILE="adapters.fa"
if [ ! -f "$ADAPTER_FILE" ]; then
    echo "错误：找不到接头文件 $ADAPTER_FILE！请确保文件存在。"
    exit 1
fi

for SAMPLE in "${SAMPLES[@]}"; do
    R1="${SAMPLE}.R1.fastq.gz"
    R2="${SAMPLE}.R2.fastq.gz"

    if [ ! -f "$R1" ] || [ ! -f "$R2" ]; then
        echo "[错误] 输入文件 $R1 或 $R2 不存在！跳过样本 $SAMPLE"
        continue
    fi

    bsub -J "trim_${SAMPLE}" \
         -n 1 \
         -o "%J.${SAMPLE}.out" \
         -e "%J.${SAMPLE}.err" \
         -R "span[hosts=1]" \
         -q normal \
         "module purge && module load Trimmomatic && \
          java -jar \$EBROOTTRIMMOMATIC/trimmomatic-0.32.jar PE -phred33 \
          $R1 $R2 \
          ${SAMPLE}_output_R1_paired.fq.gz ${SAMPLE}_output_R1_unpaired.fq.gz \
          ${SAMPLE}_output_R2_paired.fq.gz ${SAMPLE}_output_R2_unpaired.fq.gz \
          ILLUMINACLIP:${ADAPTER_FILE}:2:30:10"

    echo "已提交样本 $SAMPLE (使用 1 核)"
done

echo "所有作业已提交！使用 bjobs 查看状态。"

```