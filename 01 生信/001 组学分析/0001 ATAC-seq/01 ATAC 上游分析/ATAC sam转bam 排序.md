#ATAC
[[ATAC-seq【上游分析】]]

```
#!/bin/bash
# 用途：批量将SAM转排序BAM并建立索引，然后提交mcsa3峰值调用作业到LSF集群

# 定义样本列表和核心数配置
declare -A SAMPLES=(
    ["BFFS-1"]=8
    ["BFFS-2"]=8
    ["CHA1-1"]=8
    ["CHA1-2"]=4
)

for SAMPLE in "${!SAMPLES[@]}"; do
    CORES=${SAMPLES[$SAMPLE]}
    SAM="${SAMPLE}.bowtie2.sam"
    BAM="${SAMPLE}.sorted.bam"

    # 检查sam文件是否存在
    if [ ! -f "$SAM" ]; then
        echo "[错误] 输入文件 $SAM 不存在！跳过样本 $SAMPLE"
        continue
    fi

    # 如果排序后的bam不存在，则进行转换和排序
    if [ ! -f "$BAM" ]; then
        echo "正在将 $SAM 转换为排序后的 BAM 文件 $BAM ..."
        module purge
        module load samtools

        # 转换sam到bam并排序
        samtools view -@ "$CORES" -bS "$SAM" | samtools sort -@ "$CORES" -o "$BAM"

        # 建立bam索引
        samtools index "$BAM"

        if [ $? -ne 0 ]; then
            echo "[错误] samtools处理失败，跳过样本 $SAMPLE"
            continue
        fi
        echo "完成 $SAMPLE 的sam转bam、排序及索引。"
    else
        echo "排序后的BAM文件 $BAM 已存在，跳过转换步骤。"
    fi

    # 输出目录或文件前缀
    OUT_PREFIX="${SAMPLE}_mcsa3"

    # 提交LSF作业进行mcsa3峰值调用
    bsub -J "mcsa3_${SAMPLE}" \
         -n "$CORES" \
         -o "%J.${SAMPLE}.mcsa3.out" \
         -e "%J.${SAMPLE}.mcsa3.err" \
         -R "span[hosts=1]" \
         -q normal \
         "module purge && module load mcsa3 && \
          mcsa3 callpeak -t $BAM -o ${OUT_PREFIX} -p $CORES"

    echo "已提交样本 $SAMPLE (使用 $CORES 核) 进行mcsa3峰值调用"
done

echo "所有mcsa3峰值调用作业已提交！使用 bjobs 查看状态。"

```