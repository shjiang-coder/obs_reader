#ATAC
[[ATAC-seq【上游分析】]]
## 脚本
```
#!/bin/bash
# 用途：批量提交mcsa3峰值调用作业到LSF集群

# 定义样本列表和核心数配置
declare -A SAMPLES=(
    ["BFFS-1"]=8
    ["BFFS-2"]=8
    ["CHA1-1"]=8
    ["CHA1-2"]=4
)

for SAMPLE in "${!SAMPLES[@]}"; do
    CORES=${SAMPLES[$SAMPLE]}
    BAM="${SAMPLE}.sorted.bam"

    # 检查bam文件是否存在
    if [ ! -f "$BAM" ]; then
        echo "[错误] 输入文件 $BAM 不存在！跳过样本 $SAMPLE"
        continue
    fi

    # 输出目录或文件前缀
    OUT_PREFIX="${SAMPLE}_mcsa3"

    # 提交LSF作业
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


# mcasa2  call peak
```
macs2 callpeak -t CHA1_2_sorted.bam -f BAMPE -n CHA1_2 \
--outdir results/ --gsize 2.5e9 --nomodel --shift -100 --extsize 200 \
--keep-dup 1 -q 0.01
```