#ATAC
[[ATAC-seq【上游分析】]]

# 调用软件
```
 conda create -n meme meme-suite -c bioconda
```

# 运行
```


tomtom_INPUT=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/peaks/tomtom_out_file
peak_fa_INPUT=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/peaks
data=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/peaks/motif_databases/JASPAR
OUTPUT=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/peaks
cd $INPUT

#数据预处理
#BFFS_1
cd $tomtom_INPUT/BFFS_1_tomtom_out/
awk '{print $2}' $tomtom_INPUT/BFFS_1_tomtom_out/tomtom.tsv > $tomtom_INPUT/BFFS_1_tomtom_out/TF.id
grep -Ff TF.id $data/JASPAR2022_CORE_plants_non-redundant_v2.meme > matched_Motif_ID.txt

#BFFS_2
cd $tomtom_INPUT/BFFS_2_tomtom_out/
awk '{print $2}' $tomtom_INPUT/BFFS_2_tomtom_out/tomtom.tsv > $tomtom_INPUT/BFFS_2_tomtom_out/TF.id
grep -Ff TF.id $data/JASPAR2022_CORE_plants_non-redundant_v2.meme > matched_Motif_ID.txt

#CHA1_1
cd $tomtom_INPUT/CHA1_1_tomtom_out/
awk '{print $2}' $tomtom_INPUT/CHA1_1_tomtom_out/tomtom.tsv > $tomtom_INPUT/CHA1_1_tomtom_out/TF.id

grep -Ff TF.id $data/JASPAR2022_CORE_plants_non-redundant_v2.meme > matched_Motif_ID.txt

#CHA1_2
cd $tomtom_INPUT/CHA1_2_tomtom_out/
awk '{print $2}' $tomtom_INPUT/CHA2_1_tomtom_out/tomtom.tsv > $tomtom_INPUT/CHA2_1_tomtom_out/TF.id

grep -Ff TF.id $data/JASPAR2022_CORE_plants_non-redundant_v2.meme > matched_Motif_ID.txt



fimo --oc $OUTPUT/BFFS-1_fimo_output $tomtom_INPUT/BFFS_1_tomtom_out/matched_Motif_ID.txt $peak_fa_INPUT/BFFS-1.peak.fa

fimo --oc $OUTPUT/BFFS-1_fimo_output $tomtom_INPUT/BFFS_2_tomtom_out/matched_Motif_ID.txt $peak_fa_INPUT/BFFS_2.peak.fa

fimo --oc $OUTPUT/BFFS-1_fimo_output $tomtom_INPUT/CHA1_1_tomtom_out/matched_Motif_ID.txt $peak_fa_INPUT/CHA1_1.peak.fa

fimo --oc $OUTPUT/BFFS-1_fimo_output $tomtom_INPUT/CHA1_2_tomtom_out/matched_Motif_ID.txt $peak_fa_INPUT/CGA1_2.peak.fa


```


# 循环脚本
```
#!/bin/bash

tomtom_INPUT=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/peaks/tomtom_out_file
peak_fa_INPUT=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/peaks
data=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/peaks/motif_databases/JASPAR
OUTPUT=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/peaks

# 样本和对应peak文件名映射
declare -A samples=(
    ["BFFS_1"]="BFFS-1.peak.fa"
    ["BFFS_2"]="BFFS_2.peak.fa"
    ["CHA1_1"]="CHA1_1.peak.fa"
    ["CHA1_2"]="CHA1_2.peak.fa"
)

for sample in "${!samples[@]}"; do
    tomtom_dir="$tomtom_INPUT/${sample}_tomtom_out"
    peak_file="${samples[$sample]}"
    
    if [ ! -d "$tomtom_dir" ]; then
        echo "目录不存在: $tomtom_dir，跳过 $sample"
        continue
    fi
    
    # 进入tomtom输出目录
    cd "$tomtom_dir" || { echo "无法进入目录 $tomtom_dir"; continue; }
    
    # 提取第二列（跳过表头）作为TF.id
    awk 'NR>1 {print $2}' tomtom.tsv > TF.id
    
    # 根据TF.id筛选motif
    grep -Ff TF.id "$data/JASPAR2022_CORE_plants_non-redundant_v2.meme" > matched_Motif_ID.txt
    
    # 创建fimo输出目录
    fimo_out_dir="$OUTPUT/${sample}_fimo_output"
    mkdir -p "$fimo_out_dir"
    
    # 运行fimo
    fimo --oc "$fimo_out_dir" matched_Motif_ID.txt "$peak_fa_INPUT/$peak_file"
done

```