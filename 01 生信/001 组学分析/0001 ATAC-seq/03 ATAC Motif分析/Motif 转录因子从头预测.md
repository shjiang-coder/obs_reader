#ATAC
[[ATAC-seq【上游分析】]]
# 调用软件
```
 conda create -n meme meme-suite -c bioconda
```

# 运行
```
#!/bin/bash

INPUT=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/peaks
OUTPUT=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/meme_out_file

# 创建输出目录
mkdir -p "$OUTPUT"

# 运行 meme，输出目录指定为 $OUTPUT 下对应子目录
meme "$INPUT/BFFS-1.peak.fa" -oc "$OUTPUT/BFFS_1_meme_out" -dna -nmotifs 5
meme "$INPUT/BFFS_2.peak.fa" -oc "$OUTPUT/BFFS_2_meme_out" -dna -nmotifs 5
meme "$INPUT/CHA1_1.peak.fa" -oc "$OUTPUT/CHA1_1_meme_out" -dna -nmotifs 5
meme "$INPUT/CHA1_2.peak.fa" -oc "$OUTPUT/CHA1_2_meme_out" -dna -nmotifs 5

  
```