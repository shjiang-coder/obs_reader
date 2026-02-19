#ATAC
[[ATAC-seq【上游分析】]]

# 调用软件
```
 conda create -n meme meme-suite -c bioconda
```

# 运行

```
#!/bin/bash

INPUT=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/meme_out_file
DATA=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/peaks/motif_databases/JASPAR
OUTPUT=/public/home/shjiang/project/wox9/ATAC-seq/clean_data/clean/clean_after/sam/raw_bam/peaks/tomtom_out_file

mkdir -p "$OUTPUT"

tomtom -oc "$OUTPUT/BFFS_1_tomtom_out" "$INPUT/BFFS_1_meme_out/meme.txt" "$DATA/JASPAR2022_CORE_plants_non-redundant_v2.meme"
tomtom -oc "$OUTPUT/BFFS_2_tomtom_out" "$INPUT/BFFS_2_meme_out/meme.txt" "$DATA/JASPAR2022_CORE_plants_non-redundant_v2.meme"
tomtom -oc "$OUTPUT/CHA1_1_tomtom_out" "$INPUT/CHA1_1_meme_out/meme.txt" "$DATA/JASPAR2022_CORE_plants_non-redundant_v2.meme"
tomtom -oc "$OUTPUT/CHA2_1_tomtom_out" "$INPUT/CHA2_1_meme_out/meme.txt" "$DATA/JASPAR2022_CORE_plants_non-redundant_v2.meme"

```