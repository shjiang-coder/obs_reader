
教程
[利用OrthoFinder做泛基因家族聚类分析_泛基因家族分析-CSDN博客](https://blog.csdn.net/qq_64400864/article/details/146987320)


# 1. 创建并激活conda环境  
```
conda create -n gene_family_pav -y  
conda activate gene_family_pav  
```
  
# 2. 安装核心软件  
## 基因家族聚类：OrthoFinder（自动安装依赖MAFFT/DIAMOND）  
```
conda install  orthofinder -y  
```
## 序列处理：seqkit（快速处理FASTA/Q）、gtftk（GTF文件分析）  
```
conda install  seqkit gtftk -y  
```
## 注释工具：gffread（GFF/GTF格式转换）  
```
conda install -c bioconda gffread -y  
```
## R及必需R包（ggplot2/ComplexHeatmap/clusterProfiler等）  
```
conda install  r-argparser r-ggplot2 r-tidyverse r-magrittr -y  
conda install  bioconductor-complexheatmap bioconductor-clusterprofiler -y  
conda install  bioconductor-enrichplot bioconductor-annotationforge -y
```


![[Pasted image 20251010084153.png]]

目录
```
gene_family_pav/  
├── data/                # 原始数据目录  
│   ├── protein/         # 蛋白序列（An1.fasta、C24.fasta、Ath.fasta等）  
│   ├── annotation/      # 注释文件（genes_longest.gtf、eggnog_annot.tsv）  
│   └── sample_list.txt  # 样本列表（可选，用于批量处理）  
├── result/              # 结果输出目录  
│   ├── orthofinder/     # OrthoFinder聚类结果  
│   ├── pav_table/       # PAV表格  
│   ├── visualization/   # 可视化结果（图片）  
│   └── enrichment/      # 富集分析结果  
└── script/
```