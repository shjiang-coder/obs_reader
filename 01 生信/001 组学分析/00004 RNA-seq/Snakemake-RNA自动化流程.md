
### 搭建环境
```
conda create -c conda-forge -c bioconda -n Snakemake_RNA snakemake=7.26.0
```

### 激活环境
```
conda activate Snakemake_RNA
```

### 工作目录
```
cd /public/home/shjiang/project/Snakemake_RNA-seq_Analysis
```

### 修改配置文件


### 运行程序
```
snakemake -np -s workflow/Snakefile -f Step6_8_pair_deseq2_DE_sig_annot
```



# 清理tmp缓存文件

```

```