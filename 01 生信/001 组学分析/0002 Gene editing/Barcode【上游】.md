#Geneediting 
[[Geneediting]]

![[Barcode_run.html]]

# 流程图
![[Pasted image 20250709224435.png]]
# 数据备份
## 数据链接
```
通过网盘分享的文件：基因编辑课程
链接: https://pan.baidu.com/s/1Aaw3Dbh9z1nT0Road7OJxQ?pwd=u9bd 提取码: u9bd 
--来自百度网盘超级会员v6的分享
```

## 创建Raw_data
```
mkdir raw_data
```

# 检测txt文本格式
## 检查文本文件空格
```
zmx_description.txt
zmx_primer.txt
```


## Windows格式转化Linux格式
 
```
dos2unix  
```

# 登录节点运行snakemake
## 编辑config文件

```
/home/shjiang/biosoft/Snakemake_CRISPR_Barcode_HiTom_Analysis/config
```

## 启动环境
```
conda activate snakemake
```

## 模拟检查配置
```
snakemake --use-conda -n
```

## 进交互
```
bsub -q interactive -Is bash
```

## 启动环境
```
conda activate snakemake
```

# LSF提交作业
## 命令行
```
snakemake --use-conda --cores 10
```

## （集群）提交Barcode作业，创建barcode.lsf
```
vi barcode.lsf
```

## 脚本
```bash
#BSUB -J Barcode                                                              
#BSUB -n 5
#BSUB -R span[hosts=1]
#BSUB -o %J.out
#BSUB -e %J.err
#BSUB -q normal
snakemake --use-conda --cluster qsub --jobs 100

```


# 结果整合结果至网页报告

整合结果至网页报告
```
snakemake --report report.html
```

---
# 日常报错
## conda环境通道设置
snakemake --cleanup-metadata results/Barcode_37_827_Barcode_pair_Results/Cas9/CRISPResso_on_41

  
```
conda config --set channel_priority strict
```

## conda安装问题


```
conda update -n base -c defaults conda
```

## flash安装问题


```
conda install -c conda-forge flash
```

## seqkit安装问题

```
conda install seqkit -c bioconda
```
  
![[Pasted image 20250710192841.png]]

