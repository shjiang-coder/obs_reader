
#功能注释
[[功能注释]]
[[ATAC-seq【上游分析】]]
# 调用HMMER数据库

```
module load HMMER
```

  
# 安装数据库包

```
wget ftp://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz
```

```
gunzip Pfam-A.hmm.gz
```
 
  

# 建立索引文件# 使用hmmpress预处理数据库（生成加速索引文件）

```
hmmpress Pfam-A.hmm
```


# 执行扫描

```
hmmsearch --tblout results.tbl Pfam-A.hmm proteins.fasta
```

  

# 执行扫描【加速版】

```
hmmsearch --cpu 8 --domtblout pfam_domains.tbl --noali -E 1e-5 Pfam-A.hmm proteins.fasta > hmmsearch.log
```

  

# 奇数  偶数列

```
paste - - < dusk.txt > genes_two_columns.txt
```

# pfam结果
![[Pasted image 20250706103657.png]]

# 提取第四列注释结果
```
awk '{print $4}' down_pfam_domains.tbl > down_gene_raw.txt
awk '{print $4}' up_pfam_domains.tbl > up_gene_raw.txt
```

# 统计词频

[[PlantTB【转录因子注释】]]

