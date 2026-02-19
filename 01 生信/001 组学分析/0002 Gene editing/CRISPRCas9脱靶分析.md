#Geneediting
[[Geneediting]]




#### 脱靶集群路径
```
/public/home/shjiang/project/offtarget
```
# 脱靶原因

   由于CRISPR/Cas9编辑系统的脱靶常表现为在错配位点引入小片段的插入、缺失或碱基替换，即SNP位点与indel。因此使用SNP分析软件，分析编辑菌株相较于出发菌株的全基因组SNP与indel，并与潜在脱靶位点进行比较，即可初步检测编辑菌株在潜在脱靶位点是否发生脱靶。

# 潜在脱靶位点预测

 使用Cas-OFFinder（[http://www.rgenome.net/cas-offinder/](https://links.jianshu.com/go?to=http%3A%2F%2Fwww.rgenome.net%2Fcas-offinder%2F)）在线预测网站，选定PAM type 为SpCas9 from_Streptococcus pyogenes_:5'-NGG-3'，在Query Sequences 中 填入20 bp 靶位点序列，Mismatch Number设置为5、DNA Bulge Size和RNA Bulge Size均设为0 （也可根据需要放宽阈值，将Mismatch Number、DNA Bulge Size和RNA Bulge Size数值调高），Target Genome、Organism Type选定为others、选择Genomes 为_Escherichia coli_ K-12 MG1655，点击submit。也可下载本地版Cas-OFFinder 进行分析。

# 全基因组SNP分析

Snippy 软件可用来查找单倍体参考基因组和 NGS 序列读数之间的SNP 和插入/缺失 （indel），一行命令行即可搞定

```
 snippy --reference  出发菌株.fasta --ctgs  编辑株.fasta   --cpus 10   --outdir  SNPS


--reference      fasta 格式的参考基因组

--ctgs               fasta 格式的编辑株基因组

--cpus              运算使用的cpu 数目

--outdir           运算结果输出文件夹名称

  
  
作者：酷酷的妹子  
链接：https://www.jianshu.com/p/eb6370472ffc  
来源：简书  
著作权归作者所有。商业转载请联系作者获得授权，非商业转载请注明出处。
```


# 结果分析
 将2 中分析出的每一个潜在脱靶位点与3 中snp 为位点比对, 若snp位点处于潜在脱靶位点位置序号±20bp 的范围，进一步进行序列比对，查看是否脱靶。若snp位点处于潜在脱靶位点位置序号±20bp 的范围之外，则可初步判定该位点未发生脱靶。

---
# 操作步骤
### 预测脱靶位点
WOX1——Target1
![[Pasted image 20250703195312.png]]
WOX1——Target2
![[Pasted image 20250703212212.png]]

### 预测靶点前500bp后500bp

```
Ghir_A07	29261022	29261996	-
Ghir_A12	104279480	104280506	+
Ghir_A13	84432615	84433589	-
Ghir_D06	55680317	55681343	+
Ghir_D12	59331853	59332879	+
```
[[脱靶位点1000bp提取]]


### 设计引物
根据1000bp片段设计上下游引物
![[Pasted image 20250703222336.png]]

### 扩增PCR  Sanger测序
（引物图）


### 脱靶位点IGV可视化
![[Pasted image 20250703201508.png]]



---
# 脱靶分析
## 脱靶位点分析
![[2b3d536d8b12138544014023d6e5b2a0.png]]

## 脱靶情况评估
![[97ea6a6fe7457457c8756056cd06b482.png]]

## 脱靶效率检测
![[ddc166c88dd7afc4a49649252974dd66.png]]

