#RNA
[[RNA-seq]]

## 数据准备
### 进入RNA-seq工作目录
```
cd /VOSNE/swzheng/
```

### 当前目录含有
```
raw_data    #原始数据目录
scritp      #脚本目录
clean_data  #质控数据目录
result      #输出结果目录
genome      #基因组目录
```

## 数据质控
### 进入原始数据目录
```
cd /VOSNE/swzheng/raw_data
```

### 修改脚本1.fastqc.sh路径
![[Pasted image 20250707211720.png]]


### 运行脚本1.fastqc.sh
```
bash /VOSNE/swzheng/scritp/1.fastqc.sh
```

### 输出html文件，鼠标右键打开
![[Pasted image 20250707211041.png]]

## 建立基因组索引
### 准备基因组文件和注释文件
```
hg19_genomic.fna
hg19.gtf
```

### 修改 脚本2.bowtie2_index.sh
![[Pasted image 20250707212651.png]]

### 运行脚本2.bowtie2_index.sh
```
bash /VOSNE/swzheng/scritp/1.fastqc.sh
```

## 比对基因组
### 修改脚本3.data_dusk.sh路径
![[Pasted image 20250707212941.png]]
#### 主要修改fastq储存文件路径、让循环脚本遍历每个文件

### 修改脚本4.map_genome.sh路径
![[Pasted image 20250707213037.png]]
#### 修改基因组储存路径、输出文件Bam路径、输出文件Genecounts路径、基因组注释文件路径

### 运行脚本3.data_dusk.sh开始比对
```
bash 3.data_dusk.sh
```

## 结果查询
### 中间比对结果文件Bam路径
```
/VOSNE/swzheng/result/bam
```
### 定量结果文件Genecounts路径
```
/VOSNE/swzheng/result/Genecounts
```