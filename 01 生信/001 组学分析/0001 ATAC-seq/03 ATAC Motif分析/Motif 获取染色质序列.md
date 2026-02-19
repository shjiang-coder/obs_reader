
#ATAC
[[ATAC-seq【上游分析】]]
# 调用软件
```
conda activate tobias_env
```

# 运行

```
gtf=/public/home/shjiang/project/wox9/ATAC-seq/genome/Ref.fa

  

bedtools getfasta -fi $gtf -bed BFFS_1_results/BFFS_1_peaks.narrowPeak -fo BFFS-1.peak.fa

  

bedtools getfasta -fi $gtf -bed BFFS_2_results/BFFS_2_peaks.narrowPeak -fo BFFS_2.peak.fa

  

bedtools getfasta -fi $gtf -bed CHA1_1_results/CHA1_1_peaks.narrowPeak -fo CHA1_1.peak.fa

  

bedtools getfasta -fi $gtf -bed CHA1_2_results/CHA1_2_peaks.narrowPeak -fo CHA1_2.peak.fa
```