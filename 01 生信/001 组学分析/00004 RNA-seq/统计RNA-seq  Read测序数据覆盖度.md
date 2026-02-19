
# 分布统计信息


# 注释文件bed


# python绘制
```python
import pysam
import pandas as pd
import matplotlib.pyplot as plt
from collections import defaultdict
import pybedtools

def analyze_read_distribution(bam_file, gtf_file, output_file="read_distribution.csv"):
    """
    使用pysam和pybedtools分析RNA-seq reads在基因组区域的分布
    """
    # 读取GTF文件创建区域数据库
    print("读取注释文件...")
    gtf = pybedtools.BedTool(gtf_file)
    
    # 定义区域类型
    regions = defaultdict(int)
    total_reads = 0
    
    # 读取BAM文件
    print("分析BAM文件...")
    bam = pysam.AlignmentFile(bam_file, "rb")
    
    for read in bam.fetch():
        if read.is_unmapped:
            continue
            
        total_reads += 1
        read_chrom = bam.get_reference_name(read.reference_id)
        read_start = read.reference_start
        read_end = read.reference_end
        
        # 创建read的BED区间
        read_bed = pybedtools.BedTool(f"{read_chrom}\t{read_start}\t{read_end}", from_string=True)
        
        # 与注释文件交集
        intersections = read_bed.intersect(gtf, wa=True, wb=True)
        
        region_found = False
        for intersection in intersections:
            annotation = intersection.fields[6]  # 特征类型列
            if annotation in ['exon', 'CDS', 'UTR', 'start_codon', 'stop_codon']:
                regions['Exon'] += 1
                region_found = True
                break
            elif annotation == 'gene':
                # 检查是否在内含子
                gene_start = int(intersection.fields[7])
                gene_end = int(intersection.fields[8])
                if read_start < gene_start or read_end > gene_end:
                    regions['Promoter/Terminator'] += 1
                else:
                    regions['Intron'] += 1
                region_found = True
                break
        
        if not region_found:
            regions['Intergenic'] += 1
    
    bam.close()
    
    # 计算百分比
    distribution = []
    for region, count in regions.items():
        percentage = (count / total_reads) * 100
        distribution.append({
            'Feature': region,
            'Reads': count,
            'Percentage': round(percentage, 1)
        })
    
    # 创建DataFrame
    df = pd.DataFrame(distribution)
    df = df.sort_values('Reads', ascending=False)
    
    # 保存结果
    df.to_csv(output_file, index=False)
    
    print(f"分析完成！总reads数: {total_reads:,}")
    print("\n区域分布统计:")
    print(df.to_string(index=False))
    
    return df

def plot_distribution(df, title="RNA-seq Reads区域分布"):
    """绘制分布图"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))
    
    # 扇形图
    ax1.pie(df['Percentage'], labels=df['Feature'], autopct='%1.1f%%', startangle=90)
    ax1.set_title('百分比分布')
    
    # 条形图
    ax2.bar(df['Feature'], df['Reads'])
    ax2.set_title('Reads数量分布')
    ax2.set_ylabel('Reads数量')
    plt.xticks(rotation=45)
    
    plt.tight_layout()
    plt.savefig('read_distribution_plot.png', dpi=300, bbox_inches='tight')
    plt.show()

# 使用示例
if __name__ == "__main__":
    # 替换为您的文件路径
    bam_file = "your_alignment.bam"
    gtf_file = "annotation.gtf"
    
    # 分析分布
    df = analyze_read_distribution(bam_file, gtf_file)
    
    # 绘制图表
    plot_distribution(df)
```