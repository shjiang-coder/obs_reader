
# 

eggnog注释

|   |   |   |
|---|---|---|
|分类|分类ID|说明|
|真核生物|2759|Eukaryota|
|脊椎动物|7742|Vertebrata|
|硬骨鱼|7898|Osteichthyes|
|鱼类|8287|Fishes|
|哺乳动物|40674|Mammalia|
|鸟类|8782|Aves|
|细菌|2|Bacteria|
|古菌|2157|Archaea|


# 植物注释taxid
- 植物：33090 

- 拟南芥：3702

- 水稻：4530

- 玉米：4577

  

# KEGG名称

[https://rest.kegg.jp/list/pathway/ko](https://rest.kegg.jp/list/pathway/ko)

  

# 创建环境

```
conda create -n emapper -c conda-forge -c bioconda eggnog-mapper
```

  

#  加载emapper环境

```
conda activate emapper
```

  

#  检查软件版本

```
emapper.py -h
```

  

# 数据库链接

http://eggnog5.embl.de/download/emapperdb-5.0.2/

![](https://vipkshttps9.wiz.cn/editor/16749460-1c7e-11ee-a8b1-9f739cd33dab/3df17b0d-2453-4c97-8c9d-a1324f91c45e/resources/RgVztL_Y5QXK_EnXdIHEt1Eb4jWp2PG3QpLk0hD7PgY.png?token=W.1_CjjJkxZyFFReORlAKHPm65TvO7HoUM6wSsGuptH7LJ_olb4eHSIquybkZwSg4)

# 解压数据

```
gunzip eggnog_proteins.dmnd.gz

tar -zxvf eggnog.taxa.tar.gz

gunzip eggnog.db.gz

```
  

# 运行脚本

```
#!/bin/bash
# run_eggnog.sh

  

nohup emapper.py \
  -i upregulated_gene_ids.fa \
  --itype proteins \
  --cpu 24 \
  --data_dir /public/home/shjiang/emapperdb \
  --tax_scope 2759 \
  --pident 40 \
  --query_cover 20 \
  --subject_cover 20 \
  -o wox9_upregulated_gen_annotation \
  > wox9_upregulated_gen_annotation.log 2>&1 &
```


# 更换格式txt
```
mv only_fish_gen_annotation.emapper.annotations only_fish_gen_annotation.emapper.annotations.txt 
```

# 统计通路中基因

`ti_kegg.py`
```
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
KEGG富集分析结果统计脚本
"""

import pandas as pd
from collections import defaultdict
import argparse
import os

def parse_kegg_pathways(kegg_string):
    if kegg_string == '-' or pd.isna(kegg_string):
        return []
    pathways = kegg_string.strip('"').split(',')
    return [p.strip() for p in pathways if p.strip()]

def get_pathway_name(pathway_id):
    pathway_names = {
        'ko00062': 'Fatty acid biosynthesis',
        'ko01110': 'Biosynthesis of secondary metabolites',
        # ... (略，见完整代码)
    }
    return pathway_names.get(pathway_id, pathway_id)

def analyze_kegg_enrichment(input_file, output_file=None, min_genes=1):
    print(f"正在读取文件: {input_file}")
    try:
        df = pd.read_csv(input_file, sep='\t', encoding='utf-8')
    except UnicodeDecodeError:
        df = pd.read_csv(input_file, sep='\t', encoding='gbk')
    print(f"文件包含 {len(df)} 个基因")

    pathway_genes = defaultdict(list)
    pathway_descriptions = {}

    for _, row in df.iterrows():
        gene_id = row['query']
        kegg_pathways = parse_kegg_pathways(row['KEGG_Pathway'])
        for pathway in kegg_pathways:
            if pathway.startswith('ko'):
                pathway_genes[pathway].append(gene_id)
                if pathway not in pathway_descriptions:
                    pathway_descriptions[pathway] = get_pathway_name(pathway)

    results = []
    for pid, genes in pathway_genes.items():
        count = len(genes)
        if count >= min_genes:
            results.append({
                'Term': pathway_descriptions.get(pid, pid),
                'Database': 'KEGG PATHWAY',
                'ID': pid,
                'Input_number': count,
                'Genes': ';'.join(genes),
                'Gene_list': ', '.join(genes[:10]) + ('...' if len(genes) > 10 else '')
            })

    results.sort(key=lambda x: x['Input_number'], reverse=True)
    result_df = pd.DataFrame(results)

    # 打印结果略...

    if output_file:
        detailed_df = result_df[['Term', 'Database', 'ID', 'Input_number', 'Genes']]
        detailed_df.to_csv(output_file, sep='\t', index=False, encoding='utf-8')
        print(f"\n详细结果已保存到: {output_file}")

        simple_output = output_file.replace('.txt', '_simple.txt')
        simple_df = result_df[['Term', 'Database', 'ID', 'Input_number']].copy()
        simple_df['Background_number'] = 'NA'
        simple_df['P-Value'] = 'NA'
        simple_df = simple_df[['Term', 'Database', 'ID', 'Input_number', 'Background_number', 'P-Value']]
        simple_df.to_csv(simple_output, sep='\t', index=False, encoding='utf-8')
        print(f"简化结果已保存到: {simple_output}")

    return result_df

def generate_enrichment_report(result_df, output_dir):
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    html_file = os.path.join(output_dir, 'kegg_enrichment_report.html')
    # 生成HTML内容略...
    with open(html_file, 'w', encoding='utf-8') as f:
        f.write(html_content)
    print(f"HTML报告已生成: {html_file}")

def main():
    parser = argparse.ArgumentParser(description='KEGG富集分析结果统计')
    parser.add_argument('input_file', help='输入的注释文件路径')
    parser.add_argument('-o', '--output', help='输出文件路径')
    parser.add_argument('-m', '--min_genes', type=int, default=1, help='最小基因数量阈值')
    parser.add_argument('-r', '--report_dir', help='生成报告的目录')
    args = parser.parse_args()

    result_df = analyze_kegg_enrichment(args.input_file, args.output, args.min_genes)
    if args.report_dir:
        generate_enrichment_report(result_df, args.report_dir)

if __name__ == '__main__':
    input_file = "only_fish_gen_annotation.emapper.annotations.txt"
    output_file = "only_fish_kegg_enrichment_results.txt"
    if os.path.exists(input_file):
        result_df = analyze_kegg_enrichment(input_file, output_file, min_genes=1)
        generate_enrichment_report(result_df, "reports")
    else:
        print("请修改脚本中的input_file路径，或使用命令行参数运行")
        print("使用方法:")
        print("python kegg_analysis.py your_file.txt -o output.txt -r reports")

```


# 关联通路名称
`funciotn_guanlian.py`
![[kegg_function.txt]]

```
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
KEGG功能注释关联脚本
将kegg_function.txt和kegg_enrichment_results.txt进行关联
"""

import pandas as pd
import os
import argparse

def read_kegg_function_file(file_path):
    """
    读取KEGG功能文件
    """
    print(f"正在读取KEGG功能文件: {file_path}")
    
    try:
        # 尝试不同的分隔符和编码
        for sep in ['\t', ',', ' ']:
            for encoding in ['utf-8', 'gbk', 'latin-1']:
                try:
                    df = pd.read_csv(file_path, sep=sep, encoding=encoding, header=None)
                    if len(df.columns) >= 2:  # 至少需要两列
                        print(f"成功读取，使用分隔符: '{sep}', 编码: {encoding}")
                        print(f"文件包含 {len(df)} 行，{len(df.columns)} 列")
                        
                        # 设置列名
                        if len(df.columns) == 2:
                            df.columns = ['KEGG_ID', 'Function_Description']
                        else:
                            df.columns = ['KEGG_ID', 'Function_Description'] + [f'Col_{i}' for i in range(2, len(df.columns))]
                        
                        print(f"前5行数据:")
                        print(df.head())
                        return df
                except Exception:
                    continue
        
        # 如果都失败了，尝试手动解析
        print("尝试手动解析文件...")
        data = []
        with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
            for line_num, line in enumerate(f, 1):
                line = line.strip()
                if line:
                    # 尝试不同的分割方式
                    parts = None
                    for sep in ['\t', '  ', ' ']:
                        temp_parts = line.split(sep)
                        if len(temp_parts) >= 2:
                            parts = temp_parts
                            break
                    
                    if parts and len(parts) >= 2:
                        kegg_id = parts[0].strip()
                        function_desc = ' '.join(parts[1:]).strip()
                        data.append([kegg_id, function_desc])
        
        if data:
            df = pd.DataFrame(data, columns=['KEGG_ID', 'Function_Description'])
            print(f"手动解析成功，共 {len(df)} 行")
            print(f"前5行数据:")
            print(df.head())
            return df
        else:
            raise Exception("无法解析文件")
            
    except Exception as e:
        print(f"读取KEGG功能文件失败: {e}")
        return None

def read_enrichment_results_file(file_path):
    """
    读取富集分析结果文件
    """
    print(f"正在读取富集分析结果文件: {file_path}")
    
    try:
        # 尝试不同编码
        for encoding in ['utf-8', 'gbk', 'latin-1']:
            try:
                df = pd.read_csv(file_path, sep='\t', encoding=encoding)
                print(f"成功读取，使用编码: {encoding}")
                print(f"文件包含 {len(df)} 行，{len(df.columns)} 列")
                print(f"列名: {list(df.columns)}")
                print(f"前5行数据:")
                print(df.head())
                return df
            except Exception:
                continue
        
        raise Exception("所有编码都失败")
        
    except Exception as e:
        print(f"读取富集分析结果文件失败: {e}")
        return None

def merge_kegg_files(kegg_function_file, enrichment_results_file, output_file):
    """
    合并KEGG功能文件和富集分析结果文件
    """
    
    # 读取两个文件
    kegg_func_df = read_kegg_function_file(kegg_function_file)
    enrichment_df = read_enrichment_results_file(enrichment_results_file)
    
    if kegg_func_df is None or enrichment_df is None:
        print("文件读取失败，无法进行合并")
        return None
    
    print("\n" + "="*80)
    print("开始进行文件关联...")
    
    # 检查关键列是否存在
    if 'KEGG_ID' not in kegg_func_df.columns:
        print("KEGG功能文件中未找到KEGG_ID列")
        return None
    
    # 检查富集结果文件的第三列（ID列）
    if len(enrichment_df.columns) < 3:
        print("富集分析结果文件列数不足3列")
        return None
    
    # 获取第三列的列名
    id_column = enrichment_df.columns[2]  # 第三列（索引为2）
    print(f"使用富集结果文件的第三列进行关联: {id_column}")
    
    # 清理数据，去除空值和重复值
    kegg_func_df = kegg_func_df.dropna(subset=['KEGG_ID'])
    kegg_func_df['KEGG_ID'] = kegg_func_df['KEGG_ID'].astype(str).str.strip()
    
    enrichment_df = enrichment_df.dropna(subset=[id_column])
    enrichment_df[id_column] = enrichment_df[id_column].astype(str).str.strip()
    
    print(f"KEGG功能文件去重前: {len(kegg_func_df)} 行")
    print(f"富集结果文件去重前: {len(enrichment_df)} 行")
    
    # 去除重复的KEGG ID
    kegg_func_df = kegg_func_df.drop_duplicates(subset=['KEGG_ID'])
    enrichment_df = enrichment_df.drop_duplicates(subset=[id_column])
    
    print(f"KEGG功能文件去重后: {len(kegg_func_df)} 行")
    print(f"富集结果文件去重后: {len(enrichment_df)} 行")
    
    # 显示一些样本数据用于检查
    print(f"\nKEGG功能文件样本ID: {list(kegg_func_df['KEGG_ID'].head())}")
    print(f"富集结果文件样本ID: {list(enrichment_df[id_column].head())}")
    
    # 进行左连接（以富集结果为主）
    merged_df = pd.merge(
        enrichment_df, 
        kegg_func_df, 
        left_on=id_column, 
        right_on='KEGG_ID', 
        how='left'
    )
    
    print(f"\n关联结果:")
    print(f"关联后总行数: {len(merged_df)}")
    print(f"成功关联的行数: {len(merged_df.dropna(subset=['Function_Description']))}")
    print(f"未关联的行数: {len(merged_df[merged_df['Function_Description'].isna()])}")
    
    # 重新排列列的顺序，将功能描述放在合适的位置
    columns = list(merged_df.columns)
    if 'Function_Description' in columns:
        # 移除Function_Description和重复的KEGG_ID列
        columns.remove('Function_Description')
        if 'KEGG_ID' in columns:
            columns.remove('KEGG_ID')
        
        # 在ID列后面插入功能描述
        id_index = columns.index(id_column)
        columns.insert(id_index + 1, 'Function_Description')
        
        merged_df = merged_df[columns]
    
    # 填充未关联的功能描述
    merged_df['Function_Description'] = merged_df['Function_Description'].fillna('No function annotation available')
    
    # 保存结果
    try:
        merged_df.to_csv(output_file, sep='\t', index=False, encoding='utf-8')
        print(f"\n关联结果已保存到: {output_file}")
        
        # 显示结果预览
        print(f"\n结果文件预览:")
        print(merged_df.head(10))
        
        # 生成统计报告
        stats_file = output_file.replace('.txt', '_stats.txt').replace('.tsv', '_stats.txt')
        with open(stats_file, 'w', encoding='utf-8') as f:
            f.write("KEGG功能注释关联统计报告\n")
            f.write("=" * 50 + "\n\n")
            f.write(f"输入文件1: {kegg_function_file}\n")
            f.write(f"输入文件2: {enrichment_results_file}\n")
            f.write(f"输出文件: {output_file}\n\n")
            f.write(f"KEGG功能文件记录数: {len(kegg_func_df)}\n")
            f.write(f"富集结果文件记录数: {len(enrichment_df)}\n")
            f.write(f"关联后总记录数: {len(merged_df)}\n")
            f.write(f"成功关联记录数: {len(merged_df.dropna(subset=['Function_Description']))}\n")
            f.write(f"未关联记录数: {len(merged_df[merged_df['Function_Description'].isna()])}\n")
            f.write(f"关联成功率: {len(merged_df.dropna(subset=['Function_Description'])) / len(merged_df) * 100:.2f}%\n\n")
            
            # 未关联的ID列表
            unmatched = merged_df[merged_df['Function_Description'] == 'No function annotation available'][id_column].tolist()
            if unmatched:
                f.write("未关联的KEGG ID:\n")
                for kegg_id in unmatched:
                    f.write(f"  {kegg_id}\n")
        
        print(f"统计报告已保存到: {stats_file}")
        
        return merged_df
        
    except Exception as e:
        print(f"保存文件失败: {e}")
        return None

def main():
    parser = argparse.ArgumentParser(description='KEGG功能注释关联脚本')
    parser.add_argument('kegg_function_file', help='KEGG功能文件路径 (kegg_function.txt)')
    parser.add_argument('enrichment_results_file', help='富集分析结果文件路径 (kegg_enrichment_results.txt)')
    parser.add_argument('-o', '--output', default='kegg_merged_results.txt', help='输出文件路径')
    
    args = parser.parse_args()
    
    # 检查输入文件是否存在
    if not os.path.exists(args.kegg_function_file):
        print(f"错误: KEGG功能文件不存在: {args.kegg_function_file}")
        return
    
    if not os.path.exists(args.enrichment_results_file):
        print(f"错误: 富集分析结果文件不存在: {args.enrichment_results_file}")
        return
    
    # 执行合并
    result = merge_kegg_files(args.kegg_function_file, args.enrichment_results_file, args.output)
    
    if result is not None:
        print("\n文件关联完成！")
    else:
        print("\n文件关联失败！")

if __name__ == '__main__':
    # 如果直接运行脚本，使用默认文件名
    kegg_function_file = "kegg_function.txt"
    enrichment_results_file = "only_fish_kegg_enrichment_results.txt"
    output_file = "fish_kegg_merged_results.txt"
    
    # 检查文件是否存在
    if os.path.exists(kegg_function_file) and os.path.exists(enrichment_results_file):
        print("使用默认文件名进行关联...")
        result = merge_kegg_files(kegg_function_file, enrichment_results_file, output_file)
        if result is not None:
            print("\n文件关联完成！")
        else:
            print("\n文件关联失败！")
    else:
        print("默认文件不存在，请使用命令行参数运行:")
        print("python merge_kegg.py kegg_function.txt kegg_enrichment_results.txt -o output.txt")
        print("\n或者确保以下文件存在于当前目录:")
        print("- kegg_function.txt")
        print("- kegg_enrichment_results.txt")

```

# 可视化KEGG脚本

`emmpear_KEGG_zhuzhuang`

![[Pasted image 20251216151813.png]]


```
# 加载必要的包
library(ggplot2)
library(dplyr)
library(tidyr)
library(forcats)

# 直接在脚本中创建数据
kegg_data <- data.frame(
  Term = c("ko04740", "ko04080", "ko04024", "ko04015", "ko04540", "ko04728", 
           "ko05012", "ko05030", "ko05034", "ko04022", "ko04072", "ko04151", 
           "ko04261", "ko04371", "ko04611", "ko04725", "ko04921", "ko05145", 
           "ko05167", "ko04726", "ko04742"),
  
  Database = rep("KEGG PATHWAY", 21),
  
  ID = c("ko04740", "ko04080", "ko04024", "ko04015", "ko04540", "ko04728", 
         "ko05012", "ko05030", "ko05034", "ko04022", "ko04072", "ko04151", 
         "ko04261", "ko04371", "ko04611", "ko04725", "ko04921", "ko05145", 
         "ko05167", "ko04726", "ko04742"),
  
  Function_Description = c(
    "Olfactory transduction",
    "Neuroactive ligand-receptor interaction", 
    "cAMP signaling pathway",
    "Rap1 signaling pathway",
    "Gap junction",
    "Dopaminergic synapse",
    "Parkinson disease",
    "Cocaine addiction", 
    "Alcoholism",
    "cGMP-PKG signaling pathway",
    "Phospholipase D signaling pathway",
    "PI3K-Akt signaling pathway",
    "Adrenergic signaling in cardiomyocytes",
    "Apelin signaling pathway",
    "Platelet activation",
    "Cholinergic synapse",
    "Oxytocin signaling pathway",
    "Toxoplasmosis",
    "Kaposi sarcoma-associated herpesvirus infection",
    "Serotonergic synapse",
    "Taste transduction"
  ),
  
  Input_number = c(620, 74, 13, 12, 12, 12, 12, 12, 12, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
  
  Input = c(
    "DarOR116-1|DarOR116-2|DarOR117-1|DarOR118-1|DarOR118-2|Ca_OR4|Ca_OR5|Ca_OR6",
    "Ca_OR1|Ca_OR2|Ca_OR3|Ca_OR20|Ca_OR41|Cc_OR4|Cc_OR7|Hm_OR6",
    "Ca_OR43|Ca_OR113|Cc_OR76|Cc_OR103|Cyc_OR76|Ci_OR30|Ma_OR25",
    "Ca_OR43|Ca_OR113|Cc_OR76|Cc_OR103|Cyc_OR76|Ci_OR30",
    "Ca_OR43|Ca_OR113|Cc_OR76|Cc_OR103|Cyc_OR76|Ci_OR30",
    "Ca_OR43|Ca_OR113|Cc_OR76|Cc_OR103|Cyc_OR76|Ci_OR30",
    "Ca_OR43|Ca_OR113|Cc_OR76|Cc_OR103|Cyc_OR76|Ci_OR30",
    "Ca_OR43|Ca_OR113|Cc_OR76|Cc_OR103|Cyc_OR76|Ci_OR30",
    "Ca_OR43|Ca_OR113|Cc_OR76|Cc_OR103|Cyc_OR76|Ci_OR30",
    "Hn_OR7",
    "Hn_OR7",
    "Hn_OR7",
    "Hn_OR7",
    "Hn_OR7",
    "Hn_OR7",
    "Hn_OR7",
    "Hn_OR7",
    "Hn_OR7",
    "Hn_OR7",
    "Ol_OR2",
    "Ol_OR2"
  ),
  
  stringsAsFactors = FALSE
)

# 添加计算列
kegg_data <- kegg_data %>%
  mutate(
    # 假设背景基因数，实际应用中需要根据真实数据调整
    Background_number = case_when(
      Input_number >= 100 ~ 2000,
      Input_number >= 50 ~ 1000,
      Input_number >= 10 ~ 500,
      TRUE ~ 100
    ),
    
    # 计算富集因子
    Rich_Factor = Input_number / Background_number,
    
    # 模拟p值（实际应用中应使用真实的统计检验结果）
    pvalue = case_when(
      Input_number >= 100 ~ 1e-50,
      Input_number >= 50 ~ 1e-20,
      Input_number >= 10 ~ 1e-5,
      TRUE ~ 0.01
    ),
    
    # 计算-log10(p-value)
    log10_pvalue = -log10(pvalue)
  )

# 选择前10个最显著的通路进行可视化
kegg_data_top <- kegg_data %>%
  arrange(desc(log10_pvalue)) %>%
  head(20)

# 创建详细的基因信息数据框
gene_detail <- kegg_data_top %>%
  select(Term, Function_Description, Input, Rich_Factor, log10_pvalue, Input_number, Background_number) %>%
  mutate(
    # 分割基因并创建长格式数据
    genes_list = strsplit(Input, "\\|")
  ) %>%
  unnest(genes_list) %>%
  rename(Gene_ID = genes_list) %>%
  mutate(
    # 提取基因短名称
    Gene_Short = sapply(Gene_ID, function(x) {
      parts <- unlist(strsplit(x, "_"))
      if(length(parts) >= 2) {
        return(parts[2])
      } else {
        return(x)
      }
    })
  )

# 为每个通路创建基因标签
pathway_genes <- gene_detail %>%
  group_by(Function_Description) %>%
  summarise(
    Gene_Labels = paste(head(Gene_Short, 5), collapse = ", "), # 只显示前5个基因
    .groups = 'drop'
  )

# 将基因标签合并回主数据框
kegg_data_plot <- kegg_data_top %>%
  left_join(pathway_genes, by = "Function_Description")

# 创建带基因详情的图
p2 <- ggplot(kegg_data_plot,
             aes(x = Rich_Factor,
                 y = fct_reorder(Function_Description, Rich_Factor),
                 fill = log10_pvalue)) +
  geom_col(width = 0.7, alpha = 0.8) +
  
  # 在柱子右侧添加基因信息
  geom_text(aes(label = Gene_Labels),
            hjust = -0.05,
            size = 2.5,
            color = "darkblue",
            fontface = "italic") +
  
  # 添加数值标签
  geom_text(aes(label = paste0("(", Input_number, "/", Background_number, ")")),
            hjust = -0.05,
            vjust = -1.2,
            size = 3,
            color = "black") +
  
  scale_fill_gradient(low = "lightblue", high = "darkred",
                      name = "-log10(p-value)") +
  
  labs(
    title = "KEGG Pathway Enrichment Analysis",
    x = "Rich Factor (Input/Background)",
    y = ""
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    axis.text.y = element_text(size = 10),
    legend.position = c(0.85, 0.25),
    plot.margin = margin(1, 6, 1, 1, "cm")  # 增加右边距以容纳基因标签
  ) +
  
  scale_x_continuous(expand = expansion(mult = c(0, 0.4)))  # 增加右侧空间

# 显示图形
print(p2)

# 创建另一个版本：气泡图
p3 <- ggplot(kegg_data_top,
             aes(x = Rich_Factor,
                 y = fct_reorder(Function_Description, Rich_Factor),
                 size = Input_number,
                 color = log10_pvalue)) +
  geom_point(alpha = 0.8) +
  
  scale_size_continuous(name = "Gene Count",
                        range = c(3, 15)) +
  
  scale_color_gradient(low = "lightblue", high = "darkred",
                       name = "-log10(p-value)") +
  
  labs(
    title = "KEGG Pathway Enrichment Analysis (Bubble Plot)",
    subtitle = "Bubble size represents gene count",
    x = "Rich Factor (Input/Background)",
    y = ""
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    axis.text.y = element_text(size = 10),
    legend.position = "right"
  )

print(p3)

# 打印数据摘要
cat("数据摘要:\n")
cat("总通路数:", nrow(kegg_data), "\n")
cat("总基因数:", sum(kegg_data$Input_number), "\n")
cat("富集因子范围:", round(min(kegg_data$Rich_Factor), 4), "-", round(max(kegg_data$Rich_Factor), 4), "\n")

# 显示前几行数据
print("前5行数据:")
print(head(kegg_data_top, 5))

```


# KEGG P值计算
一般筛选转录因子下游靶基因需要关注什么通路

![[Pasted image 20251216155115.png]]