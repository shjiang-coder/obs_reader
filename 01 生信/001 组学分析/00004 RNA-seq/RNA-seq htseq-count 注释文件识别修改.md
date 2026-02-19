#RNA
[[RNA-seq]]


apply_htseq_count.sh

```
#!/bin/bash
# 输入文件
input_gff="input.gff3"
# 输出文件
output_gtf="output_for_htseq.gtf"

awk -F'\t' '
BEGIN {OFS="\t"}
# 只处理注释行（非注释行直接打印）
/^#/ {print; next}
{
    # 复制原始字段
    seqname=$1; source=$2; feature=$3; start=$4; end=$5; score=$6; strand=$7; frame=$8; attr=$9;

    # 解析ID和Parent
    id=""; parent="";
    if (match(attr, /ID=([^;]+)/, arr)) id=arr[1];
    if (match(attr, /Parent=([^;]+)/, arr)) parent=arr[1];

    # 构造htseq-count需要的attributes字段
    if (id != "" && parent != "") {
        attr_str = "gene_id \"" parent "\"; transcript_id \"" id "\";";
    } else {
        # 如果没有ID或Parent，保留原始属性
        attr_str = attr;
    }

    print seqname, source, feature, start, end, score, strand, frame, attr_str;
}
' "$input_gff" > "$output_gtf"

echo "转换完成，输出文件：$output_gtf"

```

修改输入文件、修改输出文件
