
ATAC-seq 数据分析按照已发表的方法进行，并进行了一些修改 86。简而言之，使用 fastp (v0.23.1) 87 修剪和检查的读数被映射到参考基因组 (Jin668、YZ1 和 TM-1), 使用 Bowtie2 (v2.5.2), 参数为 “—— 局部 - k 20——very-sensitive-X 2000——no-mixed——no-discordant”。来自线粒体和叶绿体 DNA 的映射读数被手动排除。使用 Samblaster (v0.1.26) 88 和 removeDups 参数来删除 PCR 重复序列，并保持高映射质量的映射读数。峰值调用使用 MACS2 (v2.2.7.1) 89 进行，参数为 “——nomodel——keep-up all-B——SPMR——call-summits-shift-100——extsize 200——nolambda”。

为了确保稳健的数据质量，计算了 ENCODE 推荐的指标。标签评分的信号部分，反映了与已确定的可访问区域对齐的读数百分比，是通过对 2000 万个读数进行子采样来计算的。通过不可复制发现率 (IDR) 90 计算了峰值读数的百分比和生物重复的相关性。此外，使用 deeptools 中的 “PlotProfile” 和 “PlotHeatmap” 函数来评估样本质量和相关基因组区域。使用 deeptools59 中的 “multiBamSummary” 函数来计算基因组区域的读数覆盖率，然后使用 R 中的 DESeq2 (参考文献 82) 进行主成分分析图。

MACS2 (v2.2.7.1) 调用的峰和 DiffBind (v2.14.0) 鉴定的差异峰 (| log2 (倍数变化)| ≥ 1 和错误发现率 <0.05) 通过 HOMER (v4.11.1) 91 中的 “annotatePeaks.pl” 脚本进行注释。同样，使用 monaLisa92 扫描差异峰区域以检测基序富集，monaLisa92 调用了 HOMER (v4.11.1) 191 提供的 “findMotifsGenome.pl” 函数，该函数使用自定义非冗余基序数据集，如下所述。值得注意的是，由于 JASPAR2022 (参考文献 93) 或 HOMER 数据库中缺乏一些 SE 相关的 TF 基序，如 WOX、BBM、LEC1、ERF59、ERF107 和 PLT5, 我们从植物转录因子数据库 (PlantTFDB;v5.0) 收集了所有可用的 SE 相关基序，并使用 TFBStools94 将其转换为 Homer 格式。然后与 JASPAR202292 和 HOMER 数据库提供的基序合并并并去除冗余。此外，monaLisa92 中的 “plotMotifHeatmaps” 函数也用于以热图的形式绘制基序富集。

T2T-Jin668 和 YZ1 的基因组组装和注释数据可在 NCBI (PRJNA874817 和 PRJNA960814) 和 T2TCottonHub (http://jinlab.hzau.edu.cn/T2TCottonHub / 或 http://cotton.hzau.edu.cn/ T2TCottonHub/) 中获得。用于从头进行 Jin668 和 YZ1 全基因组组装的原始测序数据可在 NCBI 中分别在 BioProjects PRJNA874817 和 PRJna960814 下获得。Jin668 和 YZ1 的 RNA-seq 可在 NCBI 中分别在 BioPro Projects PRJNA874819 和 PRJNA960820 下获得。Jin668 的 ATAC-seq 数据可在 NCBI 中在 BioProjects PRJNA960832 下获得。在 SE 期间 TM-1 的 ATAC-seq 和 RNA-seq 数据可在 NCBI 中分别在 BiOProjects PRJNA960828 和 PRJNA960825 下获得。在 SE 期间 YZ1 的 ATAC-seq 和 RNA-seg 数据可在 NCBI 中分别在 BiosProjects PRJNA1059614 和 PRJNA1059613 下获得。在 SE 期间 ZB1092 的 ATAC-seq 和 RNA-seq 资料可在 NCBI 中分别在 BioProprojects PRJNA1059611 和 PRJNA1059609 下获得。Jin668 和 YZI 的 ChIP-seq 数据分别上传到 BioProjects PRJNA1079680 和 PRJNA1079682。本研究中使用的 Jin668 和 YZ1 种子可以根据需要从相应作者处获得。本研究中使用的 TM-1 (v3.1) 的参考基因组组装和注释文件可以从 https://phytozome-next.jgi.doe.gov/ 下载，也可以从 T2TCottonHub 访问。此外，所有可用的 SE 相关基序都可以从植物转录因子数据库 (v5.0;https://planttfdb.gao-lab.org/) 获得。补充方法和方法中概述了关于数据可访问性的更多详细信息。本文提供了源数据。



# snamke 脚本
```
###################################################################################################################################
# ----- 1. Trimming and Quality control ----- #
###################################################################################################################################
rule ATAC_1_cp_fastq_pe:
    input:
        get_lanes
    output:
        fastq1=temp("results/{prefix}/temp_fastq/{sample}-{lane}.1.fastq.gz"),
        fastq2=temp("results/{prefix}/temp_fastq/{sample}-{lane}.2.fastq.gz")
    shell:
        """
        ln -s {input[0]} {output.fastq1}
        ln -s {input[1]} {output.fastq2}
        """

rule ATAC_2_mergeFastq_pe:
    input:
        fw = lambda w: expand("results/{prefix}/temp_fastq/{lane.sample}-{lane.lane}.1.fastq.gz", prefix = config["prefix"], lane=units.loc[w.sample].itertuples()),
        rv = lambda w: expand("results/{prefix}/temp_fastq/{lane.sample}-{lane.lane}.2.fastq.gz", prefix = config["prefix"], lane=units.loc[w.sample].itertuples())
    output:
        fastq1 = temp("results/{prefix}/temp_fastq/{sample}.1.fastq.gz"),
        fastq2 = temp("results/{prefix}/temp_fastq/{sample}.2.fastq.gz")
    shell:
        """
        cat {input.fw} > {output.fastq1}
        cat {input.rv} > {output.fastq2}
        """

rule ATAC_3_fastp_pe_trimming:
    input:
        fw = "results/{prefix}/temp_fastq/{sample}.1.fastq.gz",
        rv = "results/{prefix}/temp_fastq/{sample}.2.fastq.gz"
    output:
        fastq1 = "results/{prefix}/Step1_fastq_trimmed/{sample}.1.fastq.gz",
        fastq2 = "results/{prefix}/Step1_fastq_trimmed/{sample}.2.fastq.gz",
        json = "results/{prefix}/Step1_fastq_trimmed/{sample}.json",
        html = "results/{prefix}/Step1_fastq_trimmed/{sample}.html"
    threads:
        10
    conda:
        "../envs/ATAC_seq.yaml"
    params:
        workdir = config["workdir"],
        fastp_params = config["params"]["fastp"]["pe"],
        outdir = lambda w, output: os.path.dirname(output[0])
    shell:
        """
        fastp -i {input.fw} \
            -I {input.rv} \
            -o {output.fastq1} \
            -O {output.fastq2} \
            -w {threads} \
            {params.fastp_params} \
            -j {output.json} -h {output.html}
        """

###################################################################################################################################
# ----- 2. Aligning with BOWTIE2 and processing with SAMTOOLS ----- #
###################################################################################################################################
rule ATAC_4_bowtie2_index:
    input:
        genome = config["DATA"]["genome_fasta"],
        genome_gtf = config["DATA"]["genome_gtf"]
    output:
        indexes = "results/{}/Input_Genome_Data/{}.fasta".format(config["prefix"], config["DATA"]["genome_name"]),
        autosome_name_file = "results/{}/Input_Genome_Data/{}_autosome_name.txt".format(config["prefix"], config["DATA"]["genome_name"]),
        genome_gtf = "results/{}/Input_Genome_Data/{}.gz".format(config["prefix"], os.path.basename(config["DATA"]["genome_gtf"])),
        genome_size = "results/{}/Input_Genome_Data/{}.size".format(config["prefix"], config["DATA"]["genome_name"]),
        genome_size2 = "results/{}/Input_Genome_Data/{}_chr.size".format(config["prefix"], config["DATA"]["genome_name"])
    params:
        bowtie2 = config["software"]["bowtie2"],
        autosome_name = config["DATA"]["chromosome"],
        genome_gtf_name = lambda w, input: os.path.basename(input["genome_gtf"]),
        outdir = lambda w, output: os.path.dirname(output[0])
    threads: 2
    shell:
        '''
        {params.bowtie2}
        cp {input.genome} {output.indexes}
        bowtie2-build {output.indexes} {output.indexes}
        echo {params.autosome_name} | sed "s/ /\\n/g" > {output.autosome_name_file}
        ## 
        cp {input.genome_gtf} {params.outdir}
        gzip {params.outdir}/{params.genome_gtf_name}
        ## genome size
        bioawk -c fastx '{{ print $name, length($seq) }}' < {input.genome} | sort -k1,1V > {output.genome_size}
        bioawk -c fastx '{{ print $name, "1", length($seq) }}' < {input.genome} | sort -k1,1V | grep -i -v "scaffold" | sed '1i chr\\tstart\\tend' > {output.genome_size2}
        '''

rule ATAC_5_bowtie2_align_remove:
    input:
        fastq1 = "results/{prefix}/Step1_fastq_trimmed/{sample}.1.fastq.gz",
        fastq2 = "results/{prefix}/Step1_fastq_trimmed/{sample}.2.fastq.gz",
        indexes = "results/{}/Input_Genome_Data/{}.fasta".format(config["prefix"], config["DATA"]["genome_name"])
    output:
        sortbam   = temp("results/{prefix}/Step2_bowtie2_align/{sample}.sorted.bam"),
        sortbamindex   = temp("results/{prefix}/Step2_bowtie2_align/{sample}.sorted.bam.bai"),
        markedbam = temp("results/{prefix}/Step2_bowtie2_align/{sample}.marked.bam"),
        markedbamindex = temp("results/{prefix}/Step2_bowtie2_align/{sample}.marked.bai"),
        bam   = "results/{prefix}/Step2_bowtie2_align/{sample}.bam",
        index = "results/{prefix}/Step2_bowtie2_align/{sample}.bam.bai"
    threads:
        10
    params:
        bowtie2SF = config["software"]["bowtie2"],
        samblasterSF = config["software"]["samblaster"],
        bowtie2_global = config["params"]["bowtie2"]["global"],
        bowtie2_pe     = config["params"]["bowtie2"]["pe"],
        samblaster   = config["params"]["samblaster"],
        samtools_mem = config["params"]["samtools"]["memory"],
        chrM_name = config["DATA"]["chrM_name"]
    log:
       align   = "results/{prefix}/Step2_bowtie2_align/{sample}_bowtie2_align.log",
       rm_dups = "results/{prefix}/Step2_bowtie2_align/{sample}_rm_dup.log"
    shell:
        """
        {params.bowtie2SF}
        {params.samblasterSF}
        # -q2 removes multimapping, -F 4 removes unmapped, -f 2 removes unpaired reads.
        # fgrep to remove reads mapping to chromosome M 
        bowtie2 -p {threads} --local --very-sensitive --no-mixed --no-discordant -I 25 -X 700 -x {input.indexes} -1 {input.fastq1} -2 {input.fastq2}  2> {log.align} \
            | samtools view -@ {threads} -bS - \
            | samtools sort -@ {threads} - -o {output.sortbam}
        samtools index -@ {threads} {output.sortbam}

        module load picard/2.23.9
        java -jar ${{EBROOTPICARD}}/picard.jar MarkDuplicates QUIET=true INPUT={output.sortbam} OUTPUT={output.markedbam} METRICS_FILE={log.rm_dups} REMOVE_DUPLICATES=false CREATE_INDEX=true VALIDATION_STRINGENCY=LENIENT
        samtools view -@ {threads} -h -b -f 2 -F 1548 -q 30 {output.markedbam} | samtools sort -@ {threads} -o {output.bam}
        samtools index -@ {threads} {output.bam}
        """

rule ATAC_6_bam2bigwig_noSubstract:
    input: 
        "results/{prefix}/Step2_bowtie2_align/{sample}.bam"
    output:  
        "results/{prefix}/Step3_Sample_bigwig/{sample}.bw"
    params: 
        deeptools = config["software"]["deeptools"],
        params = config["params"]["bam2bigwig"]
    threads: 
        10
    shell:
        """
        {params.deeptools}
        bamCoverage -b {input} -o {output} --numberOfProcessors {threads}
        """

###################################################################################################################################
# ----- 3. Peak-calling with MACS2 ----- #
###################################################################################################################################
rule ATAC_7_Shift_Read_Coordinates:
    """
    alignmentSieve: If the --shift or --ATACshift options are used, then only properly-paired reads will be used.
    """
    input:
        bam = "results/{prefix}/Step2_bowtie2_align/{sample}.bam"
    output:
        bam_temp = temp("results/{prefix}/Step2_bowtie2_align/{sample}.dt.bam"),
        shifted_bam = "results/{prefix}/Step2_bowtie2_align/{sample}.shifted.bam",
        shifted_bam_index = "results/{prefix}/Step2_bowtie2_align/{sample}.shifted.bam.bai"
    threads: 2
    conda:
         "../envs/ATAC_deeptools.yaml"
    shell:
        """
        alignmentSieve -b {input.bam} -p {threads} --samFlagInclude 2 --ATACshift -o {output.bam_temp}
        samtools sort -@ {threads} -o {output.shifted_bam} {output.bam_temp}
        samtools index -@ {threads} {output.shifted_bam}
        """

rule ATAC_8_Shift_Read_bam2bed:
    input:
        shifted_bam = "results/{prefix}/Step2_bowtie2_align/{sample}.shifted.bam",
        #shifted_bam_index = "results/{prefix}/Step2_bowtie2_align/{sample}.shifted.bam.bai"
    output: 
        "results/{prefix}/Step2_bowtie2_align/{sample}.shifted.bed"
    threads: 10
    params:
        deeptools = config["software"]["deeptools"]
    conda:
        "../envs/ATAC_seq.yaml"
    shell:
        """
        macs2 randsample -i {input.shifted_bam} -f BAMPE -p 100 -o {output}
        """

rule ATAC_9_call_peaks_macs2_Individual:
    input:
        "results/{prefix}/Step2_bowtie2_align/{sample}.shifted.bed"
    output: 
        bed = "results/{prefix}/Step4_call_peaks/MACS2_Sample_{peak_shapes}Peak/{sample}_macs2_peaks.{peak_shapes}Peak",
        peaks = "results/{prefix}/Step4_call_peaks/MACS2_Sample_{peak_shapes}Peak/{sample}_macs2_peaks.xls",
        summits = "results/{prefix}/Step4_call_peaks/MACS2_Sample_{peak_shapes}Peak/{sample}_macs2_summits.bed",
        bdgt = "results/{prefix}/Step4_call_peaks/MACS2_Sample_{peak_shapes}Peak/{sample}_macs2_treat_pileup.bdg",
        bdgtc = "results/{prefix}/Step4_call_peaks/MACS2_Sample_{peak_shapes}Peak/{sample}_macs2_control_lambda.bdg"
    params:
        prefix = "{sample}_macs2",
        peak_shapes = "{peak_shapes}",
        macs2_pvalue = config["params"]["macs2_pvalue"],
        macs2_smooth_win = config["params"]["macs2_smooth_win"],
        macs2_pvalue_broad = config["params"]["macs2_pvalue_broad"],
        genome_size = config["params"]["egenome_size"],
        outdir = lambda w, output: os.path.dirname(output[0])
    conda:
        "../envs/ATAC_seq.yaml"
    shell:
        """
        if [ "{params.peak_shapes}" == 'narrow' ]
        then
            echo -e "####################################################################### \\nnarrow peaks is call. \\n#######################################################################"
            macs2 callpeak -t {input} -f BED -n {params.prefix} -g {params.genome_size} -p {params.macs2_pvalue} --outdir {params.outdir} \
                --shift -`echo "{params.macs2_smooth_win}/2" | bc` --extsize {params.macs2_smooth_win} --nomodel -B --SPMR --keep-dup all --call-summits
        elif [ "{params.peak_shapes}" == 'broad' ]
        then
            echo -e "####################################################################### \\broad peaks is call. \\n#######################################################################"
            macs2 callpeak -t {input} -f BED -n {params.prefix} -g {params.genome_size} -p {params.macs2_pvalue} --outdir {params.outdir} \
                --broad --shift -`echo "{params.macs2_smooth_win}/2" | bc` --extsize {params.macs2_smooth_win} --nomodel -B --SPMR --keep-dup all --call-summits
        else
            echo -e "####################################################################### \\nnarrow or broad should be set on macs2_peak_shapes in config.yaml file. \\n#######################################################################"
        fi
        """

rule ATAC_Step1_call_peaks_macs2_list:
    input:
        expand("results/{prefix}/Step4_call_peaks/MACS2_Sample_{peak_shapes}Peak/{sample}_macs2_peaks.{peak_shapes}Peak", prefix= config["prefix"], sample = ALL_SAMPLES, peak_shapes = config["params"]["macs2_peak_shapes"])

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# ------- Biological Replicates ------- #
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
if config["params"]["Biological_Replicates"]:
    rule ATAC_11_call_peaks_macs2_RepsJoin:
        input:
            lambda w: expand("results/{prefix}/Step2_bowtie2_align/{condition}.shifted.bed", prefix= config["prefix"], condition = SAMPLES.loc[SAMPLES["CONDITION"] == w.condition].NAME),
        output: 
            bed = "results/{prefix}/Step4_call_peaks/MACS2_Condition_{peak_shapes}Peak/{condition}_macs2_peaks.{peak_shapes}Peak",
            peaks = "results/{prefix}/Step4_call_peaks/MACS2_Condition_{peak_shapes}Peak/{condition}_macs2_peaks.xls",
            summits = "results/{prefix}/Step4_call_peaks/MACS2_Condition_{peak_shapes}Peak/{condition}_macs2_summits.bed",
            bdgt = "results/{prefix}/Step4_call_peaks/MACS2_Condition_{peak_shapes}Peak/{condition}_macs2_treat_pileup.bdg",
            bdgtc = "results/{prefix}/Step4_call_peaks/MACS2_Condition_{peak_shapes}Peak/{condition}_macs2_control_lambda.bdg"
        params:
            prefix = "{condition}_macs2",
            peak_shapes = "{peak_shapes}",
            macs2_smooth_win = config["params"]["macs2_smooth_win"],
            macs2_pvalue = config["params"]["macs2_pvalue"],
            macs2_pvalue_broad = config["params"]["macs2_pvalue_broad"],
            genome_size = config["params"]["egenome_size"],
            outdir = lambda w, output: os.path.dirname(output[0])
        conda:
            "../envs/ATAC_seq.yaml"
        shell:
            """
            if [ "{params.peak_shapes}" == 'narrow' ]
            then
                echo -e "####################################################################### \\nnarrow peaks is call. \\n#######################################################################"
                macs2 callpeak -t {input} -f BED -n {params.prefix} -g {params.genome_size} -p {params.macs2_pvalue} --outdir {params.outdir} \
                    --shift -`echo "{params.macs2_smooth_win}/2" | bc` --extsize {params.macs2_smooth_win} --nomodel -B --SPMR --keep-dup all --call-summits
            elif [ "{params.peak_shapes}" == 'broad' ]
            then
                echo -e "####################################################################### \\broad peaks is call. \\n#######################################################################"
                macs2 callpeak -t {input} -f BED -n {params.prefix} -g {params.genome_size} -p {params.macs2_pvalue} --outdir {params.outdir} \
                    --broad --shift -`echo "{params.macs2_smooth_win}/2" | bc` --extsize {params.macs2_smooth_win} --nomodel -B --SPMR --keep-dup all --call-summits
            else
                echo -e "####################################################################### \\nnarrow or broad should be set on macs2_peak_shapes in config.yaml file. \\n#######################################################################"
            fi
            """

rule ATAC_13_Downstream_Analysis_Peaks:
    input:
        "results/{prefix}/Step4_call_peaks/MACS2_Sample_{peak_shapes}Peak_Overlap_Condition_{peak_shapes}Peak_Overlap/sets/11_{condition}_idr_{condition}_macs2_peaks.bed" 
          if config["params"]["Biological_Replicates"] else "results/{prefix}/Step4_call_peaks/MACS2_Sample_{peak_shapes}Peak/{sample}_macs2_peaks.{peak_shapes}Peak"
    output:
        "results/{prefix}/Step4_call_peaks/MACS2_Downstream_Analysis_Peaks/{condition}_macs2_peaks.{peak_shapes}Peak" 
          if config["params"]["Biological_Replicates"] else "results/{prefix}/Step4_call_peaks/MACS2_Downstream_Analysis_Peaks/{sample}_macs2_peaks.{peak_shapes}Peak"
    shell:
        '''
        cp {input} {output}
        '''

rule ATAC_Step2_Downstream_Analysis_Peaks_list:
    input:
        expand("results/{prefix}/Step4_call_peaks/MACS2_Downstream_Analysis_Peaks/{condition}_macs2_peaks.{peak_shapes}Peak", prefix= config["prefix"], condition=ALL_CONDITIONS, peak_shapes = config["params"]["macs2_peak_shapes"]) 
          if config["params"]["Biological_Replicates"] else expand("results/{prefix}/Step4_call_peaks/MACS2_Downstream_Analysis_Peaks/{sample}_macs2_peaks.{peak_shapes}Peak", prefix= config["prefix"], sample = ALL_SAMPLES, peak_shapes = config["params"]["macs2_peak_shapes"])

###################################################################################################################################
# ----- 4. Repetition and Peak Quality Control ----- #
###################################################################################################################################
rule ATAC_14_reads_fastqc:
    input:
        expand("results/{prefix}/Step1_fastq_trimmed/{sample}.{group}.fastq.gz", prefix = config["prefix"], group=[1, 2], sample = ALL_SAMPLES)
    output:
        expand("results/{prefix}/Step5_QCs/FastQC/{sample}.{group}_fastqc.zip", prefix = config["prefix"], group=[1, 2], sample = ALL_SAMPLES)
    params:
        FastQC = config["software"]["FastQC"],
        outdir = lambda w, output: os.path.dirname(output[0])
    threads: 10
    shell:
        '''
        {params.FastQC}
        for i in {input}
        do
        fastqc -o {params.outdir} -t {threads} ${{i}}
        done
        '''

# ------- Aligment QC ------- #
rule ATAC_15_mapping_qc:
    input:
        "results/{prefix}/Step2_bowtie2_align/{sample}.bam"
    output:
        #stat = "results/{prefix}/Step5_QCs/Distribution_Mapped_Reads/{sample}_Distribution_Mapped_Reads.stat",
        pdf = "results/{prefix}/Step5_QCs/Distribution_Mapped_Reads/{sample}_Distribution_Mapped_Reads.pdf"
    params:
        R = config["software"]["R"]
    threads: 1
    shell:
        '''
        {params.R}
        Rscript workflow/scripts/AlignemrQC.R {input} {output.pdf}
        '''

# ------- InsertSize calculation ------- #
rule ATAC_16_insert_size:
    input:
        "results/{prefix}/Step2_bowtie2_align/{sample}.bam"
    output:
        txt="results/{prefix}/Step5_QCs/insert_size/{sample}.isize.txt",
        pdf="results/{prefix}/Step5_QCs/insert_size/{sample}.isize.pdf"
    params:
        picardSF = config["software"]["picard"],
        R = config["software"]["R"],
        picardPA = "VALIDATION_STRINGENCY=LENIENT METRIC_ACCUMULATION_LEVEL=null METRIC_ACCUMULATION_LEVEL=SAMPLE"
    shell:
        """
        {params.picardSF}
        {params.R}
        java -jar ${{EBROOTPICARD}}/picard.jar CollectInsertSizeMetrics {params.picardPA} INPUT={input} OUTPUT={output.txt} HISTOGRAM_FILE={output.pdf}
        """

# ------- Calculate FRiP score, The higher the score, the better. ------- #
rule ATAC_17_calculate_FRiP:
    input:
        shifted_bam = "results/{prefix}/Step2_bowtie2_align/{sample}.shifted.bam",
        peaks = "results/{prefix}/Step4_call_peaks/MACS2_Sample_{peak_shapes}Peak/{sample}_macs2_peaks.{peak_shapes}Peak"
    output:
        peaks_count = temp("results/{prefix}/Step5_QCs/FRiP_score/{sample}_macs2_peaks.{peak_shapes}Peak.count_mqc.tsv"),
        peaks_FRiP = temp("results/{prefix}/Step5_QCs/FRiP_score/{sample}_macs2_peaks.{peak_shapes}Peak.FRiP_mqc.tsv")
    threads: 5
    params:
        deeptools = config["software"]["deeptools"],
        sample = "{sample}"
    shell:
        '''
        {params.deeptools}
        cat {input.peaks} | wc -l | awk -v OFS='\\t' '{{ print "{params.sample}", $1 }}' > {output.peaks_count}
        python workflow/scripts/calculate_FRiP_score.py -b {input.shifted_bam} -p {input.peaks} -t {threads} -o {output.peaks_FRiP}
        '''

rule ATAC_18_calculate_FRiP_score_plot:
    input: 
        peaks_count = expand("results/{prefix}/Step5_QCs/FRiP_score/{sample}_macs2_peaks.{{peak_shapes}}Peak.count_mqc.tsv", prefix= config["prefix"], sample = ALL_SAMPLES),
        peaks_FRiP = expand("results/{prefix}/Step5_QCs/FRiP_score/{sample}_macs2_peaks.{{peak_shapes}}Peak.FRiP_mqc.tsv", prefix= config["prefix"], sample = ALL_SAMPLES),
        samples = config["samples"]
    output: 
        peaks_count = "results/{prefix}/Step5_QCs/FRiP_score/{prefix}_All_sample_macs2_peaks.{peak_shapes}Peak.count_mqc.tsv",
        peaks_count_plot = "results/{prefix}/Step5_QCs/FRiP_score/{prefix}_All_sample_macs2_peaks.{peak_shapes}Peak.count_mqc.pdf",
        stat = "results/{prefix}/Step5_QCs/FRiP_score/{prefix}_All_sample_macs2_peaks.{peak_shapes}Peak.FRiP_mqc.tsv",
        stat_plot = "results/{prefix}/Step5_QCs/FRiP_score/{prefix}_All_sample_macs2_peaks.{peak_shapes}Peak.FRiP_mqc.pdf"
    params:
        R = config["software"]["R"]
    shell:
        """
        {params.R}
        echo -e "Sample\\tPeaks_Count" | cat - {input.peaks_count} > {output.peaks_count}
        Rscript workflow/scripts/Peaks_Count_Plot.R {output.peaks_count} {output.peaks_count_plot}
        echo -e "Sample\\tPeaks\\tFRiP" | cat - {input.peaks_FRiP} > {output.stat}
        Rscript workflow/scripts/calculate_FRiP_score_plot.R {output.stat} {input.samples} {output.stat_plot}
        """


rule ATAC_19_replicates_correlation:
    input:
        lambda w: expand("results/{prefix}/Step3_Sample_bigwig/{condition}.bw", prefix= config["prefix"], condition = SAMPLES.loc[SAMPLES["CONDITION"] == w.condition].NAME)
    output:
        "results/{prefix}/Step5_QCs/RepeatabilityCorrelate/{condition}_Correlate.txt"
    params:
        deeptools = config["software"]["deeptools"],
        indir = lambda w, input: os.path.dirname(input[0])
    conda:
        "../envs/ATAC_seq.yaml"
    threads: 5
    shell:
        """
        {params.deeptools}
        wigCorrelate {input[0]} {input[1]} > {output}
        """

rule ATAC_20_replicates_correlation_summary:
    input:
        expand("results/{prefix}/Step5_QCs/RepeatabilityCorrelate/{condition}_Correlate.txt", prefix= config["prefix"], condition=ALL_CONDITIONS)
    output:
        "results/{prefix}/Step5_QCs/RepeatabilityCorrelate/{prefix}_All_Sample_Correlate.txt"
    shell:
        """
        cat {input} | sed '1i sample_rep1\\tsample_rep2\\treplicates_correlation' > {output}
        """

rule ATAC_21_BAM_multiBamSummary:
    input:
        expand("results/{prefix}/Step2_bowtie2_align/{sample}.bam", prefix= config["prefix"], sample = ALL_SAMPLES)
    output:
        readCounts_npz = "results/{}/Step5_QCs/RepeatabilityTest/{}_readCounts.npz".format(config["prefix"], config["prefix"]),
        readCounts_tab = "results/{}/Step5_QCs/RepeatabilityTest/{}_readCounts.tab".format(config["prefix"], config["prefix"])
    params:
        deeptools = config["software"]["deeptools"],
        indir = lambda w, input: os.path.dirname(input[0])
    threads: 5
    shell:
        """
        {params.deeptools}
        input_sample_name=`echo {input} | sed "s/ /\\n/g" | awk -F"/" '{{print $NF}}' | awk -F"." '{{print $1}}' | xargs`
        multiBamSummary bins \
            --bamfiles {input} \
            --minMappingQuality 30 \
            --labels ${{input_sample_name}} \
            --numberOfProcessors {threads} \
            -out {output.readCounts_npz} --outRawCounts {output.readCounts_tab}
        """

rule ATAC_22_BAM_plotCorrelation:
    input:
        readCounts_npz = "results/{}/Step5_QCs/RepeatabilityTest/{}_readCounts.npz".format(config["prefix"], config["prefix"])
    output:
        plotCorrelation_heatmap_SpearmanCorr_pdf = "results/{}/Step5_QCs/RepeatabilityTest/{}_heatmap_SpearmanCorr_readCounts.pdf".format(config["prefix"], config["prefix"]),
        plotCorrelation_SpearmanCorr_tab = "results/{}/Step5_QCs/RepeatabilityTest/{}_SpearmanCorr_readCounts.tab".format(config["prefix"], config["prefix"]),
        plotCorrelation_heatmap_PearsonCorr_pdf = "results/{}/Step5_QCs/RepeatabilityTest/{}_heatmap_PearsonCorr_readCounts.pdf".format(config["prefix"], config["prefix"]),
        plotCorrelation_PearsonCorr_tab = "results/{}/Step5_QCs/RepeatabilityTest/{}_PearsonCorr_readCounts.tab".format(config["prefix"], config["prefix"]),
        plotCorrelation_scatterplot_SpearmanCorr_pdf = "results/{}/Step5_QCs/RepeatabilityTest/{}_scatterplot_SpearmanCorr_readCounts.pdf".format(config["prefix"], config["prefix"]),
        plotCorrelation_scatterplot_PearsonCorr_pdf = "results/{}/Step5_QCs/RepeatabilityTest/{}_scatterplot_PearsonCorr_readCounts.pdf".format(config["prefix"], config["prefix"]),
        PCA_readCounts_pdf = "results/{}/Step5_QCs/RepeatabilityTest/{}_PCA_readCounts.pdf".format(config["prefix"], config["prefix"])
    params:
        deeptools = config["software"]["deeptools"]
    shell:
        """
        {params.deeptools}
        plotCorrelation \
            -in {input} \
            --corMethod spearman --skipZeros \
            --plotTitle "Spearman Correlation of Read Counts" \
            --whatToPlot heatmap --colorMap RdYlBu --plotNumbers \
            -o {output.plotCorrelation_heatmap_SpearmanCorr_pdf} \
            --outFileCorMatrix {output.plotCorrelation_SpearmanCorr_tab}

        plotCorrelation \
            -in {input} \
            --corMethod pearson --skipZeros \
            --plotTitle "Pearson Correlation of Read Counts" \
            --whatToPlot heatmap --colorMap RdYlBu --plotNumbers \
            -o {output.plotCorrelation_heatmap_PearsonCorr_pdf} \
            --outFileCorMatrix {output.plotCorrelation_PearsonCorr_tab}

        plotCorrelation \
            -in {input} \
            --corMethod spearman --skipZeros \
            --plotTitle "Spearman Correlation of Average Scores Per Transcript" \
            --whatToPlot scatterplot \
            -o {output.plotCorrelation_scatterplot_SpearmanCorr_pdf}
        
        plotCorrelation \
            -in {input} \
            --corMethod pearson --skipZeros \
            --plotTitle "Pearson Correlation of Average Scores Per Transcript" \
            --whatToPlot scatterplot \
            -o {output.plotCorrelation_scatterplot_PearsonCorr_pdf}
        
        plotPCA -in {input} \
            -o {output.PCA_readCounts_pdf} \
            -T "PCA of read counts"
        """

rule ATAC_23_Count_plotCorrelation_PCA_R:
    input:
        readCounts_tab = "results/{}/Step5_QCs/RepeatabilityTest/{}_readCounts.tab".format(config["prefix"], config["prefix"]),
        samples = config["samples"]
    output:
        readCounts_tsv = "results/{}/Step5_QCs/RepeatabilityTest/{}_readCounts.tab.tsv".format(config["prefix"], config["prefix"]),
        readCounts_plot = "results/{}/Step5_QCs/RepeatabilityTest/{}_Correlation_PCA.pdf".format(config["prefix"], config["prefix"]),
        readCounts_plot2 = "results/{}/Step5_QCs/RepeatabilityTest/{}_Spearman_Correlation.tiff".format(config["prefix"], config["prefix"]),
        readCounts_plot3 = "results/{}/Step5_QCs/RepeatabilityTest/{}_Spearman_Correlation.pdf".format(config["prefix"], config["prefix"])
    params:
        workdir = config["workdir"],
        R = config["software"]["R"],
        gcc = config["software"]["gcc"]
    shell:
        '''
        {params.R}
        {params.gcc}
        cat {input.readCounts_tab} | sed "s/'//g" | sed "s/#//g" > {output.readCounts_tsv}
        Rscript workflow/scripts/plot-cor-pca.R {output.readCounts_tsv} {input.samples} {output.readCounts_plot} {output.readCounts_plot2} {output.readCounts_plot3}
        '''

# ------- Deeptools quality control ------- #

rule ATAC_24_plotFingerprint:
    input: 
        "results/{prefix}/Step2_bowtie2_align/{sample}.bam"
    output: 
        qualMetrics = "results/{prefix}/Step5_QCs/fingerPrint/{sample}.qualityMetrics.tsv",
        raw_counts  = "results/{prefix}/Step5_QCs/fingerPrint/{sample}.rawcounts.tsv",
        plot        = "results/{prefix}/Step5_QCs/fingerPrint/{sample}.plot.pdf"
    params:
        read_exten = "--extendReads",
        deeptools = config["software"]["deeptools"]
    threads:
        10
    shell:
        """
        {params.deeptools}
        plotFingerprint --bamfiles {input} \
            -p {threads} \
            --skipZeros \
            --outQualityMetrics {output.qualMetrics} \
            --outRawCounts {output.raw_counts} \
            --plotFile {output.plot}
        """

# ------- Run ataqv on BAM file and corresponding peaks ------- #
rule ATAC_25_ataqv_json:
    input:
        peaks_bed = "results/{prefix}/Step4_call_peaks/MACS2_Downstream_Analysis_Peaks/{condition}_macs2_peaks.{peak_shapes}Peak" 
          if config["params"]["Biological_Replicates"] else "results/{prefix}/Step4_call_peaks/MACS2_Downstream_Analysis_Peaks/{sample}_macs2_peaks.{peak_shapes}Peak",
        bam = lambda w: expand("results/{prefix}/Step2_bowtie2_align/{condition}.bam", prefix = config["prefix"], condition = SAMPLES.loc[SAMPLES["CONDITION"] == w.condition].NAME) if config["params"]["Biological_Replicates"] else "results/{prefix}/Step2_bowtie2_align/{sample}.bam",
        autosome_name_file = "results/{}/Input_Genome_Data/{}_autosome_name.txt".format(config["prefix"], config["DATA"]["genome_name"]),
        tss_bed = "results/{}/Input_Genome_Data/{}_TSS.bed".format(config["prefix"], config["DATA"]["genome_name"])
    output:
        ataqv_json = "results/{prefix}/Step5_QCs/ataqv/{condition}_{peak_shapes}peaks.ataqv.json" 
          if config["params"]["Biological_Replicates"] else "results/{prefix}/Step5_QCs/ataqv/{sample}_{peak_shapes}peaks.ataqv.json"
    threads: 10
    params:
        prefix = config["prefix"],
        chrM_name = config["DATA"]["chrM_name"]
    conda:
        "../envs/ATAC_seq.yaml"
    shell:
        """
        ataqv --threads {threads} --autosomal-reference-file {input.autosome_name_file} --mitochondrial-reference-name {params.chrM_name} \
          --peak-file {input.peaks_bed} --tss-file {input.tss_bed} --ignore-read-groups \
          --metrics-file {output.ataqv_json} {params.prefix} {input.bam}
        """

rule ATAC_26_ataqv_json_to_html:
    input:
        expand("results/{prefix}/Step5_QCs/ataqv/{condition}_{{peak_shapes}}peaks.ataqv.json", prefix= config["prefix"], condition=ALL_CONDITIONS) 
          if config["params"]["Biological_Replicates"] else expand("results/{prefix}/Step5_QCs/ataqv/{sample}_{peak_shapes}peaks.ataqv.json", prefix= config["prefix"], sample = ALL_SAMPLES)
    output:
        "results/{prefix}/Step5_QCs/ataqv/{prefix}_All_Sample_ATAC_{peak_shapes}peaks_QC_html/index.html"
    params:
        outdir = lambda w, output: os.path.dirname(output[0])
    conda:
        "../envs/ATAC_seq.yaml"
    shell:
        """
        mkarv --force {params.outdir} {input}
        """

# ------- macs peak ------- #
rule ATAC_27_macs_peak_condition_QC:
    input:
        expand("results/{prefix}/Step4_call_peaks/MACS2_Downstream_Analysis_Peaks/{condition}_macs2_peaks.{{peak_shapes}}Peak", prefix= config["prefix"], condition=ALL_CONDITIONS)
    output:
        summary = "results/{prefix}/Step5_QCs/{prefix}_All_Condition_macs_{peak_shapes}peak.summary.txt",
        plot = "results/{prefix}/Step5_QCs/{prefix}_All_Condition_macs_{peak_shapes}peak.plots.pdf"
    params:
        workdir = config["workdir"],
        prefix = config["prefix"],
        R = config["software"]["R"],
        gcc = config["software"]["gcc"],
        outdir = lambda w, output: os.path.dirname(output[0]),
        indir = lambda w, input: os.path.dirname(input[0])
    conda:
        "../envs/ATAC_seq.yaml"
    shell:
        """
        {params.R}
        {params.gcc}
        peaks_bed=`echo {input} | sed "s/ /,/g"`
        peaks_bed_name=`echo {input} | sed "s|{params.indir}/||g" | sed "s/ /,/g"`
        Rscript workflow/scripts/plot_macs_qc.R -i ${{peaks_bed}} -s ${{peaks_bed_name}} -o {params.outdir} -p $(basename {output.summary} ".summary.txt")
        """

rule ATAC_28_macs_peak_sample_QC:
    input:
        expand("results/{prefix}/Step4_call_peaks/MACS2_Sample_{{peak_shapes}}Peak/{sample}_macs2_peaks.{{peak_shapes}}Peak", prefix= config["prefix"], sample = ALL_SAMPLES, peak_shapes = config["params"]["macs2_peak_shapes"])
    output:
        summary = "results/{prefix}/Step5_QCs/{prefix}_All_Sample_macs_{peak_shapes}peak.summary.txt",
        plot = "results/{prefix}/Step5_QCs/{prefix}_All_Sample_macs_{peak_shapes}peak.plots.pdf"
    params:
        workdir = config["workdir"],
        prefix = config["prefix"],
        R = config["software"]["R"],
        gcc = config["software"]["gcc"],
        outdir = lambda w, output: os.path.dirname(output[0]),
        indir = lambda w, input: os.path.dirname(input[0])
    conda:
        "../envs/ATAC_seq.yaml"
    shell:
        """
        {params.R}
        {params.gcc}
        peaks_bed=`echo {input} | sed "s/ /,/g"`
        peaks_bed_name=`echo {input} | sed "s|{params.indir}/||g" | sed "s/ /,/g"`
        Rscript workflow/scripts/plot_macs_qc.R -i ${{peaks_bed}} -s ${{peaks_bed_name}} -o {params.outdir} -p $(basename {output.summary} ".summary.txt")
        """

# ------- SPOT (signal-to-noise ratio) ------- #
rule ATAC_29_signal_to_noise_SPOT_prepare:
    input:
        indexes = "results/{}/Input_Genome_Data/{}.fasta".format(config["prefix"], config["DATA"]["genome_name"])
    output:
        mappable_temp = temp("results/{}/Input_Genome_Data/{}.fasta.K{}.mappable_only.bed".format(config["prefix"], config["DATA"]["genome_name"], config["params"]["hotspot_kmer_size"])),
        mappable_sort = "results/{}/Input_Genome_Data/{}.fasta.K{}.mappable_only_sorted.bed".format(config["prefix"], config["DATA"]["genome_name"], config["params"]["hotspot_kmer_size"]),
        chromInfo = "results/{}/Input_Genome_Data/{}.chromInfo.bed".format(config["prefix"], config["DATA"]["genome_name"])
    params:
        workdir = config["workdir"],
        hotspot_kmer_size = config["params"]["hotspot_kmer_size"],
        indir = lambda w, input: os.path.dirname(input["indexes"])
    threads: 1
    shell:
        '''
        module load Bowtie/1.3.1
        module load BEDTools/2.27
        module load GCC/7.2.0-2.29
        module load GSL/2.4
        module load R/3.6.0
        module load bedops/2.4.39
        cd {params.indir}
        {params.workdir}/workflow/bin/hotspot-4.1.1/hotspot-distr/hotspot-deploy/bin/enumerateUniquelyMappableSpace `basename {input.indexes}` {params.hotspot_kmer_size}
        sort-bed {params.workdir}/{output.mappable_temp} > {params.workdir}/{output.mappable_sort}
        {params.workdir}/workflow/bin/hotspot-4.1.1/hotspot-distr/hotspot-deploy/bin/writeChromInfoBed.pl `basename {input.indexes}` > {params.workdir}/{output.chromInfo}
        '''

rule ATAC_32_signal_to_noise_SPOT_run:
    input:
        indexes = "results/{}/Input_Genome_Data/{}.fasta".format(config["prefix"], config["DATA"]["genome_name"]),
        mappable = "results/{}/Input_Genome_Data/{}.fasta.K{}.mappable_only_sorted.bed".format(config["prefix"], config["DATA"]["genome_name"], config["params"]["hotspot_kmer_size"]),
        chromInfo = "results/{}/Input_Genome_Data/{}.chromInfo.bed".format(config["prefix"], config["DATA"]["genome_name"]),
        bam = "results/{prefix}/Step2_bowtie2_align/{sample}.bam"
    output:
        tokens = "results/{prefix}/Step5_QCs/Signal_to_Noise_SPOT/{sample}/{sample}.tokens.txt",
        runhotspot = "results/{prefix}/Step5_QCs/Signal_to_Noise_SPOT/{sample}/{sample}.runhotspot",
        spot = "results/{prefix}/Step5_QCs/Signal_to_Noise_SPOT/{sample}/{sample}.spot.out"
    params:
        workdir = config["workdir"],
        prefix = config["prefix"],
        hotspot_kmer_size = config["params"]["hotspot_kmer_size"],
        chromosome = config["DATA"]["chromosome"],
        outdir = lambda w, output: os.path.dirname(output[0])
    threads: 1
    shell:
        '''
        module load Bowtie/1.3.1
        module load BEDTools/2.27
        module load GCC/7.2.0-2.29
        module load GSL/2.4
        module load R/3.6.0
        module load bedops/2.4.39
        module load Python/2.7.15
        cd {params.outdir}
        chromosome=`echo {params.chromosome} | awk '{{print $NF}}'`
        cat {params.workdir}/workflow/bin/hotspot-4.1.1/hotspot-distr/pipeline-scripts/test/runall.tokens.txt \
          | sed "s|^_TAGS_ = .*|_TAGS_ = {params.workdir}/{input.bam}|" \
          | sed "s/^_GENOME_ = .*/_GENOME_ = {params.prefix}/" | sed "s/^_K_ = .*/_K_ = {params.hotspot_kmer_size}/" \
          | sed "s|^_CHROM_FILE_ = .*|_CHROM_FILE_ = {params.workdir}/{input.chromInfo}|" \
          | sed "s|^_MAPPABLE_FILE_ = .*|_MAPPABLE_FILE_ = {params.workdir}/{input.mappable}|" \
          | sed "s/^_DUPOK_ = .*/_DUPOK_ = F/" | sed "s/^_FDRS_ = .*/_FDRS_ = \\"N\\"/" | sed "s/^_CHKCHR_ = .*/_CHKCHR_ = ${{chromosome}}/"\
          | sed "s|^_OUTDIR_ = .*|_OUTDIR_ = {params.workdir}/{params.outdir}|" \
          | sed "s|^_RANDIR_ = .*|_RANDIR_ = {params.workdir}/{params.outdir}|" \
          | sed "s/^_OMIT_REGIONS_: .*/_OMIT_REGIONS_: /" \
          | sed "s|^_HOTSPOT_ = .*|_HOTSPOT_ = {params.workdir}/workflow/bin/hotspot-4.1.1/hotspot-distr/hotspot-deploy/bin/hotspot|" \
          | sed "s|^_PKFIND_BIN_ = .*|_PKFIND_BIN_ = {params.workdir}/workflow/bin/hotspot-4.1.1/hotspot-distr/hotspot-deploy/bin/wavePeaks|" > {params.workdir}/{output.tokens}
        cat {params.workdir}/workflow/bin/hotspot-4.1.1/hotspot-distr/pipeline-scripts/test/runhotspot \
          | sed "s|^scriptTokBin=.*|scriptTokBin={params.workdir}/workflow/bin/hotspot-4.1.1/hotspot-distr/ScriptTokenizer/src/script-tokenizer.py|" \
          | sed "s|^pipeDir=.*|pipeDir={params.workdir}/workflow/bin/hotspot-4.1.1/hotspot-distr/pipeline-scripts|" \
          | sed "s|^tokenFile=.*|tokenFile={params.workdir}/{output.tokens}|" > {params.workdir}/{output.runhotspot}
        chmod +x {params.workdir}/{output.runhotspot}
        bash {params.workdir}/{output.runhotspot}
        '''

rule ATAC_33_signal_to_noise_SPOT_plot:
    input:
        spot = expand("results/{prefix}/Step5_QCs/Signal_to_Noise_SPOT/{sample}/{sample}.spot.out", prefix= config["prefix"], sample = ALL_SAMPLES),
        samples = config["samples"]
    output:
        spots = "results/{}/Step5_QCs/Signal_to_Noise_SPOT/{}_All_Sample_SPOT.txt".format(config["prefix"], config["prefix"]),
        spots_plot = "results/{}/Step5_QCs/Signal_to_Noise_SPOT/{}_All_Sample_SPOT.pdf".format(config["prefix"], config["prefix"])
    threads: 1
    params:
        R = config["software"]["R"]
    shell:
        '''
        {params.R}
        for i in {input.spot}
        do
        sample=`basename ${{i}} | sed "s/\\.spot\\.out//"`
        cat ${{i}} | sed '1d' | awk -v sample="${{sample}}" '{{print sample"\\t"$NF}}' >> {output.spots}
        done
        sed -i '1i Sample\\tSPOT' {output.spots}
        Rscript workflow/scripts/calculate_SPOT_score_plot.R {output.spots} {input.samples} {output.spots_plot}
        '''

# ---------------- MultiQC report ----------------- #
rule ATAC_34_multiQC_inputs:
    input:
        expand("results/{prefix}/Step2_bowtie2_align/{sample}_bowtie2_align.log", prefix= config["prefix"], sample = ALL_SAMPLES),
        expand("results/{prefix}/Step2_bowtie2_align/{sample}_rm_dup.log", prefix= config["prefix"], sample = ALL_SAMPLES),
        expand("results/{prefix}/Step5_QCs/FastQC/{sample}.{group}_fastqc.zip", prefix= config["prefix"], sample = ALL_SAMPLES, group=[1, 2]),
        expand("results/{prefix}/Step5_QCs/insert_size/{sample}.isize.txt", prefix= config["prefix"], sample = ALL_SAMPLES),
        expand("results/{prefix}/Step4_call_peaks/MACS2_Sample_{peak_shapes}Peak/{sample}_macs2_peaks.{peak_shapes}Peak", prefix= config["prefix"], sample = ALL_SAMPLES, peak_shapes = config["params"]["macs2_peak_shapes"]),
        expand("results/{prefix}/Step4_call_peaks/MACS2_Sample_{peak_shapes}Peak/{sample}_macs2_peaks.xls", prefix= config["prefix"], sample = ALL_SAMPLES, peak_shapes = config["params"]["macs2_peak_shapes"]),
        expand("results/{prefix}/Step5_QCs/FRiP_score/{sample}_macs2_peaks.{peak_shapes}Peak.count_mqc.tsv", prefix= config["prefix"], sample = ALL_SAMPLES, peak_shapes = config["params"]["macs2_peak_shapes"]),
        expand("results/{prefix}/Step5_QCs/FRiP_score/{sample}_macs2_peaks.{peak_shapes}Peak.FRiP_mqc.tsv", prefix= config["prefix"], sample = ALL_SAMPLES, peak_shapes = config["params"]["macs2_peak_shapes"]),
        expand("results/{prefix}/Step5_QCs/RepeatabilityCorrelate/{condition}_Correlate.txt", prefix= config["prefix"], condition=ALL_CONDITIONS),
        expand("results/{prefix}/Step5_QCs/fingerPrint/{sample}.qualityMetrics.tsv", prefix= config["prefix"], sample = ALL_SAMPLES),
        expand("results/{prefix}/Step5_QCs/fingerPrint/{sample}.rawcounts.tsv", prefix= config["prefix"], sample = ALL_SAMPLES),
        expand("results/{prefix}/Step5_QCs/{prefix}_All_Condition_macs_{peak_shapes}peak.summary.txt", prefix= config["prefix"], peak_shapes = config["params"]["macs2_peak_shapes"]) if config["params"]["Biological_Replicates"] else [],
        expand("results/{prefix}/Step5_QCs/{prefix}_All_Sample_macs_{peak_shapes}peak.summary.txt", prefix= config["prefix"], peak_shapes = config["params"]["macs2_peak_shapes"]),
        expand("results/{prefix}/Step5_QCs/Signal_to_Noise_SPOT/{sample}/{sample}.spot.out", prefix= config["prefix"], sample = ALL_SAMPLES),
        expand("results/{prefix}/Step3_Sample_bigwig/{sample}_body_plotProfile.tab", prefix= config["prefix"], sample = ALL_SAMPLES)
    output: 
        files = "results/{}/Step5_QCs/multiQC/{}_multiQC_inputs.txt".format(config["prefix"], config["prefix"])
    run:
        with open(output.files, 'w') as outfile:
            for fname in input:
                outfile.write(fname + "\n")

rule ATAC_35_multiQC:
    input:
        "results/{}/Step5_QCs/multiQC/{}_multiQC_inputs.txt".format(config["prefix"], config["prefix"])
    output: 
        report("results/{}/Step5_QCs/multiQC/{}_multiQC_report.html".format(config["prefix"], config["prefix"]), caption="../report/multiQC.rst", category="1. 测序数据质控")
    params:
        name = lambda w, output: "".join(os.path.basename(output[0]).split(".")[0]),
        outdir = lambda w, output: os.path.dirname(output[0])
    conda:
        "../envs/ATAC_seq_multiqc.yaml"
    shell:
        """
        multiqc -o {params.outdir} -l {input} -f -v -n {params.name}
        """

rule ATAC_Step3_Repetition_Peak_Quality_list:
    input:
        expand("results/{prefix}/Step5_QCs/Distribution_Mapped_Reads/{sample}_Distribution_Mapped_Reads.pdf", prefix= config["prefix"], sample = ALL_SAMPLES),
        expand("results/{prefix}/Step5_QCs/FRiP_score/{sample}_macs2_peaks.{peak_shapes}Peak.FRiP_mqc.tsv", prefix= config["prefix"], sample = ALL_SAMPLES, peak_shapes = config["params"]["macs2_peak_shapes"]),
        expand("results/{prefix}/Step5_QCs/FRiP_score/{prefix}_All_sample_macs2_peaks.{peak_shapes}Peak.FRiP_mqc.pdf", prefix= config["prefix"], sample = ALL_SAMPLES, peak_shapes = config["params"]["macs2_peak_shapes"]),
        "results/{}/Step5_QCs/RepeatabilityCorrelate/{}_All_Sample_Correlate.txt".format(config["prefix"], config["prefix"]),
        "results/{}/Step5_QCs/RepeatabilityTest/{}_PCA_readCounts.pdf".format(config["prefix"], config["prefix"]),
        "results/{}/Step5_QCs/RepeatabilityTest/{}_Correlation_PCA.pdf".format(config["prefix"], config["prefix"]),
        expand("results/{prefix}/Step5_QCs/ataqv/{prefix}_All_Sample_ATAC_{peak_shapes}peaks_QC_html/index.html", prefix= config["prefix"], peak_shapes = config["params"]["macs2_peak_shapes"]),
        "results/{}/Step5_QCs/multiQC/{}_multiQC_report.html".format(config["prefix"], config["prefix"]),
        "results/{}/Step5_QCs/Signal_to_Noise_SPOT/{}_All_Sample_SPOT.pdf".format(config["prefix"], config["prefix"]),
        expand("results/{prefix}/Step5_QCs/macs_peak_intersect/{prefix}_All_Condition_macs_{peak_shapes}peak_intersect.pdf", prefix= config["prefix"], peak_shapes = config["params"]["macs2_peak_shapes"]), # if SAMPLESSIZE > 1 else [],
        expand("results/{prefix}/Step5_QCs/macs_peak_intersect/{prefix}_All_Samples_macs_{peak_shapes}peak_intersect.pdf", prefix= config["prefix"], peak_shapes = config["params"]["macs2_peak_shapes"])

###################################################################################################################################
# ----- 5. Visualization ----- #
###################################################################################################################################
rule ATAC_39_MAKE_GENE_TSS_TTS_BED:
    input:
        genome_gtf = config["DATA"]["genome_gtf"]
    output:
        gene_bed = "results/{}/Input_Genome_Data/{}_gene.bed".format(config["prefix"], config["DATA"]["genome_name"]),
        tss_bed = "results/{}/Input_Genome_Data/{}_TSS.bed".format(config["prefix"], config["DATA"]["genome_name"]),
        tts_bed = "results/{}/Input_Genome_Data/{}_TTS.bed".format(config["prefix"], config["DATA"]["genome_name"])
    shell:
        """
        perl workflow/scripts/gtf2bed.pl {input.genome_gtf} > {output.gene_bed}
        cat {output.gene_bed} | awk -v FS='\\t' -v OFS='\\t' '{{ if($6=="+") $3=$2+1; else $2=$3-1; print $1, $2, $3, $4, $5, $6;}}' > {output.tss_bed}
        cat {output.gene_bed} | awk -v FS='\\t' -v OFS='\\t' '{{ if($6=="+") {{print $1, $3, $3+1, $4, $5, $6;}} else {{print $1, $2-1, $2, $4, $5, $6;}}}}' > {output.tts_bed}
        """

rule ATAC_40_computeMatrix_body:
    input:
        bw ="results/{prefix}/Step3_Sample_bigwig/{sample}.bw",
        gene_bed = "results/{}/Input_Genome_Data/{}_gene.bed".format(config["prefix"], config["DATA"]["genome_name"])
    output:
        mat_gz = "results/{prefix}/Step3_Sample_bigwig/{sample}_body_computeMatrix.mat.gz",
        mat_tab = "results/{prefix}/Step3_Sample_bigwig/{sample}_body_computeMatrix.vals.mat.tab"
    threads: 5
    params:
        deeptools = config["software"]["deeptools"]
    shell:
        """
        {params.deeptools}
        computeMatrix scale-regions \
            --regionsFileName {input.gene_bed} \
            --scoreFileName {input.bw} \
            --outFileName {output.mat_gz} \
            --outFileNameMatrix {output.mat_tab} \
            --regionBodyLength 1000 \
            --beforeRegionStartLength 3000 \
            --afterRegionStartLength 3000 \
            --skipZeros \
            --smartLabels \
            --numberOfProcessors {threads}
        """

rule ATAC_41_plotProfile_plotHeatmap_body:
    input:
        mat_gz = "results/{prefix}/Step3_Sample_bigwig/{sample}_body_computeMatrix.mat.gz"
    output:
        plotHeatmap = "results/{prefix}/Step3_Sample_bigwig/{sample}_body_plotHeatmap.pdf",
        plotHeatmap_tab = "results/{prefix}/Step3_Sample_bigwig/{sample}_body_plotHeatmap.tab",
        plotProfile = "results/{prefix}/Step3_Sample_bigwig/{sample}_body_plotProfile.pdf",
        plotProfile_tab = "results/{prefix}/Step3_Sample_bigwig/{sample}_body_plotProfile.tab"
    params:
        deeptools = config["software"]["deeptools"]
    shell:
        """
        {params.deeptools}
        plotProfile --matrixFile {input.mat_gz} --outFileName {output.plotProfile} --outFileNameData {output.plotProfile_tab} --plotHeight 8 --plotWidth 12
        plotHeatmap --matrixFile {input.mat_gz} --outFileName {output.plotHeatmap} --outFileNameMatrix {output.plotHeatmap_tab}
        """

rule ATAC_42_computeMatrix_body_whole:
    input:
        bw =expand("results/{prefix}/Step3_Sample_bigwig/{sample}.bw", prefix= config["prefix"], sample = ALL_SAMPLES),
        gene_bed = "results/{}/Input_Genome_Data/{}_gene.bed".format(config["prefix"], config["DATA"]["genome_name"])
    output:
        mat_gz = "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_computeMatrix.mat.gz".format(config["prefix"], config["prefix"]),
        mat_tab = "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_computeMatrix.vals.mat.tab".format(config["prefix"], config["prefix"])
    threads: 10
    params:
        deeptools = config["software"]["deeptools"]
    shell:
        """
        {params.deeptools}
        computeMatrix scale-regions \
            --regionsFileName {input.gene_bed} \
            --scoreFileName {input.bw} \
            --outFileName {output.mat_gz} \
            --outFileNameMatrix {output.mat_tab} \
            --regionBodyLength 1000 \
            --beforeRegionStartLength 3000 \
            --afterRegionStartLength 3000 \
            --skipZeros \
            --smartLabels \
            --numberOfProcessors {threads}
        """

rule ATAC_43_plotProfile_plotHeatmap_body_whole:
    input:
        mat_gz = "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_computeMatrix.mat.gz".format(config["prefix"], config["prefix"])
    output:
        plotHeatmap = "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_plotHeatmap.pdf".format(config["prefix"], config["prefix"]),
        plotHeatmap_tab = "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_plotHeatmap.tab".format(config["prefix"], config["prefix"]),
        plotProfile = "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_plotProfile.pdf".format(config["prefix"], config["prefix"]),
        plotProfile_tab = "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_plotProfile.tab".format(config["prefix"], config["prefix"]),
        plotProfile2 = "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_plotProfile2.pdf".format(config["prefix"], config["prefix"]),
        plotProfile_tab2 = "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_plotProfile2.tab".format(config["prefix"], config["prefix"])
    params:
        deeptools = config["software"]["deeptools"]
    threads: 10
    shell:
        """
        {params.deeptools}
        plotProfile --matrixFile {input.mat_gz} --outFileName {output.plotProfile} --outFileNameData {output.plotProfile_tab} --plotHeight 12 --plotWidth 12 --numPlotsPerRow 5
        plotProfile --matrixFile {input.mat_gz} --outFileName {output.plotProfile2} --outFileNameData {output.plotProfile_tab2} --plotHeight 12 --plotWidth 12 --perGroup
        plotHeatmap --matrixFile {input.mat_gz} --outFileName {output.plotHeatmap} --outFileNameMatrix {output.plotHeatmap_tab}
        """

rule ATAC_44_plotProfile_body_whole_Rplot:
    input:
        plotProfile = expand("results/{prefix}/Step3_Sample_bigwig/{sample}_body_plotProfile.tab", prefix= config["prefix"], sample = ALL_SAMPLES),
        samples = config["samples"]
    output:
        plot_data = "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_plotProfile_Rplot.txt".format(config["prefix"], config["prefix"]),
        plot = "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_plotProfile_Rplot.pdf".format(config["prefix"], config["prefix"])
    params:
        R = config["software"]["R"],
        gcc = config["software"]["gcc"]
    shell:
        """
        {params.R}
        {params.gcc}
        cat {input.plotProfile} | sort | uniq | \\grep -E "^bin labels" > {output.plot_data}2
        cat {input.plotProfile} | sort | uniq | \\grep -v -E "^bin" > {output.plot_data}3
        cat {output.plot_data}2 {output.plot_data}3 > {output.plot_data}
        rm -rf {output.plot_data}2 {output.plot_data}3
        Rscript workflow/scripts/plotProfile_body_plot.R {input.samples} {output.plot_data} {output.plot}
        """

rule ATAC_45_computeMatrix_TSS:
    input:
        bw ="results/{prefix}/Step3_Sample_bigwig/{sample}.bw",
        gene_bed = "results/{}/Input_Genome_Data/{}_gene.bed".format(config["prefix"], config["DATA"]["genome_name"])
    output:
        mat_gz = "results/{prefix}/Step3_Sample_bigwig/{sample}_TSS_computeMatrix.mat.gz",
        mat_tab = "results/{prefix}/Step3_Sample_bigwig/{sample}_TSS_computeMatrix.vals.mat.tab"
    threads: 5
    params:
        deeptools = config["software"]["deeptools"]
    shell:
        """
        {params.deeptools}
        computeMatrix reference-point \
            --referencePoint TSS \
            --regionsFileName {input.gene_bed} \
            --scoreFileName {input.bw} \
            --outFileName {output.mat_gz} \
            --outFileNameMatrix {output.mat_tab} \
            --beforeRegionStartLength 3000 \
            --afterRegionStartLength 3000 \
            --skipZeros \
            --smartLabels \
            --numberOfProcessors {threads}
        """

rule ATAC_46_plotProfile_plotHeatmap_TSS:
    input:
        mat_gz = "results/{prefix}/Step3_Sample_bigwig/{sample}_TSS_computeMatrix.mat.gz"
    output:
        plotHeatmap = "results/{prefix}/Step3_Sample_bigwig/{sample}_TSS_plotHeatmap.pdf",
        plotHeatmap_tab = "results/{prefix}/Step3_Sample_bigwig/{sample}_TSS_plotHeatmap.tab",
        plotProfile = "results/{prefix}/Step3_Sample_bigwig/{sample}_TSS_plotProfile.pdf",
        plotProfile_tab = "results/{prefix}/Step3_Sample_bigwig/{sample}_TSS_plotProfile.tab"
    params:
        deeptools = config["software"]["deeptools"]
    shell:
        """
        {params.deeptools}
        plotProfile --matrixFile {input.mat_gz} --outFileName {output.plotProfile} --outFileNameData {output.plotProfile_tab}
        plotHeatmap --matrixFile {input.mat_gz} --outFileName {output.plotHeatmap} --outFileNameMatrix {output.plotHeatmap_tab}
        """

rule ATAC_45_computeMatrix_TSS_whole:
    input:
        bw = expand("results/{prefix}/Step3_Sample_bigwig/{sample}.bw", prefix= config["prefix"], sample = ALL_SAMPLES),
        gene_bed = "results/{}/Input_Genome_Data/{}_gene.bed".format(config["prefix"], config["DATA"]["genome_name"])
    output:
        mat_gz = "results/{}/Step3_Sample_bigwig/{}_All_Samples_TSS_computeMatrix.mat.gz".format(config["prefix"], config["prefix"]),
        mat_tab = "results/{}/Step3_Sample_bigwig/{}_All_Samples_TSS_computeMatrix.vals.mat.tab".format(config["prefix"], config["prefix"])
    threads: 5
    params:
        deeptools = config["software"]["deeptools"]
    shell:
        """
        {params.deeptools}
        computeMatrix reference-point \
            --referencePoint TSS \
            --regionsFileName {input.gene_bed} \
            --scoreFileName {input.bw} \
            --outFileName {output.mat_gz} \
            --outFileNameMatrix {output.mat_tab} \
            --beforeRegionStartLength 3000 \
            --afterRegionStartLength 3000 \
            --skipZeros \
            --smartLabels \
            --numberOfProcessors {threads}
        """

rule ATAC_46_plotProfile_plotHeatmap_TSS_whole:
    input:
        mat_gz = "results/{}/Step3_Sample_bigwig/{}_All_Samples_TSS_computeMatrix.mat.gz".format(config["prefix"], config["prefix"])
    output:
        plotHeatmap = "results/{}/Step3_Sample_bigwig/{}_All_Samples_TSS_plotHeatmap.pdf".format(config["prefix"], config["prefix"]),
        plotHeatmap_tab = "results/{}/Step3_Sample_bigwig/{}_All_Samples_TSS_plotHeatmap.tab".format(config["prefix"], config["prefix"]),
        plotProfile = "results/{}/Step3_Sample_bigwig/{}_All_Samples_TSS_plotProfile.pdf".format(config["prefix"], config["prefix"]),
        plotProfile_tab = "results/{}/Step3_Sample_bigwig/{}_All_Samples_TSS_plotProfile.tab".format(config["prefix"], config["prefix"])
    params:
        deeptools = config["software"]["deeptools"]
    threads: 5
    shell:
        """
        {params.deeptools}
        plotProfile --matrixFile {input.mat_gz} --outFileName {output.plotProfile} --outFileNameData {output.plotProfile_tab} --plotHeight 12 --plotWidth 12 --numPlotsPerRow 6
        plotHeatmap --matrixFile {input.mat_gz} --outFileName {output.plotHeatmap} --outFileNameMatrix {output.plotHeatmap_tab}
        """

rule ATAC_47_computeMatrix_TES:
    input:
        bw ="results/{prefix}/Step3_Sample_bigwig/{sample}.bw",
        gene_bed = "results/{}/Input_Genome_Data/{}_gene.bed".format(config["prefix"], config["DATA"]["genome_name"])
    output:
        mat_gz = "results/{prefix}/Step3_Sample_bigwig/{sample}_TES_computeMatrix.mat.gz",
        mat_tab = "results/{prefix}/Step3_Sample_bigwig/{sample}_TES_computeMatrix.vals.mat.tab"
    threads: 5
    params:
        deeptools = config["software"]["deeptools"]
    shell:
        """
        {params.deeptools}
        computeMatrix reference-point \
            --referencePoint TES \
            --regionsFileName {input.gene_bed} \
            --scoreFileName {input.bw} \
            --outFileName {output.mat_gz} \
            --outFileNameMatrix {output.mat_tab} \
            --beforeRegionStartLength 3000 \
            --afterRegionStartLength 3000 \
            --skipZeros \
            --smartLabels \
            --numberOfProcessors {threads}
        """

rule ATAC_48_plotProfile_plotHeatmap_TES:
    input:
        mat_gz = "results/{prefix}/Step3_Sample_bigwig/{sample}_TES_computeMatrix.mat.gz"
    output:
        plotHeatmap = "results/{prefix}/Step3_Sample_bigwig/{sample}_TES_plotHeatmap.pdf",
        plotHeatmap_tab = "results/{prefix}/Step3_Sample_bigwig/{sample}_TES_plotHeatmap.tab",
        plotProfile = "results/{prefix}/Step3_Sample_bigwig/{sample}_TES_plotProfile.pdf",
        plotProfile_tab = "results/{prefix}/Step3_Sample_bigwig/{sample}_TES_plotProfile.tab"
    params:
        deeptools = config["software"]["deeptools"]
    shell:
        """
        {params.deeptools}
        plotProfile --matrixFile {input.mat_gz} --outFileName {output.plotProfile} --outFileNameData {output.plotProfile_tab}
        plotHeatmap --matrixFile {input.mat_gz} --outFileName {output.plotHeatmap} --outFileNameMatrix {output.plotHeatmap_tab}
        """

rule ATAC_Step4_TSSlist:
    input:
        expand("results/{prefix}/Step3_Sample_bigwig/{sample}_body_plotProfile.pdf", prefix= config["prefix"], sample = ALL_SAMPLES),
        expand("results/{prefix}/Step3_Sample_bigwig/{sample}_TSS_plotProfile.pdf", prefix= config["prefix"], sample = ALL_SAMPLES),
        expand("results/{prefix}/Step3_Sample_bigwig/{sample}_TES_plotProfile.pdf", prefix= config["prefix"], sample = ALL_SAMPLES),
        "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_plotProfile.pdf".format(config["prefix"], config["prefix"]),
        "results/{}/Step3_Sample_bigwig/{}_All_Samples_body_plotProfile_Rplot.pdf".format(config["prefix"], config["prefix"]),
        "results/{}/Step3_Sample_bigwig/{}_All_Samples_TSS_plotHeatmap.pdf".format(config["prefix"], config["prefix"])

###################################################################################################################################
# ----- 10. Comparing peak files ----- #
###################################################################################################################################
rule ATAC_73_Diff_Peaks_DiffBind_whole:
    input:
        bams = expand("results/{prefix}/Step2_bowtie2_align/{sample}.bam", prefix= config["prefix"], sample = ALL_SAMPLES),
        narrowPeaks = expand("results/{prefix}/Step4_call_peaks/MACS2_Sample_{{peak_shapes}}Peak/{sample}_macs2_peaks.{{peak_shapes}}Peak", prefix= config["prefix"], sample = ALL_SAMPLES)
    output:
        metadata = "results/{prefix}/Step10_Comparing_peak/{prefix}_whole_DiffBind_metadata_{peak_shapes}Peak.txt",
        DiffBind = directory("results/{prefix}/Step10_Comparing_peak/DiffBind_{peak_shapes}/{prefix}_whole")
    params:
        workdir = config["workdir"],
        R42 = config["software"]["R42"],
        gcc = config["software"]["gcc"],
        prefix = config["prefix"],
        peak_shapes = "{peak_shapes}",
        bamdir = lambda w, input: os.path.dirname(input['bams'][0]),
        peakdir = lambda w, input: os.path.dirname(input['narrowPeaks'][0])
    threads: 20
    shell:
        """
        {params.R42}
        {params.gcc}
        mkdir -p {output.DiffBind}
        echo -e "SampleID\\tTissue\\tFactor\\tCondition\\tTreatment\\tReplicate\\tbamReads\\tPeaks\\tPeakCaller" >> {output.metadata}
        for i in {input.bams}
        do
        sample=$(basename ${{i}} ".bam")
        condition=`echo ${{sample}} | cut -f 1 -d -`
        replicate=`echo ${{sample}} | cut -f 2 -d -`
        echo -e "${{sample}}\\tHypocotyl\\t{params.prefix}\\t${{condition}}\\tTime\\t${{replicate}}\\t{params.workdir}/${{i}}\\t{params.workdir}/{params.peakdir}/${{sample}}_macs2_peaks.{params.peak_shapes}Peak\\t{params.peak_shapes}Peak" >> {output.metadata}
        done
        Rscript workflow/scripts/DiffBind.R {output.metadata} {output.DiffBind} {params.prefix}
        """

rule ATAC_Diff_Peaks_DiffBind_list:
    input:
        expand("results/{prefix}/Step10_Comparing_peak/DiffBind_{peak_shapes}/{prefix}_whole", prefix= config["prefix"], peak_shapes = config["params"]["macs2_peak_shapes"])
```

# shell脚本

```
#!/bin/bash
# ATAC-seq数据处理全流程脚本
# 作者：DeepSeek Chat
# 日期：2023-11-15

#######################
### 1. 配置参数部分 ###
#######################

# 设置工作目录（请根据实际情况修改）
WORKDIR="/path/to/your/project"
cd $WORKDIR

# 样本信息配置
SAMPLES=("sample1" "sample2")  # 样本名称列表
CONDITIONS=("condition1" "condition2") # 实验条件列表
LANES=("L001" "L002")  # 测序lane列表

# 参考基因组配置
GENOME_FASTA="reference/genome.fa"
GENOME_GTF="reference/genes.gtf"
GENOME_NAME="hg38"
CHR_M="chrM"  # 线粒体染色体名称
AUTOSOME_LIST="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY"  # 常染色体列表

# 软件路径配置
BOWTIE2_PATH="bowtie2"
SAMTOOLS_PATH="samtools"
PICARD_PATH="picard"
FASTP_PATH="fastp"
DEEPTOOLS_PATH="deeptools"
MAC2_PATH="macs2"

# 分析参数配置
THREADS=10  # 默认线程数
BOWTIE2_MODE="--very-sensitive"  # Bowtie2敏感模式
MACS2_PVALUE=1e-5  # MACS2峰值调用p值阈值
MACS2_SMOOTH_WIN=150  # MACS2平滑窗口大小

#############################
### 2. 目录结构创建函数 ###
#############################

# 创建分析目录结构
setup_directories() {
    echo "正在创建目录结构..."
    
    # 主要结果目录
    mkdir -p results/{temp_fastq,Step1_fastq_trimmed,Step2_bowtie2_align,Step3_Sample_bigwig}
    mkdir -p results/{Step4_call_peaks,Step5_QCs/{FastQC,insert_size,FRiP_score}}
    mkdir -p results/Input_Genome_Data
    
    # 按样本创建子目录
    for sample in "${SAMPLES[@]}"; do
        mkdir -p results/Step5_QCs/Signal_to_Noise_SPOT/$sample
    done
    
    echo "目录结构创建完成"
}

##############################
### 3. 参考基因组预处理 ###
##############################

prepare_genome() {
    echo "开始准备参考基因组..."
    
    # 1. 复制基因组文件
    cp $GENOME_FASTA results/Input_Genome_Data/${GENOME_NAME}.fasta
    
    # 2. 构建bowtie2索引
    $BOWTIE2_PATH-build results/Input_Genome_Data/${GENOME_NAME}.fasta \
        results/Input_Genome_Data/${GENOME_NAME}.fasta
    
    # 3. 创建常染色体列表文件
    echo $AUTOSOME_LIST | sed "s/ /\n/g" > results/Input_Genome_Data/${GENOME_NAME}_autosome_name.txt
    
    # 4. 处理GTF文件
    cp $GENOME_GTF results/Input_Genome_Data/
    gzip results/Input_Genome_Data/$(basename $GENOME_GTF)
    
    # 5. 生成基因组大小文件
    bioawk -c fastx '{ print $name, length($seq) }' < $GENOME_FASTA | sort -k1,1V \
        > results/Input_Genome_Data/${GENOME_NAME}.size
    
    # 6. 生成染色体区间文件
    bioawk -c fastx '{ print $name, "1", length($seq) }' < $GENOME_FASTA | sort -k1,1V \
        | grep -i -v "scaffold" | sed '1i chr\tstart\tend' \
        > results/Input_Genome_Data/${GENOME_NAME}_chr.size
    
    echo "参考基因组准备完成"
}

################################
### 4. 原始数据预处理函数 ###
################################

process_fastq() {
    echo "开始原始FASTQ文件处理..."
    
    for sample in "${SAMPLES[@]}"; do
        echo "处理样本: $sample"
        
        # 1. 合并不同lane的数据(如果有多个lane)
        merged_fw="results/temp_fastq/${sample}.1.fastq.gz"
        merged_rv="results/temp_fastq/${sample}.2.fastq.gz"
        
        # 清空合并文件
        > $merged_fw
        > $merged_rv
        
        for lane in "${LANES[@]}"; do
            # 创建原始数据的符号链接
            ln -s raw_data/${sample}_${lane}_1.fastq.gz results/temp_fastq/${sample}-${lane}.1.fastq.gz
            ln -s raw_data/${sample}_${lane}_2.fastq.gz results/temp_fastq/${sample}-${lane}.2.fastq.gz
            
            # 合并不同lane的数据
            cat results/temp_fastq/${sample}-${lane}.1.fastq.gz >> $merged_fw
            cat results/temp_fastq/${sample}-${lane}.2.fastq.gz >> $merged_rv
        done
        
        # 2. 使用fastp进行质控和修剪
        $FASTP_PATH -i $merged_fw \
            -I $merged_rv \
            -o results/Step1_fastq_trimmed/${sample}.1.fastq.gz \
            -O results/Step1_fastq_trimmed/${sample}.2.fastq.gz \
            -w $THREADS \
            --trim_poly_x --poly_x_min_len 10 \
            --cut_front --cut_tail --cut_right \
            --cut_window_size 4 --cut_mean_quality 20 \
            --length_required 30 --qualified_quality_phred 20 \
            --unqualified_percent_limit 40 --n_base_limit 5 \
            --correction --overrepresentation_analysis \
            -j results/Step1_fastq_trimmed/${sample}.json \
            -h results/Step1_fastq_trimmed/${sample}.html
        
        echo "样本 $sample FASTQ处理完成"
    done
    
    echo "所有样本FASTQ文件处理完成"
}

#############################
### 5. 序列比对函数 ###
#############################

align_reads() {
    echo "开始序列比对..."
    
    for sample in "${SAMPLES[@]}"; do
        echo "比对样本: $sample"
        
        # 1. 使用Bowtie2进行比对
        $BOWTIE2_PATH -p $THREADS --local $BOWTIE2_MODE \
            --no-mixed --no-discordant -I 25 -X 700 \
            -x results/Input_Genome_Data/${GENOME_NAME}.fasta \
            -1 results/Step1_fastq_trimmed/${sample}.1.fastq.gz \
            -2 results/Step1_fastq_trimmed/${sample}.2.fastq.gz \
            2> results/Step2_bowtie2_align/${sample}_bowtie2_align.log \
            | $SAMTOOLS_PATH view -@ $THREADS -bS - \
            | $SAMTOOLS_PATH sort -@ $THREADS - -o results/Step2_bowtie2_align/${sample}.sorted.bam
        
        # 2. 索引排序后的BAM文件
        $SAMTOOLS_PATH index -@ $THREADS results/Step2_bowtie2_align/${sample}.sorted.bam
        
        # 3. 标记重复序列
        java -jar $PICARD_PATH MarkDuplicates \
            QUIET=true \
            INPUT=results/Step2_bowtie2_align/${sample}.sorted.bam \
            OUTPUT=results/Step2_bowtie2_align/${sample}.marked.bam \
            METRICS_FILE=results/Step2_bowtie2_align/${sample}_rm_dup.log \
            REMOVE_DUPLICATES=false \
            CREATE_INDEX=true \
            VALIDATION_STRINGENCY=LENIENT
        
        # 4. 过滤BAM文件(保留properly paired, mapping quality≥30的reads)
        $SAMTOOLS_PATH view -@ $THREADS -h -b -f 2 -F 1548 -q 30 \
            results/Step2_bowtie2_align/${sample}.marked.bam \
            | $SAMTOOLS_PATH sort -@ $THREADS -o results/Step2_bowtie2_align/${sample}.bam
        
        # 5. 创建最终BAM文件的索引
        $SAMTOOLS_PATH index -@ $THREADS results/Step2_bowtie2_align/${sample}.bam
        
        echo "样本 $sample 比对完成"
    done
    
    echo "所有样本比对完成"
}

################################
### 6. 生成bigWig文件函数 ###
################################

generate_bigwig() {
    echo "开始生成bigWig文件..."
    
    for sample in "${SAMPLES[@]}"; do
        echo "处理样本: $sample"
        
        # 使用bamCoverage生成bigWig文件
        bamCoverage -b results/Step2_bowtie2_align/${sample}.bam \
            -o results/Step3_Sample_bigwig/${sample}.bw \
            --numberOfProcessors $THREADS
        
        echo "样本 $sample bigWig文件生成完成"
    done
    
    echo "所有样本bigWig文件生成完成"
}

##############################
### 7. 峰值调用函数 ###
##############################

call_peaks() {
    echo "开始峰值调用..."
    
    for sample in "${SAMPLES[@]}"; do
        echo "调用样本: $sample 的峰值"
        
        # 1. 调整reads坐标(考虑Tn5偏移)
        alignmentSieve -b results/Step2_bowtie2_align/${sample}.bam \
            -p $THREADS --samFlagInclude 2 --ATACshift \
            -o results/Step2_bowtie2_align/${sample}.dt.bam
        
        # 排序调整后的BAM文件
        $SAMTOOLS_PATH sort -@ $THREADS \
            -o results/Step2_bowtie2_align/${sample}.shifted.bam \
            results/Step2_bowtie2_align/${sample}.dt.bam
        
        # 索引调整后的BAM文件
        $SAMTOOLS_PATH index -@ $THREADS \
            results/Step2_bowtie2_align/${sample}.shifted.bam
        
        # 2. 转换为BED格式
        $MACS2_PATH randsample \
            -i results/Step2_bowtie2_align/${sample}.shifted.bam \
            -f BAMPE -p 100 \
            -o results/Step2_bowtie2_align/${sample}.shifted.bed
        
        # 3. 使用MACS2调用峰值
        if [ "$PEAK_TYPE" = "narrow" ]; then
            echo "调用narrow peaks..."
            $MACS2_PATH callpeak \
                -t results/Step2_bowtie2_align/${sample}.shifted.bed \
                -f BED -n ${sample}_macs2 \
                -g $GENOME_SIZE \
                -p $MACS2_PVALUE \
                --outdir results/Step4_call_peaks/MACS2_Sample_narrowPeak \
                --shift -$(($MACS2_SMOOTH_WIN/2)) \
                --extsize $MACS2_SMOOTH_WIN \
                --nomodel -B --SPMR \
                --keep-dup all \
                --call-summits
        else
            echo "调用broad peaks..."
            $MACS2_PATH callpeak \
                -t results/Step2_bowtie2_align/${sample}.shifted.bed \
                -f BED -n ${sample}_macs2 \
                -g $GENOME_SIZE \
                -p $MACS2_PVALUE \
                --outdir results/Step4_call_peaks/MACS2_Sample_broadPeak \
                --broad \
                --shift -$(($MACS2_SMOOTH_WIN/2)) \
                --extsize $MACS2_SMOOTH_WIN \
                --nomodel -B --SPMR \
                --keep-dup all \
                --call-summits
        fi
        
        echo "样本 $sample 峰值调用完成"
    done
    
    echo "所有样本峰值调用完成"
}

##############################
### 8. 质量控制函数 ###
##############################

run_quality_control() {
    echo "开始质量控制分析..."
    
    # 1. FastQC质量检查
    for sample in "${SAMPLES[@]}"; do
        for group in 1 2; do
            fastqc -o results/Step5_QCs/FastQC \
                -t $THREADS \
                results/Step1_fastq_trimmed/${sample}.${group}.fastq.gz
        done
    done
    
    # 2. 插入片段大小分析
    for sample in "${SAMPLES[@]}"; do
        java -jar $PICARD_PATH CollectInsertSizeMetrics \
            VALIDATION_STRINGENCY=LENIENT \
            METRIC_ACCUMULATION_LEVEL=null \
            METRIC_ACCUMULATION_LEVEL=SAMPLE \
            INPUT=results/Step2_bowtie2_align/${sample}.bam \
            OUTPUT=results/Step5_QCs/insert_size/${sample}.isize.txt \
            HISTOGRAM_FILE=results/Step5_QCs/insert_size/${sample}.isize.pdf
    done
    
    # 3. FRiP分数计算(峰值信号比例)
    for sample in "${SAMPLES[@]}"; do
        # 计算峰值数量
        cat results/Step4_call_peaks/MACS2_Sample_${PEAK_TYPE}Peak/${sample}_macs2_peaks.${PEAK_TYPE}Peak | wc -l \
            | awk -v OFS='\t' '{ print "'$sample'", $1 }' \
            > results/Step5_QCs/FRiP_score/${sample}_macs2_peaks.${PEAK_TYPE}Peak.count_mqc.tsv
        
        # 计算FRiP分数
        python workflow/scripts/calculate_FRiP_score.py \
            -b results/Step2_bowtie2_align/${sample}.shifted.bam \
            -p results/Step4_call_peaks/MACS2_Sample_${PEAK_TYPE}Peak/${sample}_macs2_peaks.${PEAK_TYPE}Peak \
            -t $THREADS \
            -o results/Step5_QCs/FRiP_score/${sample}_macs2_peaks.${PEAK_TYPE}Peak.FRiP_mqc.tsv
    done
    
    # 合并所有样本的FRiP结果
    echo -e "Sample\tPeaks_Count" > results/Step5_QCs/FRiP_score/${GENOME_NAME}_All_sample_macs2_peaks.${PEAK_TYPE}Peak.count_mqc.tsv
    cat results/Step5_QCs/FRiP_score/*_macs2_peaks.${PEAK_TYPE}Peak.count_mqc.tsv >> results/Step5_QCs/FRiP_score/${GENOME_NAME}_All_sample_macs2_peaks.${PEAK_TYPE}Peak.count_mqc.tsv
    
    echo -e "Sample\tPeaks\tFRiP" > results/Step5_QCs/FRiP_score/${GENOME_NAME}_All_sample_macs2_peaks.${PEAK_TYPE}Peak.FRiP_mqc.tsv
    cat results/Step5_QCs/FRiP_score/*_macs2_peaks.${PEAK_TYPE}Peak.FRiP_mqc.tsv >> results/Step5_QCs/FRiP_score/${GENOME_NAME}_All_sample_macs2_peaks.${PEAK_TYPE}Peak.FRiP_mqc.tsv
    
    echo "质量控制分析完成"
}

##############################
### 9. 主执行流程 ###
##############################

main() {
    echo "ATAC-seq分析流程开始"
    echo "当前时间: $(date)"
    
    # 设置峰值类型(narrow或broad)
    PEAK_TYPE="narrow"  # 默认使用narrow peaks
    
    # 步骤1: 创建目录结构
    setup_directories
    
    # 步骤2: 准备参考基因组
    prepare_genome
    
    # 步骤3: 处理原始FASTQ文件
    process_fastq
    
    # 步骤4: 序列比对
    align_reads
    
    # 步骤5: 生成bigWig文件
    generate_bigwig
    
    # 步骤6: 峰值调用
    call_peaks
    
    # 步骤7: 质量控制
    run_quality_control
    
    echo "ATAC-seq分析流程完成"
    echo "结束时间: $(date)"
}

# 执行主流程
main
```