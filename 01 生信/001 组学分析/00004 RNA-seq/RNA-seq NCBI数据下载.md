




## 脚本
```
#!/bin/bash

  

module load sratoolkit/3.0.7

  

# 目录变量

SRA_DIR="/public/home/shjiang/project/mouse/raw_data/sra_data"

FASTQ_DIR="/public/home/shjiang/project/mouse/raw_data/fastq_data"

LOG_FILE="/public/home/shjiang/project/mouse/raw_data/sra_download.log"

  

# 创建目录

mkdir -p "$SRA_DIR"

mkdir -p "$FASTQ_DIR"

  

# 清空日志文件（如果需要保留历史日志，可以注释掉这行）

#> "$LOG_FILE"

  

# 读取 srr.list 文件，逐行处理

while read -r SRA_ID; do

    echo "[$(date '+%Y-%m-%d %H:%M:%S')] 开始处理 $SRA_ID" | tee -a "$LOG_FILE"

  

    # 下载 SRA 文件

    if prefetch --output-directory "$SRA_DIR" "$SRA_ID" >> "$LOG_FILE" 2>&1; then

        echo "[$(date '+%Y-%m-%d %H:%M:%S')] $SRA_ID 下载成功" | tee -a "$LOG_FILE"

    else

        echo "[$(date '+%Y-%m-%d %H:%M:%S')] ERROR: $SRA_ID 下载失败" | tee -a "$LOG_FILE"

        continue  # 跳过后续步骤，处理下一个ID

    fi

  

    # 转换为 FASTQ

    if fasterq-dump "$SRA_DIR/$SRA_ID.sra" -O "$FASTQ_DIR" --split-files >> "$LOG_FILE" 2>&1; then

        echo "[$(date '+%Y-%m-%d %H:%M:%S')] $SRA_ID 转换成功" | tee -a "$LOG_FILE"

    else

        echo "[$(date '+%Y-%m-%d %H:%M:%S')] ERROR: $SRA_ID 转换失败" | tee -a "$LOG_FILE"

        continue

    fi

  

    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $SRA_ID 下载并转换完成" | tee -a "$LOG_FILE"

  

done < srr.list

  

echo "[$(date '+%Y-%m-%d %H:%M:%S')] 所有任务完成！" | tee -a "$LOG_FILE"
```