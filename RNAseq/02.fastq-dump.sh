#!/bin/bash

# ===== 配置参数 =====
max_jobs=4                    # 最大并行数（根据CPU核心数调整）
input_list="SRR_Acc_List.txt" # SRR名称列表文件
log_dir="logs"                # 日志目录（可选）

# ===== 创建日志目录（可选） =====
mkdir -p $log_dir

# ===== 检查列表文件是否存在 =====
if [ ! -f "$input_list" ]; then
    echo "错误: $input_list 文件不存在！"
    exit 1
fi

# ===== 读取SRR列表 =====
mapfile -t srr_list < $input_list

# ===== 检查是否有文件 =====
sra_count=0
for srr in "${srr_list[@]}"; do
    if [ -f "${srr}" ]; then
        ((sra_count++))
    else
        echo "警告: ${srr} 不存在，跳过"
    fi
done

if [ $sra_count -eq 0 ]; then
    echo "错误: 没有找到任何  文件！"
    exit 1
fi

echo "找到 $sra_count 个  文件，开始转换..."
echo "最大并行数: $max_jobs"
echo "========================================"

# ===== 提交任务 =====
submitted=0
for srr in "${srr_list[@]}"; do
    # 跳过不存在的文件
    if [ ! -f "${srr}" ]; then
        continue
    fi
    
    # 如果已存在 .fastq.gz，跳过（避免重复转换）
    if [ -f "${srr}_1.fastq.gz" ] || [ -f "${srr}.fastq.gz" ]; then
        echo "跳过 $srr (已存在 FASTQ 文件)"
        continue
    fi
    
    # 等待并行数降到限制以下
    while [ $(jobs -r | wc -l) -ge $max_jobs ]; do
        echo "当前并行任务数达到上限 ($max_jobs)，等待中..."
        sleep 5
    done
    
    # 提交任务到后台
    log_file="$log_dir/${srr}.log"
    nohup fastq-dump --split-3 -gzip ${srr} > $log_file 2>&1 &
    echo "已提交: $srr (PID: $!, 日志: $log_file)"
    ((submitted++))
done

# ===== 等待所有任务完成 =====
echo "========================================"
echo "所有任务已提交 ($submitted 个)，等待完成..."
wait
echo "========================================"
echo "所有转换任务已完成！"

# ===== 统计结果 =====
completed=$(ls *.fastq.gz 2>/dev/null | wc -l)
echo "生成的 FASTQ 文件数: $completed"
echo "日志文件位于: $log_dir/"
