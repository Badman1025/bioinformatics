#!/bin/bash
# run_rnaseq_alignment.sh - 数据补跑，生成BAM，最后统一完成salmon

wget -c https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR6396823/SRR6396823

fastq-dump --split-3 --gzip SRR6396823

trim_galore -j 4 -q 25 --phred33 --length 50 --stringency 3 --paired --gzip SRR6396823_1.fastq.gz SRR6396823_2.fastq.gz

index='/data/zhangyu/biosoft/genome/hisat2_index/grch38_tran/genome_tran'
hisat2 -t -p 32 -x $index -1 SRR6396823_1.fastq.gz -2 SRR6396823_2.fastq.gz -S SRR6396823.sam

samtools sort SRR6396823.sam -@ 4 -o SRR6396823_sorted.bam

samtools index SRR6396823_sorted.bam

rm SRR6396823.sam

samtools flagstat -@ 8 SRR6396823_sorted.bam > SRR6396823_sorted.flagstat
