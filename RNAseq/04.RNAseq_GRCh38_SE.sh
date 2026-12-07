#!/usr/bin/bash

base_dir="/data/zhangyu/结直肠癌/GSE336319_organoid"

RAW_DATA_DIR="${base_dir}/1.raw_fq"
CLEAN_DIR="${base_dir}/2.CleanData"
QC_DIR="${CLEAN_DIR}/qc2"

echo -e "\n\n\n# Clean ! trim_galore !!!\n\n\n"
date

mkdir -p ${CLEAN_DIR} ${QC_DIR}
cd ${CLEAN_DIR}

ls ${RAW_DATA_DIR}/*.fastq.gz | xargs -n1 basename | sed 's/\.fastq\.gz$//' | sort -u > ${base_dir}/idname

cat ${base_dir}/idname | while read id
do
echo "Processing: ${id}"
trim_galore -j 4 -q 25 --phred33 --length 50 --stringency 3 --gzip -o ${CLEAN_DIR} ${RAW_DATA_DIR}/${id}.fastq.gz
done

echo -e "\n\n\n去接头后质控分析!!!\n\n\n"
cd ${QC_DIR}
fastqc -t 12 -o ${QC_DIR} ${CLEAN_DIR}/*trimmed.fq.gz
multiqc ${QC_DIR} -o ${QC_DIR}
date

echo -e "\n\n\n# Align ! hisat2 !!!\n\n\n"
date

index='/data/zhangyu/biosoft/genome/hisat2_index/grch38_tran/genome_tran'
output_dir="${base_dir}/3.hisat2_align"
mkdir -p ${output_dir}/flagstat
cd ${output_dir}

cat ${base_dir}/idname | while read id
do
echo "Aligning: ${id}"
hisat2 -t -p 32 -x ${index} -U ${CLEAN_DIR}/${id}*trimmed.fq.gz -S ${id}.sam
samtools sort ${id}.sam -@ 4 -o ${id}_sorted.bam
samtools index -@ 4 ${id}_sorted.bam
rm ${id}.sam
done

cd ${output_dir}/flagstat
ls ${output_dir}/*.bam | while read bam; do
samtools flagstat -@ 8 ${bam} > $(basename ${bam} .bam).flagstat
done
multiqc ./
date

echo -e "\n\n\n# Count ! featureCounts !!!\n\n\n"
date

gtf='/data/zhangyu/biosoft/genome/gencode.v50.annotation_GRCh38.gtf'
mkdir -p ${base_dir}/4.featureCounts
cd ${base_dir}/4.featureCounts

featureCounts -T 4 -a ${gtf} -o counts.txt ${output_dir}/*.bam
multiqc ./
date

echo -e "\n\n\n# salmon quant !!!\n\n\n"
date

salmon_index="/data/zhangyu/biosoft/genome/salmon_index/gencode_GRCh38/transcript_index"
mkdir -p ${base_dir}/5.salmon
cd ${base_dir}/5.salmon

cat ${base_dir}/idname | while read id
do
echo "Quantifying: ${id}"
salmon quant -i ${salmon_index} -l A -r ${CLEAN_DIR}/${id}*trimmed.fq.gz -p 4 -o ${id}_quant
done
multiqc ./
date

echo -e "\n\n\nALL WORK DONE !!!\n\n\n"