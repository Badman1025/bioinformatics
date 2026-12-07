#!/usr/bin/bash

# 使用方法
# 理论上只需要修改base_dir即可运行
# 将该脚本和所有fastq.gz文件放置于Rawdata中，将其作为RAW_DATA_DIR，运行改脚本
# 需要以下软件multiqc(1.35)、trim_galore(2.2.0)、fastqc(v0.12.1)、hisat2(2.2.3)、samtools(1.24)、featureCounts(v2.0.6)、salmon(2.4.1)
# 使用conda rnaseq环境，16vcpu，换机子要更改代码的线程，加速运行


# 设置工作目录变量，方便后续修改
base_dir="/data/zhangyu/Kidney_H_Sc_10xG/RNAseq_organoid"


#---------------------------------------------#
RAW_DATA_DIR="${base_dir}/1.raw_fq"
CLEAN_DIR="${base_dir}/2.CleanData"
QC_DIR="${CLEAN_DIR}/qc2"

echo -e " \n \n \n # Clean ! trim_galore !!! \n \n \n"
date

# 创建输出目录
mkdir -p ${CLEAN_DIR}
mkdir -p ${QC_DIR}

echo "切换到工作目录: ${CLEAN_DIR}"
cd ${CLEAN_DIR}
pwd

# 检查原始数据是否存在
echo "检查原始数据目录..."
if [ ! -d "${RAW_DATA_DIR}" ]; then
    echo "错误：原始数据目录不存在 ${RAW_DATA_DIR}"
    exit 1
fi

# 查找双端测序文件
echo "查找测序文件..."
# 查找所有可能的R1文件（常见的命名方式）
find ${RAW_DATA_DIR} -name "*_1.fastq.gz" -o -name "*_1.fq.gz" -o -name "*_R1*.fastq.gz" -o -name "*_R1*.fq.gz" | sort > 1
find ${RAW_DATA_DIR} -name "*_2.fastq.gz" -o -name "*_2.fq.gz" -o -name "*_R2*.fastq.gz" -o -name "*_R2*.fq.gz" | sort > 2

# 检查是否找到文件
if [ ! -s "1" ] || [ ! -s "2" ]; then
    echo "错误：未找到配对的双端测序文件"
    echo "R1文件列表:"
    cat 1
    echo "R2文件列表:"
    cat 2
    exit 1
fi

paste 1 2 > config

echo "找到的测序文件对:"
cat config

# 计数器
count=0
total=$(wc -l < config)

# 使用trim_galore处理每个样本
cat config | while read id
do
  arr=($id)
  fq1=${arr[0]}
  fq2=${arr[1]}
  
  # 获取样本名（从文件名中提取）
  sample_name=$(basename ${fq1} | sed 's/_1.fq.gz\|_1.fastq.gz\|_R1_.*.fq.gz\|_R1_.*.fastq.gz//')
  
  count=$((count + 1))
  echo -e "\n处理样本 ${count}/${total}: ${sample_name}"
  echo "输入文件1: ${fq1}"
  echo "输入文件2: ${fq2}"
  
  # 运行trim_galore，根据测序读长确定length参数，普遍150bp默认50或75
  trim_galore -j 4 -q 25 --phred33 --length 50 --stringency 3 --paired --gzip -o ${CLEAN_DIR} ${fq1} ${fq2}
  
  # 检查命令是否成功执行
  if [ $? -eq 0 ]; then
    echo "样本 ${sample_name} 处理完成"
  else
    echo "错误：样本 ${sample_name} 处理失败"
  fi
done

# 检查clean清洗结果
echo -e "\n \n \n 去接头后质控分析!!! \n \n \n"
cd ${QC_DIR}
pwd

# 运行fastqc
echo "运行FastQC..."
ls ${CLEAN_DIR}/*fq*.gz ${CLEAN_DIR}/*fastq*.gz 2>/dev/null | xargs -I {} fastqc -t 12 -o ${QC_DIR} {}

# 运行multiqc
echo "运行MultiQC..."
multiqc ${QC_DIR} -o ${QC_DIR}

# 结束
echo -e " \n222# ALL Work Done !!!"
echo "原始数据目录: ${RAW_DATA_DIR}"
echo "处理后的数据目录: ${CLEAN_DIR}"
echo "质控报告目录: ${QC_DIR}"
date

ls $RAW_DATA_DIR/*.gz | xargs -n1 basename | sed 's/_[12R][12R]*\.fastq\.gz$//' | sort -u > $base_dir/idname

echo -e " \n \n \n 333#  Align !!! hisat2 !!!\n \n \n "
date
# set
index='/data/zhangyu/biosoft/genome/hisat2_index/grch38_tran/genome_tran'
input_dir=$CLEAN_DIR
mkdir $base_dir/3.hisat2_align
output_dir=$base_dir/3.hisat2_align

mkdir -p $output_dir/flagstat
cd $output_dir
pwd
cat $base_dir/idname | while read id
do
echo "333#  ${id} is on the hisat2 Working !!!"
# paired        
hisat2 -t -p 32 -x $index -1 $input_dir/${id}_*1*gz -2 $input_dir/${id}_*2*gz -S ${id}.sam
# sam2bam and remove sam
echo -e " ${id} sam2bam and remove sam  "
samtools sort ${id}.sam -@ 4 -o ${id}_sorted.bam
samtools index -@ 4 "${id}_sorted.bam"
rm ${id}.sam
done
# samtools index and flagstat
echo -e  " \n \n \n samtools index and flagstat \n  " 
cd $output_dir/flagstat
pwd
# ls $output_dir/*.bam | xargs  -i  samtools index  -@  12  {}    
ls $output_dir/*.bam  | while read id ; do
samtools flagstat -@ 8 $id > $(basename $id '.bam').flagstat
done
multiqc ./
echo -e " \n \n \n  333# ALL  Work Done !!!\n \n \n "
date


echo -e "\n \n \n444# Count #featureCounts !!! \n \n \n"
date
# set
gtf='/data/zhangyu/biosoft/genome/gencode.v50.annotation_GRCh38.gtf'
mkdir -p $base_dir/4.featureCounts
cd $base_dir/4.featureCounts
pwd
# paired
featureCounts -T 4 -p -a $gtf -o counts.txt $output_dir/*.bam

#生成网页版统计情况
multiqc ./
echo -e " \n \n \n ALL WORK DONE !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  \n "
date


echo -e '\n \n \n ### salmon quant is Working !!! \n \n'
# set
index="/data/zhangyu/biosoft/genome/salmon_index/gencode_GRCh38/transcript_index"
mkdir $base_dir/5.salmon
cd $base_dir/5.salmon
pwd
cat $base_dir/idname | while read id
do
echo " '\n  !!!!!! Processing sample $id !!!!! '\n" 
# paired
salmon quant -i $index -l A -1 $CLEAN_DIR/${id}_*1*gz -2 $CLEAN_DIR/${id}_*2*gz -p 4 --output ${id}_quant

done
multiqc ./
echo -e " \n \n \n !!!!ALL WORK DONE !!!!!!!!!!!!!!!!!!!!! \n"
date