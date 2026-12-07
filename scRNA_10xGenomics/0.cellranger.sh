for i in $(cat SRR_Acc_List.txt); do
   wget -c "https://sra-pub-run-odp.s3.amazonaws.com/sra/${i}/${i}";
done

for i in $(cat SRR_Acc_List.txt)
do
  echo "Processing $i"
  fasterq-dump --split-files --include-technical -e 15 -p "$i"
  gzip "${i}"_*.fastq
done

cat  SRR_Acc_List.txt | while read i 
do 
mv ${i}_1*.gz ${i}_S1_L001_I1_001.fastq.gz
mv ${i}_2*.gz ${i}_S1_L001_R1_001.fastq.gz
mv ${i}_3*.gz ${i}_S1_L001_R2_001.fastq.gz
done

cat  SRR_Acc_List.txt | while read i 
do 
mv ${i}_1*.gz ${i}_S1_L001_R1_001.fastq.gz
mv ${i}_2*.gz ${i}_S1_L001_R2_001.fastq.gz
done

cat SRR_Acc_List.txt | while read id
do
  cellranger count \
    --id=$id \
    --transcriptome=/opt/Biosoft/refdata-gex-GRCh38-2020-A \
    --fastqs=/home/NC2/ \
    --sample=$id \
    --localcores=16 \
    --localmem=64
done

#同一样本：同一文库分 多 次上机

ls SRR*_S1_L001_R1_001.fastq.gz | sed 's/_S1_L001_R1_001.fastq.gz//' | sort > SRR_Acc_List.txt
cat SRR_Acc_List.txt 

while read s; do
    cat ${s}_S1_L001_R1_001.fastq.gz
done < SRR_Acc_List.txt > NC2_S1_L001_R1_001.fastq.gz

while read s; do
    cat ${s}_S1_L001_R2_001.fastq.gz
done < SRR_Acc_List.txt > NC2_S1_L001_R2_001.fastq.gz

cat SRR8363262_S1_L001_R1_001.fastq.gz \
    SRR8363263_S1_L001_R1_001.fastq.gz \
    SRR8363264_S1_L001_R1_001.fastq.gz \
    SRR8363265_S1_L001_R1_001.fastq.gz \
    > NC1_S1_L001_R1_001.fastq.gz

cat SRR8363262_S1_L001_R2_001.fastq.gz \
    SRR8363263_S1_L001_R2_001.fastq.gz \
    SRR8363264_S1_L001_R2_001.fastq.gz \
    SRR8363265_S1_L001_R2_001.fastq.gz \
    > NC1_S1_L001_R2_001.fastq.gz

cellranger count \
    --id=NC1 \
    --transcriptome=/opt/Biosoft/refdata-gex-GRCh38-2020-A \
    --fastqs=/home/NC1/ \
    --sample=NC1 \
    --localcores=16 \
    --localmem=64

#同一分组整合
head aggregation.csv 
sample_id,molecule_h5
SRR8363262,/home/NC1/SRR8363262/outs/molecule_info.h5
SRR8363263,/home/NC1/SRR8363263/outs/molecule_info.h5
SRR8363264,/home/NC1/SRR8363264/outs/molecule_info.h5
SRR8363265,/home/NC1/SRR8363265/outs/molecule_info.h5

cellranger aggr \
  --id=NC1_aggregated \
  --csv=/home/NC1/aggregation.csv \
  --localcores=16 \
  --localmem=64





