#human
wget -c https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.transcripts.fa.gz
wget -c https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/GRCh38.primary_assembly.genome.fa.gz
gunzip gencode.v50.transcripts.fa.gz
gunzip GRCh38.primary_assembly.genome.fa.gz

#hisat2构建索引
# 提取剪接位点
hisat2_extract_splice_sites.py gencode.v50.annotation_GRCh38.gtf > genome.ss
# 提取外显子
hisat2_extract_exons.py gencode.v50.annotation_GRCh38.gtf > genome.exon

hisat2-build -p 16 \
             --ss genome.ss \
             --exon genome.exon \
             GRCh38.primary_assembly.genome.fa \
             /data/zhangyu/biosoft/genome/hisat2_index/gencode.v50_GRCh38


# 生成诱饵列表
grep "^>" GRCh38.primary_assembly.genome.fa | cut -d " " -f 1 | sed 's/>//g' > decoys.txt
cat gencode.v50.transcripts.fa GRCh38.primary_assembly.genome.fa > gentrome.fa

# salmon构建索引
salmon index -t gentrome.fa -d decoys.txt -i /data/zhangyu/biosoft/genome/salmon_index/gencode_GRCh38/transcript_index -k 31 -p 16 --gencode

