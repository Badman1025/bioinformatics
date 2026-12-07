mkdir 1.raw_fq 2.CleanData 3.hisat2_align 4.featureCounts 5.salmon 6.DEG_DESeq2
for i in $(cat SRR_Acc_List.txt); do
   wget -c "https://sra-pub-run-odp.s3.amazonaws.com/sra/${i}/${i}";
done
