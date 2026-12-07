for i in $(cat SRR_Acc_List.txt); do
   wget -c "https://sra-pub-run-odp.s3.amazonaws.com/sra/${i}/${i}";
done
