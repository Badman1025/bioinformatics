cat SRR_Acc_List.txt | while read name; do
    (
    fastp \
        -i 0.rawdata/${name}_1.fastq.gz \
        -o 2.clean_QC/${name}_1.clean.fastq.gz \
        -I 0.rawdata/${name}_2.fastq.gz \
        -O 2.clean_QC/${name}_2.clean.fastq.gz \
        --detect_adapter_for_pe \
        -q 20 --cut_front --cut_tail --cut_window_size 5 --cut_mean_quality 20 \
        -l 36 -c -w 10 \
        -j 2.clean_QC/${name}.fastp.json \
        -h 2.clean_QC/${name}.fastp.html
    ) &
    # 每4个样本等待一次，避免同时跑太多
    [ $(jobs -r | wc -l) -ge 4 ] && wait
done
wait

echo "Running MultiQC ..."

multiqc 2.clean_QC/ -o 2.clean_QC -n multiqc_report
echo "Done! Open fastp_out/multiqc_report.html"


