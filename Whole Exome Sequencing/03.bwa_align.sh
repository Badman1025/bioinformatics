REF="0.ref/assembly38_WES_bwa_index"
cat SRR_Acc_List.txt | while read name; do
    (
    bwa-mem2 mem -t 6 \
        -R "@RG\tID:${name}\tSM:${name}\tLB:lib1\tPL:ILLUMINA" \
        "$REF" \
        "2.clean_QC/${name}_1.clean.fastq.gz" \
        "2.clean_QC/${name}_2.clean.fastq.gz" | \
    samtools sort -@ 4 -m 2G -o "3.align/${name}.sorted.bam" -

    #标记重复（WES标准步骤，GATK后续需要）
    gatk MarkDuplicates \
        -I "3.align/${name}.sorted.bam" \
        -O "3.align/${name}.markdup.bam" \
        -M "3.align/${name}.markdup_metrics.txt" \
        --REMOVE_DUPLICATES false

    samtools index "3.align/${name}.markdup.bam"

    rm "3.align/${name}.sorted.bam"
    ) &
    [ $(jobs -r | wc -l) -ge 2 ] && wait
done
wait
