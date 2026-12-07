#!/bin/bash

tumors=$(cat tumor_normal_pairs.txt | awk '{print "4.bqsr/"$1".recal.bam"}' | tr '\n' ' ')
normals=$(cat tumor_normal_pairs.txt | awk '{print "4.bqsr/"$2".recal.bam"}' | tr '\n' ' ')

cnvkit.py batch \
    $tumors \
    --normal $normals \
    --targets 0.ref/xgen_plus_spikein.GRCh38.bed \
    --fasta 0.ref/Homo_sapiens_assembly38.fasta \
    --output-reference 10.cnv/reference.cnn \
    --output-dir 10.cnv/ \
    -p 8

# call CNV
for cns in 10.cnv/*.cns; do
    base=$(basename "$cns" .cns)
    cnvkit.py call "$cns" -y -m threshold -o "10.cnv/${base}.call.cns"
done
