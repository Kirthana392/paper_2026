#!/bin/bash
conda create -n dripseq_env
# Done on workstation and server (server - dripseq_env)

# Installing dependencies
conda create -n dripseq_env -c conda-forge -c bioconda fastqc trim-galore bwa samtools
conda activate dripseq_env
conda list dripseq_env
# Downloading the files 
# Directory : On the workstation
# /home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/dripseq
mkdir fastq_files

wget https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR513/004/SRR5137204/SRR5137204.fastq.gz # (transfer made it corrupt)
wget https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR513/001/SRR5137201/SRR5137201.fastq.gz
#wget https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR513/000/SRR5137200/SRR5137200.fastq.gz (is paired ended) - can use later
wget https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR513/008/SRR5137198/SRR5137198.fastq.gz


# Running the preprocess pipeline
bwa index GRCh38.primary_assembly.plus_rRNA.fa

./preprocess.sh -n SRR5137204 -1 ./fastq_files/SRR5137204.fastq.gz -r ./hg38/GRCh38.primary_assembly.plus_rRNA.fa -o ./pp_results_1 -t 8

# Removing the rRNA reads from BAM file (based on already aligned contigs)

samtools view -h SRR5137201.sorted.bam | grep -v -E "rRNA|MT_rRNA" | samtools sort -o SRR5137201.filtered.bam

# Re-indexing the file 
samtools index SRR5137201.filtered.bam

# Check rRNA removal from new file 
samtools idxstats SRR5137201.filtered.bam | cut -f1


# The gene regions of slcrs and lcrs are stored in the files 
# slcrs_lncrna_only_dripseq_inp.bed 
# lcrs_lncrna_only_dripseq_inp.bed 
# Directory = /home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby

# MACS2 installed on workstation - environment "groseq"
# conda activate groseq

# Working Directory = /home/dell/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/dripseq

# Removing header line 
sed '1d' slcrs_lncrna_only_dripseq_inp.bed > slcrs_lncrna_only_dripseq_inp.bed
sed '1d' lcrs_lncrna_only_dripseq_inp.bed > lcrs_lncrna_only_dripseq_inp.bed


# Extracting regions in the bam file that coincide with my gene regions
samtools view -b -L slcrs_lncrna_only_dripseq_inp.bed SRR5137201.filtered.bam > SRR5137201.filtered.slcrs.bam
samtools index SRR5137201.filtered.slcrs.bam

samtools view -b -L lcrs_lncrna_only_dripseq_inp.bed SRR5137201.filtered.bam > SRR5137201.filtered.lcrs.bam
samtools index SRR5137201.filtered.lcrs.bam

# Calling narrowpeaks

macs2 callpeak -t SRR5137201.filtered.slcrs.bam -f BAM -n slcrs_narrow -g hs --keep-dup auto --nomodel --extsize 150 --call-summits

macs2 callpeak -t SRR5137201.filtered.lcrs.bam -f BAM -n lcrs_narrow -g hs --keep-dup auto --nomodel --extsize 150 --call-summits

# Calling broadpeaks

macs2 callpeak -t SRR5137201.filtered.slcrs.bam -f BAM -n slcrs_broad -g hs --keep-dup auto --nomodel --extsize 150 --broad --broad-cutoff 0.1

macs2 callpeak -t SRR5137201.filtered.lcrs.bam -f BAM -n lcrs_broad -g hs --keep-dup auto --nomodel --extsize 150 --broad --broad-cutoff 0.1

# Bedtools gene annotation 







