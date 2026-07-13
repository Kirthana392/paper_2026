#!/bin/bash
set -euo pipefail

#---Defining the fixed inputs 

bwaIndex=~/Desktop/Kirthana/post-thesis/Data/groseq/hg38_index/GRCh38.primary_assembly.plus_rRNA.fa.gz
ChromInfo=~/Desktop/Kirthana/post-thesis/Data/groseq/hg38.chromInfo.txt

base_dir=~/Desktop/Kirthana/post-thesis/Data/lncrna_pcg_closeby/proseq
#remote_dest="msc@10.8.32.224:/home/msc/Kirthana_2024/post-thesis/epi_multiome_results/lncrna_pcg_closeby/proseq_results" #Sending the output directories

threads=6
umi_len=8

SRR_LIST=(
  SRR6727866
  SRR6727868
  SRR6727870
  SRR6727872
  SRR6727874
  SRR6727876
  SRR6727878
  SRR6727880
  SRR6727882
)

#--LOOP 
for SRR in "${SRR_LIST[@]}"; do
	echo "========================="
	echo "Processing ${SRR}"
	echo "========================="

	fastq="${SRR}.fastq.gz"
	output_dir="${base_dir}/${SRR}_out"
	temp_dir="${base_dir}/${SRR}_temp"

	# Creating the directory for output (temporary is made automatically)
	mkdir -p "${output_dir}" "${temp_dir}"

	# Running proseq2.0
	bash proseq2.0.bsh -i "${bwaIndex}" -c "${ChromInfo}" -SE -P -T "${temp_dir}" -O "${output_dir}" --UMI1="${umi_len}" -I "${SRR}" --thread="${threads}"

	echo "proseq completed for ${SRR}"
	
	# Remove the corresponding fastq.gz only if proseq succeeded
	rm -v "${fastq}"
	

done

echo "ALL SAMPLE PROCESSED --- YAY!!"
