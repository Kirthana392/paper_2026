#Re-running pipeline from fastqs using a custom reference 

#The fasta and gtf files for custom reference have been downloaded

#First downloading and installing cell-ranger
#cell ranger is in packages directory /home/Kirthana_2024/post-thesis/packages

export PATH=/home/msc/Kirthana_2024/post-thesis/packages/cellranger-arc-2.0.2:$PATH

#Creating a config file called GRCh38.config with fasta and gtf info

#Running cellRanger mkref to make my reference

cellranger-arc mkref --config=./GRCh38.config --nthreads 8


#Downloading the input fasta files to be run
#Large download

#Next to run the cell-ranger count on the files using the custom reference

#The libraries.csv file has been downloaded
#To change the path of the fastqs

#In the cell-ranger directory
export PATH=/home/msc/Kirthana_2024/post-thesis/packages/cellranger-arc-2.0.2:$PATH
cellranger-arc count --id=pbmc_unsorted_3k \
                       --reference=/home/msc/Kirthana_2024/post-thesis/cell_ranger_epi_multiome_custom_ref/GRCh38 \
                       --libraries=/home/msc/Kirthana_2024/post-thesis/epi_multiome_10x_data/pbmc_3k_cells/pbmc_unsorted_3k_library.csv \
                       --localcores=20 \
                       --localmem=45


