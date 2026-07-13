#Importing libraries
library(tidyr)
library(dplyr)
library(data.table)
library(infotheo)
library(purrr)
library(future.apply)

mi_calculation <- function(peak_counts_dir, peak_counts_filename, mi_output, workers, n_perms){

	#Calculating MI and p-value calculations
	#Importing the files 
	peak_counts_file <- file.path(peak_counts_dir, peak_counts_filename)
	peak_counts <- fread(peak_counts_file)
	
	#Increading the future global max size for effective parallelization
	str_to_numvec <- function(x) as.numeric(unlist(strsplit(x, ",")))
	plan(multisession, workers = workers) 
	options(future.globals.maxSize = 50 * 1024^3)
	mi_results <- future_lapply(1:nrow(peak_counts), function(i) {
   		  x <- str_to_numvec(peak_counts$Counts_l[i])
    		y <- str_to_numvec(peak_counts$Counts_p[i])
    
    	# Observed MI
    		df <- data.frame(x, y)
    		df_disc <- discretize(df)
    		mi_obs <- mutinformation(df_disc[,1], df_disc[,2], method = "emp")
    
   	# Permutations in parallel (inner level)
    	mi_perm <- future_sapply(1:n_perms, function(p) {
      	y_perm <- sample(y)
      	df_perm <- data.frame(x, y_perm)
      	df_perm_disc <- discretize(df_perm)
      	mutinformation(df_perm_disc[,1], df_perm_disc[,2], method = "emp")
    })
    
    pval <- mean(mi_perm >= mi_obs)
    c(MI = mi_obs, pval = pval)
  })
  
  mi_mat <- do.call(rbind, mi_results)
  peak_counts$MI <- mi_mat[, "MI"]
  peak_counts$pval <- mi_mat[, "pval"]
  plan(sequential)
  # Save merged table
  fwrite(peak_counts, mi_output)
  
  message("Peaks MI and p-value calculations written to: ", mi_output)

}
