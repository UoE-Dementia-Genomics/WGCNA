
####################################################################################
# This script filter out CpGs/genes with lowest Median Absolute Deviation (MAD) based on an input threshold
# Input arguments:
#       expr.file: The file path for the expression/methylation matrix (columns are samples)
#       mad_thr: a digit between 0 and 1 to keep mad_thr% of features with highest MAD (e.g. 0.25 will keep 25% of features with highest MAD)
#                "ave" to keep all features with MAD > average MAD across the samples
#       out_prefix: The output files prefix (e.g. "./Myanalysis/Results/Cohort1")

args <- commandArgs(TRUE)

expr.file <- trimws(args[1] )
mad_thr <- trimws(args[2] )
out_prefix <- trimws(args[3] )

message("Input arguments:")
message("    Methylation/Expression data file: ",expr.file)
message("    Median Absolute Deviation (MAD) threshold: ",mad_thr)
message("    Output prefix: ",out_prefix)
cat("\n")

########################################################################################################################################
message("Loading libraries...")
library(stringr)
suppressWarnings(suppressMessages(library(ggplot2)))
########################################################################################################################################
message("Reading input data...")
if(str_ends(string = expr.file , pattern = ".rds")){
  expr_mat <- readRDS(expr.file)
}else{
  expr_mat <- read.table(file = expr.file, stringsAsFactors = F,header = T, row.names = 1,check.names=F)
}

# Check if the argument is missing or empty
if (is.na(mad_thr) || mad_thr == "") {
  stop("Error: 'mad_thr' argument is missing or empty.")
}

if (tolower(mad_thr) == "ave") {
  mad_thr <- "ave"
} else {
  # Safely convert string to numeric without triggering NAs introduced by coercion warnings
  num_val <- suppressWarnings(as.numeric(mad_thr))
  
  # Validate that it is a valid finite number strictly between 0 and 1
  if (!is.na(num_val) && is.finite(num_val) && num_val > 0 && num_val < 1) {
    mad_thr <- num_val
  } else {
    stop(sprintf("Error: Invalid 'mad_thr' value ('%s'). Must be 'ave' or a number strictly between 0 and 1.", mad_thr))
  }
}

## calculate gene Median Absolute Deviation across all samples
message("Calculating MAD...")
gene_mad <- apply(expr_mat,1,mad)

selected_cpgs <- NA
if(mad_thr == "ave"){
  mad_ave <- summary(gene_mad)[4]
  message("Keeping CpGs with MAD >  ",round(mad_ave , digits = 2)," (average value).")
  selected_cpgs <- names(gene_mad[gene_mad > mad_ave])
  out_prefix <- paste0(out_prefix,".AveMAD")
  
}else{
  message("Keeping top ",(mad_thr*100),"% of CpGs/genes with highest Median Absolute Deviation")
  gene_mad <- sort(gene_mad,decreasing = T)
  selected_cpgs <- names(gene_mad[1:round(length(gene_mad)*mad_thr,digits = 0)])
  out_prefix <- paste0(out_prefix,".MAD.",(mad_thr*100))
}

message("Total number of CpGs/genes: ",length(gene_mad))
message("Number of CpGs/genes after filtering: ",length(selected_cpgs))
message("MAD Summary:")
print(summary(gene_mad))

pdf(file = paste0(out_prefix , ".MAD.Hist.pdf") , height = 8 , width = 8)
ggplot(data.frame(MAD = gene_mad), aes(x = MAD)) + 
  # Histogram: Note the y = after_stat(density) argument
  geom_histogram(aes(y = after_stat(density)),
                 fill = "lightblue", 
                 color = "black", bins = 30) +
  # Density line: Overlay the line
  geom_density(color = "red", linewidth = 1) +
  theme_minimal() +
  labs(title = "Histogram of Median Absolote Deviation", x = "MAD", y = "Density")
graphics.off()

## removing genes with low MAD
expr_mat <- expr_mat[selected_cpgs,]

message("Saving filtered data...")
if(str_ends(string = expr.file , pattern = ".rds")){
  saveRDS(expr_mat, file = paste0(out_prefix,".rds"))
}else{
  write.table(expr_mat , file = paste0(out_prefix,".tsv") , row.names = T , col.names = T , sep = "\t" , quote = F)
}
message("All done!")

