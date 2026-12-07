#!/bin/bash
#SBATCH -A Research_Project-MRC164847 # research project to submit under.
#SBATCH --export=ALL # export all environment variables to the batch job.
#SBATCH -D . # set working directory to .
#SBATCH -p pq # submit to the parallel test queue
#SBATCH --time=1:00:00 # Maximum wall time for the job
#SBATCH --nodes=1 # specify number of nodes.
#SBATCH --ntasks-per-node=16 # specify number of processors.
#SBATCH --mail-type=END # send email at job completion
#SBATCH --mail-user=m.kouhsar@exeter.ac.uk # email address
####################################################################################
# This script filter out CpGs/genes with lowest Median Absolute Deviation (MAD) based on an input threshold
# Input arguments:
#       expr.file: The file path for the expression/methylation matrix (columns are samples)
#       mad_thr: a digit between 0 and 1 to keep mad_thr% of features with highest MAD (e.g. 0.25 will keep 25% of features with highest MAD)
#                "ave" to keep all features with MAD > average MAD across the samples
#       out_prefix: The output files prefix (e.g. "./Myanalysis/Results/Cohort1")
#####################################################################################

beta_file=./Methylation.rds
mad_thr=0.25
out_prefix=./Results/Methylation.Cohort1

ScriptDir=./WGCNS
##########################################################################

Rscript "${ScriptDir}"/R/3.MADFiltering.R "$beta_file" "$mad_thr" "$out_prefix"
