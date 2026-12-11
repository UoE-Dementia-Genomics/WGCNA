#!/bin/bash
#SBATCH -A Research_Project-MRC164847 # research project to submit under.
#SBATCH --export=ALL # export all environment variables to the batch job.
#SBATCH -D . # set working directory to .
#SBATCH -p mrcq # submit to the parallel test queue
#SBATCH --time=1:00:00 # Maximum wall time for the job
#SBATCH --nodes=1 # specify number of nodes.
#SBATCH --ntasks-per-node=16 # specify number of processors.
#SBATCH --mail-type=END # send email at job completion
#SBATCH --mail-user=m.kouhsar@exeter.ac.uk # email address


################################# Argument description ##################################################

# net_file:         Network file (result of blockwiseModules function) in rds format.
# expr_file:        Expression/Methylation matrix in rds or tsv format. Genes/Probes must be in rows and samples must be in columns
# pheno_file:       Metadata in csv format
# covars_fact:      Categorical/factor covariate names separated with comma (can be "" if none)
# covars_num:       Numeric covariate names separated with comma (can be "" if none)
# modules:          Names of modules separated with comma, "all" for running analysis on all modules
# analysis_type:    One of the following options (or more than one separated by comma):
#                       "lm"   -> Linear regression adjusted for all covariates
#                       "cor"  -> Pearson correlation for numeric variables and Spearman correlation for categorical variables
#                       "test" -> Pearson correlation for numeric variables
#                                 t-test for binary variables
#                                 ANOVA test for multi-level categorical variables
# calc_ME:          "yes" or "no", Calculate Module Eigengene from expression matrix
# SoftPow:          Soft-threshold power (used when calc_ME = "yes")
# heatmap:          "yes" or "no", Correlation/association heatmap between MEs and phenotype of interest
# ME_plot:          "yes" or "no", Box plot with ANOVA/Tukey or T-test for MEs and categorical variables;
#                                  Scatter plot with correlation test for MEs and numeric variables.
# save_csv:         "yes" or "no", Save the results in csv format
# out_prefix:       Output files prefix (can include directory path; directory will be created if needed)
# ScriptDir:        The WGCNA repository path in your computer (eg. ./WGCNA/)

#########################################################################################################

net_file="./WGCNA.Net.rds"
expr_file="./betas.rds"
pheno_file="./pheno.csv"
covars_fact="Trait,Sex,BraakStage,Plate"
covars_num="Age,CellProportion"
modules="all"
analysis_type="cor"
calc_ME="no"
SoftPow=6
heatmap="no"
ME_plot="no"
save_csv="yes"
out_prefix="./results_moduleTrait"

ScriptDir="./WGCNA"
#############################################################################################################################

Rscript "${ScriptDir}/R/6.WGCNA.ModuleTrait.R" "$net_file" "$expr_file" "$pheno_file" "$covars_fact" "$covars_num" "$modules" \
		"$analysis_type" "$calc_ME" "$SoftPow" "$heatmap" "$ME_plot" "$save_csv" "$out_prefix"
