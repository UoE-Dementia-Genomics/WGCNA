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

# Net_file:                     Network file (result of blockwiseModules function) in rds format.  
# Expr_file:                    Expression/Methylation matrix in rds or tsv format. Genes/Probes must be in rows and samples must be in columns
# Pheno_file:                   Metadata in csv format
# Trait:                        Trait variable (a column name in metadata)
# Categorical_trait:            Set it to 'yes' if your trait is categorical, or 'no' if it is numeric
# Use_lm:                       Set it to 'yes' to calculate Gene Significance (GS) using a linear regression model (for either numeric or categorical trait). Set to 'no' to use Pearson correlation.
# Covariates_num:               Numerical Covariates you need to add to the lm model in GS calculation (leave empty "" or "NA" if none)
# Covariates_cat:               Categorical Covariates you need to add to the lm model in GS calculation (leave empty "" or "NA" if none)
# GS_legend_pvalue:             All genes/probes with GS P-value smaller than this threshold will be shown in different color in module membership scatter plots.
# GS_label_pvalue:              The genes/probes with GS P-value smaller than this threshold will be labeled by gene/probe IDs in module membership scatter plots.
# Adjusted_pvalue_method:       # Adjusted_pvalue_method:       The method to adjust Module Membership (MM) and GS P-values based on the number of genes inside each module.
# modules:                      The selected module (separated by comma) for this analysis. Set it to 'all' if you need to run the analysis on all modules in the Net_file.
# SoftPow:                      The soft power threshold (will be used for calculating Module Eigengenes (MEs))
# out_prefix:                   Output files prefix (can include path. The directory will be created)
# ScriptDir:                    The WGCNA repository path in your computer (eg. ./WGCNA/)

#########################################################################################################


Net_file="./WGCNA.Net.rds"
Expr_file="./betas.rds"
Pheno_file="./pheno.csv"
Trait="Group"
Categorical_trait="yes"
Use_lm="yes"
Covariates_num="Age,CellProportion"
Covariates_cat="Sex,Plate"
GS_legend_pvalue=0.05
GS_label_pvalue=1e-4
Adjusted_pvalue_method="BH"
modules="module28,module124"
SoftPow=10
out_prefix="./WGCNA/Results/ModuleMembership"

ScriptDir="/lustre/projects/Research_Project-191391/Morteza/github/WGCNA"
#############################################################################################################################

Rscript "${ScriptDir}"/R/7.WGCNA.ModuleMembership.R "$Net_file" "$Expr_file" "$Pheno_file" "$Trait" "$Categorical_trait" "$Use_lm" "$Covariates_num" \
												"$Covariates_cat" "$GS_legend_pvalue" "$GS_label_pvalue" "$Adjusted_pvalue_method" "$modules" "$SoftPow" "$out_prefix"