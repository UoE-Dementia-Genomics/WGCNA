arguments <- commandArgs(T)

net_file <- trimws(arguments[1])
expr_file <- trimws(arguments[2])
pheno_file <- trimws(arguments[3])
trait <- trimws(arguments[4])
categorical_trait <- trimws(arguments[5])
use_lm <- trimws(arguments[6])
covariates_num <- trimws(arguments[7])
covariates_cat <- trimws(arguments[8])
GS_legend_pvalue <- as.numeric(trimws(arguments[9]))
GS_label_pvalue <- as.numeric(trimws(arguments[10]))
adjusted_pvalue_method <- trimws(arguments[11])
modules <- trimws(arguments[12])
softPow <- as.numeric(trimws(arguments[13]))
out_prefix <- trimws(arguments[14])

message("Input arguments")
message("      Network file: ", net_file)
message("      Expression file: ", expr_file)
message("      Metadata file: ", pheno_file)
message("      Trait variable: ", trait)
message("      Is trait categorical? ", categorical_trait)
message("      Use linear regression (lm) for GS? ", use_lm)
message("      Categorical cofounders: ", covariates_cat)
message("      Numeric cofounders: ", covariates_num)
message("      Gene Significance P-value threshold used for coloring genes in the scatter plot: ", GS_legend_pvalue)
message("      Gene Significance P-value threshold used for labeling genes in the scatter plot: ", GS_label_pvalue)
message("      Adjusted P-value method: ", adjusted_pvalue_method)
message("      Analysis modules: ", modules)
message("      Soft threshold power: ", softPow)
message("      Output files prefix: ", out_prefix)
message("#####################################################################################################")
message("")
message("Loading required packages...")
suppressPackageStartupMessages({
  library(WGCNA)
  library(stringr)
  library(funr)
})
message("")
source(paste0(dirname(sys.script()), "/WGCNA.ModuleMembership.Function.R"))
##################################################################################################

message("Reading inputs...")

net <- readRDS(net_file)
pheno <- read.csv(pheno_file, row.names = 1, stringsAsFactors = F)
if (str_ends(expr_file, pattern = ".rds")) {
  expr <- readRDS(expr_file)
} else {
  expr <- read.table(file = expr_file, stringsAsFactors = F, header = T, row.names = 1, check.names = F)
}

if (!identical(names(net$colors), rownames(expr))) {
  warning("CpG/gene IDs in network and beta files are not match. It will be matched using shared CpGs...")
  index <- intersect(names(net$colors), rownames(expr))
  expr <- expr[index, ]
  net$colors <- net$colors[index]
}
if (!identical(colnames(expr), rownames(pheno))) {
  warning("Sample IDs in phenotype and beta files are not match. It will be matched using shared samples...")
  index <- intersect(colnames(expr), rownames(pheno))
  expr <- expr[, index]
  pheno <- pheno[index, ]
}

if (!(trait %in% colnames(pheno))) {
  stop("Cannot find trait variable (", trait, ") in metadata!")
}

categorical_trait <- ifelse(tolower(categorical_trait) == "yes", TRUE, FALSE)
use_lm <- ifelse(tolower(use_lm) == "yes", TRUE, FALSE)

if (covariates_num == "" || tolower(covariates_num) == "na") {
  covariates_num <- character(0)
} else {
  covariates_num <- trimws(str_split_1(covariates_num, pattern = ","))
}

if (covariates_cat == "" || tolower(covariates_cat) == "na") {
  covariates_cat <- character(0)
} else {
  covariates_cat <- trimws(str_split_1(covariates_cat, pattern = ","))
}

if (tolower(modules) == "all") {
  modules <- unique(net$colors)
} else {
  modules <- trimws(str_split_1(modules, pattern = ","))
}
message("")
#################################################################
message("Running the analysis...")
message("")
out_dir <- dirname(out_prefix)
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = T)
}

for (v in covariates_cat) {
  pheno[, v] <- as.factor(pheno[, v])
}

for (v in covariates_num) {
  pheno[, v] <- as.numeric(pheno[, v])
}

all_covariates <- c(covariates_num, covariates_cat)
if (length(all_covariates) == 0) {
  all_covariates <- NA
}

MM <- Module.Membership.Plot(
  net.colors = net$colors,
  expr.mat = expr,
  metadata = pheno,
  trait = trait,
  categorical.trait = categorical_trait,
  use.lm = use_lm,
  cofounders = all_covariates,
  modules = modules,
  legend_GS_pval = GS_legend_pvalue,
  label_GS_pval = GS_label_pvalue,
  p.adjust.method = adjusted_pvalue_method,
  soft.power = softPow
)

message("")
message("Saving the results...")
for (m in modules) {
  tiff(filename = paste0(out_prefix, ".", m, ".MM_vs_GS.Plot.tif"), width = 8, height = 8, units = "in", res = 300)
  print(MM$Plots[[m]])
  graphics.off()
  write.csv(MM$Data[[m]], file = paste0(out_prefix, ".", m, ".MM.GS.csv"), row.names = F)
}
write.csv(MM$Cor.test, file = paste0(out_prefix, ".", "MM_vs_GS.csv"), row.names = F)