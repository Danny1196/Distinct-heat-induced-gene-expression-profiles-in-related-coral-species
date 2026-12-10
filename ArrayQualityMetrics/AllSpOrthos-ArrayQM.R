library("arrayQualityMetrics")
library("dplyr")
library("tidyr")
library(q)

setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis")

# Ensure the file name is a character string - in this case its every sample with their respective counts 
file_name <- "orthos-counts.txt"  # Use the actual file name and extension
file_name

all_data <- read.table(file_name, header = TRUE, row.names = 1)
all_data

columns_to_remove <- c("Gcol.H3.2", "Gach.C3.3", "Gast.HX.2")
all_data <- all_data %>% select(-one_of(columns_to_remove))


# Convert the data frame to an ExpressionSet
exprs_matrix <- as.matrix(all_data)
pheno_data <- data.frame(row.names = colnames(exprs_matrix))

all <- ExpressionSet(assayData = exprs_matrix)

arrayQualityMetrics(expressionset = all,
                    outdir = "all3",
                    force = TRUE,
                    do.logtransform = FALSE)
###All outliers in ortho dataset only are outliers by array and MA plots. So they essentially have two out of three strikes and I will maintain them for WGCNA analysis. Another interesting aspect of the outliers in this dataset is that they were all samples with a lot of read depth.

