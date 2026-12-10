library(ggplot2)
library(dplyr)
library(DESeq2)
library(tidyverse)
library(factoextra)
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis")

file_name <- "orthos_matrix.txt"  # Use the actual file name and extension
file_name

all_data <- read.table(file_name, header = TRUE, row.names = 1)
all_data

ncol(all_data)

##Samples to be removed
columns_to_remove_a <- c( "Gast.HX.2", 
                          "Gach.C3.3",  "Amil.C3.1", "Amil.HX.1", "Gast.C3.2", "Gast.H3.2", 
                          "Gach.C3.2", "Gach.H1.6", "Gcol.C1.1", "Gcol.CX.3", "Maqe.C3.5", "Maqe.CX.8", 
                          "Plob.CX.5", "Plob.H1.2", "Plob.HX.1", "Plob.C3.5", "Maqe.HX.1")


##for full data set
all_data <- dplyr::select(all_data, -dplyr::any_of(columns_to_remove_a))

length(all_data)
#all_data <- all_data %>% select(-one_of(columns_to_remove))

head(all_data)
length(all_data[,1]) # 7180 orthologs when using all_seq2ortho.tsv
names(all_data)
##removed samples.

m <- "TraitData-batch1.csv"
meta <- read.csv(m, header = TRUE, row.names = 1)

meta
##Need to change the SamplesNames from Sp-D-Num to Sp.D.Num

meta <- meta %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

sort(meta$SampleNames)

##for control meta
#meta$Day
#mt_control = filter(meta, ThermalTreatment == "C")
#mt_control_d17 = filter(mt_control, Day == "17")
#alternative method. Try not filtering and see what happens.

counts<-all_data
nrow(counts)  ##7180 orthos.
colnames(counts)

##I know there are 2565 orthologs shared between the 6 ortholog files but four samples in this updated dataset got annotated to ortho2seq file that can have unique orthologs for one species and not the other. Should still capture the shared 2665 but have to remove instances where those four samples only have counts and everything else is zero'd

sample_count <- rowSums(counts > 0)
counts <- counts[sample_count > 4, ]
nrow(counts) ##Only 2565 orthos

###DESeq design with Species + Day * Heat to control for species
#full dataset
conditions <- meta
#full dataset
conditions$Heat<- factor(meta$ThermalTreatment, levels = c("C", "H"))
conditions$Species <- factor(meta$Species, levels = c("Amil", "Gach", "Gast", "Gcol", "Maqe", "Plob"))
#full dataset
conditions$Day  <- factor(meta$Day, levels = c("1", "3", "17"))

conditions <- conditions[colnames(counts), , drop = FALSE]
ncol(counts) == nrow(conditions) 


##for either baseline data structure
dds_allsp<-DESeqDataSetFromMatrix(countData=counts,colData=conditions, design = ~ Species + Heat*Day)

#keep <- rowSums(counts(dds_allsp)) >= 10
#dds_allsp <- dds_allsp[keep,]
#dds_allsp filtering does not change ortholog number

##using both terms for deseq and combat+deseq
dds_allsp <- DESeq(dds_allsp)


##make combatcounts wide format or invert rows and cols
## Perform principal component analysis (PCA)
vst_counts <- vst(dds_allsp)

vst_mat <- assay(vst_counts)

pca_df <- prcomp(t(vst_mat), center = TRUE, scale = TRUE)

t(vst_mat)
rownames(pca_df$x)
meta_aligned <- meta[match(rownames(pca_df$x), meta$SampleNames), ]


fviz_pca_ind(pca_df,
             habillage = conditions$Species,
             addEllipses = TRUE)

species_colors <- c(
  "Amil" = "grey30",
  "Gach" = "purple3",
  "Gast" = "red3",
  "Gcol" = "yellow3",
  "Maqe" = "green4",
  "Plob" = "dodgerblue"
)

fviz_pca_ind(pca_df,
             habillage = conditions$Species,
             addEllipses = TRUE,
             palette = species_colors, label = "none")
