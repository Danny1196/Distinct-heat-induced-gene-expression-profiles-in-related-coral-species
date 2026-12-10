#####DESEQ2
BiocManager::install("WGCNA", force = TRUE)
install.packages("WGCNA")   # WGCNA is available on CRAN
library(tidyverse)
library(DESeq2)
library(dplyr)
library(vctrs)
library(tidyr)
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/amil/DESeq2")

##Day 3 comparisons.

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Amil_AllCountsNH.tab"  # Use the actual file name and extension
all_data_ad3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_ad3
colnames(all_data_ad3)
columns_to_remove <- c("Amil.C3.1", "Amil.C1.1", "Amil.C1.2", "Amil.C1.3", "Amil.C1.4", "Amil.CX.2", "Amil.CX.3", "Amil.CX.4", "Amil.CX.5", "Amil.CX.6", "Amil.CX.1", "Amil.H1.1", "Amil.H1.2", "Amil.H1.3", "Amil.H1.4", "Amil.H1.5", "Amil.HX.2", "Amil.HX.3", "Amil.HX.4")
all_data_ad3 <- all_data_ad3 %>% select(-one_of(columns_to_remove))
all_data_ad3


# Use filter() to retain only the defined rows
m_a <- "TraitData-amil.csv"
mt_a <- read.csv(m_a, header = TRUE, row.names = 1)

mt_a3 = filter(mt_a, Treatment == "CD3" | Treatment == "HD3") 
mt_a3$SampleNames

counts<-all_data_ad3
nrow(counts)  ##Stayed at 40259 genes. For amil dataset. 
colnames(counts)

Heat <- mt_a3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_a3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_a3)) >= 10
dds_a3 <- dds_a3[keep,]
dds_a3
#18882 genes left. 

##calculate DESEQ
dds_a3 <- DESeq(dds_a3)
res_a3 <- results(dds_a3)
res_a3

summary(res_a3)

sum(res_a3$padj < 0.1, na.rm=TRUE)
##17 genes up regulated, 37 downregulated. 

data_a3 <- data.frame(res_a3)
head(data_a3)

data_a3 <- data_a3 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_a3)

top <- 54

top_genes_amil3 <- bind_rows(
  data_a3 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
  data_a3 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top)
)

write.table(top_genes_amil3, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Amil_Day3TopH.txt")

##Gach Day 3
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/gach/DESeq2")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Gach_allcounts.tab"  # Use the actual file name and extension
all_data_gc3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_gc3
colnames(all_data_gc3)
columns_to_remove <- c("Gach.C3.3","Gach.C3.4", "Gach.H1.6", "Gach.C1.7", "Gach.C1.1",   "Gach.C1.2",   "Gach.C1.3",   "Gach.C1.4",   "Gach.C1.5",  
                       "Gach.C1.6", "Gach.CX.1",   "Gach.CX.2",   "Gach.CX.3",   "Gach.CX.4" , 
                        "Gach.CX.5",   "Gach.CX.6",   "Gach.CX.7" ,  "Gach.H1.1",   "Gach.H1.2",  
                       "Gach.H1.3",   "Gach.H1.4",   "Gach.H1.5",   "Gach.H1.7",   "Gach.H1.8",  
                       "Gach.H1.9",    "Gach.H3.4.a",
                       "Gach.H3.4.b", "Gach.HX.1",   "Gach.HX.2",  
                       "Gach.HX.3",   "Gach.HX.4",   "Gach.HX.5", "Gach.C3.2"   )
all_data_gc3 <- all_data_gc3 %>% select(-one_of(columns_to_remove))
all_data_gc3
colnames(all_data_gc3)


# Use filter() to retain only the defined rows
m <- "TraitData-gach.csv"
mt_gc <- read.csv(m, header = TRUE, row.names = 1)

mt_gc$SampleNames

mt_gc <- mt_gc %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mta

mt_gc3 = filter(mt_gc, Treatment == "CD3" | Treatment == "HD3") 
mt_gc3$SampleNames

counts<-all_data_gc3
nrow(counts)  ##Stayed at 23798 genes. For gach dataset. 
colnames(counts)

Heat <- mt_gc3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gc3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gc3)) >= 10
dds_gc3 <- dds_gc3[keep,]
dds_gc3
##14202 genes left

## Check the size factors
sizeFactors(dds_gc3)
colSums(counts(dds_gc3))
colSums(counts(dds_gc3, normalized=T))
plotDispEsts(dds_gc3)

##calculate DESEQ
dds_gc3 <- DESeq(dds_gc3)
res_gc3 <- results(dds_gc3)
res_gc3

summary(res_gc3)
##No up or down regulated genes for this species and treatment. 

##Gast Day 3
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/gast/DESeq2")
##keep in mind the very small sample size in this comparison. 

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Gast_AllCountsNH.tab"  # Use the actual file name and extension
all_data_gs3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_gs3
colnames(all_data_gs3)
columns_to_remove <- c( "Gast.C1.1", "Gast.C1.2", "Gast.C1.3", "Gast.CX.1", "Gast.CX.2" , "Gast.H1.1", "Gast.H1.2",
                        "Gast.H1.3", "Gast.HX.1", "Gast.C3.1", "Gast.C3.2", "Gast.H3.2")
all_data_gs3 <- all_data_gs3 %>% select(-one_of(columns_to_remove))
all_data_gs3
colnames(all_data_gs3)

# Use filter() to retain only the defined rows
m_gs <- "TraitData-gast.csv"
mt_gs <- read.csv(m_gs, header = TRUE, row.names = 1)

mt_gs <- mt_gs %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_gs3 = filter(mt_gs, Treatment == "CD3" | Treatment == "HD3") 
mt_gs3$SampleNames

counts<-all_data_gs3
nrow(counts)  ##Stayed at 22769 genes. For gast dataset. 

Heat <- mt_gs3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gs3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gs3)) >= 10
dds_gs3 <- dds_gs3[keep,]
dds_gs3
##10290 genes left 

## Check the size factors
sizeFactors(dds_gs3)
colSums(counts(dds_gs3))
colSums(counts(dds_gs3, normalized=T))
plotDispEsts(dds_gs3)


##calculate DESEQ
dds_gs3 <- DESeq(dds_gs3)
res_gs3 <- results(dds_gs3)

summary(res_gs3)
##No sig result detected. 

##Gcol Day 3
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/gcol/DESeq2")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Gcol_AllCountsNH.tab"  # Use the actual file name and extension
all_data_go3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_go3
colnames(all_data_go3)
columns_to_remove <- c("Gcol.H1.1", "Gcol.H1.2", "Gcol.H1.3", "Gcol.H1.4", "Gcol.H1.5",
                       "Gcol.HX.1", "Gcol.HX.2", "Gcol.HX.3", "Gcol.HX.4", "Gcol.C1.1", "Gcol.C1.2", "Gcol.C1.3", "Gcol.C1.4", "Gcol.CX.1", "Gcol.CX.2", "Gcol.CX.4", "Gcol.CX.5", "Gcol.CX.6")
all_data_go3 <- all_data_go3 %>% select(-one_of(columns_to_remove))
all_data_go3
colnames(all_data_go3)

# Use filter() to retain only the defined rows
m_go <- "TraitData-gcol.csv"
mt_go <- read.csv(m_go, header = TRUE, row.names = 1)

mt_go <- mt_go %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_go3 = filter(mt_go, Treatment == "CD3" | Treatment == "HD3") 
mt_go3$SampleNames

counts<-all_data_go3
nrow(counts)  ##Stayed at 32590 genes. For amil dataset. 

Heat <- mt_go3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_go3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_go3)) >= 10
dds_go3 <- dds_go3[keep,]
dds_go3
##16826 genes left

## Check the size factors
sizeFactors(dds_go3)
colSums(counts(dds_go3))
colSums(counts(dds_go3, normalized=T))
plotDispEsts(dds_go3)


##calculate DESEQ
dds_go3 <- DESeq(dds_go3)
res_go3 <- results(dds_go3)

summary(res_go3)
##23 genes upregulated and 64 genes down regulated. 

data_go3 <- data.frame(res_go3)
head(data_go3)

data_go3 <- data_go3 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data)

top <- 87

top_genes_gcol3 <- bind_rows(
  data_go3 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
  data_go3 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top)
)

write.table(top_genes_gcol3, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Gcol_Day3TopH.txt")

##Maqe Day 3
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/maqe/DESeq2")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Maqe_AllCountsNH.tab"  # Use the actual file name and extension
all_data <- read.table(file_name, header = TRUE, row.names = 1)
all_data
colnames(all_data)
columns_to_remove <- c("Maqe.C1.1", "Maqe.C1.2", "Maqe.C1.3", "Maqe.C1.4", "Maqe.C1.5", "Maqe.C1.6",
                        "Maqe.C1.7", "Maqe.C1.8", "Maqe.CX.1", "Maqe.CX.2",
                        "Maqe.CX.3", "Maqe.CX.4", "Maqe.CX.5", "Maqe.CX.6", "Maqe.CX.7", "Maqe.CX.8", "Maqe.H1.1", "Maqe.H1.2", "Maqe.H1.3",
                       "Maqe.H1.4", "Maqe.H1.5", "Maqe.H1.6", "Maqe.H1.7", "Maqe.HX.1", "Maqe.HX.2",
                       "Maqe.HX.3", "Maqe.HX.4", "Maqe.HX.5", "Maqe.HX.6", "Maqe.HX.7", "Maqe.HX.8", "Maqe.C3.5")
                     
all_data <- all_data %>% select(-one_of(columns_to_remove))
all_data
colnames(all_data)

# Use filter() to retain only the defined rows
m <- "TraitData-maqe.csv"
meta <- read.csv(m, header = TRUE, row.names = 1)

meta

meta <- meta %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

meta

meta_D3 = filter(meta, Treatment == "CD3" | Treatment == "HD3") 
meta_D3$SampleNames

counts<-all_data
nrow(counts)  ##Stayed at 26102 genes. For maqe dataset. 

Heat <- meta_D3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_m3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_m3)) >= 10
dds_m3 <- dds_m3[keep,]
dds_m3
#down to 18529

##calculate DESEQ
dds_m3 <- DESeq(dds_m3)
res_m3 <- results(dds_m3)
res_m3

data_m3 <- data.frame(res_m3)
head(data_m3)

summary(res_m3)
##1 gene upregulated and 34 downregulated 

data_m3 <- data_m3 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_m3)

top <- 35

top_genes_maqe3 <- bind_rows(
  data_m3 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
  data_m3 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top)
)

write.table(top_genes_maqe3, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Maqe_Day3TopH.txt")

##Plob Day 3
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/plob/DESeq2")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Plob_AllCountsNH.tab"  # Use the actual file name and extension
all_data <- read.table(file_name, header = TRUE, row.names = 1)
all_data
colnames(all_data)
columns_to_remove <- c( "Plob.C1.1", "Plob.C1.2", "Plob.C1.3","Plob.CX.1", "Plob.CX.2",
                         "Plob.CX.3", "Plob.CX.4", "Plob.CX.5", "Plob.CX.6" , "Plob.H1.1", "Plob.H1.2",
                         "Plob.H1.3", "Plob.H1.4", "Plob.H1.5", "Plob.H1.6", "Plob.H1.7", "Plob.HX.1", "Plob.C3.5", "Plob.HX.2", "Plob.HX.3", "Plob.CX.5")

all_data <- all_data %>% select(-one_of(columns_to_remove))
all_data
colnames(all_data)


# Use filter() to retain only the defined rows
m <- "TraitData-plob.csv"
meta <- read.csv(m, header = TRUE, row.names = 1)

meta

meta <- meta %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

meta

meta_D3 = filter(meta, Treatment == "CD3" | Treatment == "HD3") 
meta_D3$SampleNames

counts<-all_data
nrow(counts)  ##Stayed at 22332 genes. For amil dataset. 

Heat <- meta_D3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_plob3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_plob3)) >= 10
dds_plob3 <- dds_plob3[keep,]
dds_plob3
##down to 13031 genes

##calculate DESEQ
dds_plob3 <- DESeq(dds_plob3)
res_plob3 <- results(dds_plob3)
res_plob3
summary(res_plob3)
##No up or down regulated genes in Plob

##Overall only differential expression seen in Gcol, Maqe, and Amil. 

library(pheatmap)
###Updated Pheatmaps 
##Gcol
vst_g3 <- vst(dds_go3)
sig <- data_go3 %>% filter(padj < 0.1)
mat <- assay(vst_g3)[rownames(sig), ]
mt_go3$Treatment_Thermal <- factor(mt_go3$Treatment_Thermal, levels = c("Control", "Heat"))
mat_g3 <- mat[, order(mt_go3$Treatment_Thermal)]
con_g3 <- mt_go3[order(mt_go3$Treatment_Thermal), ]


pheatmap(
  mat_g3,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = FALSE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)

##Amil
vst_a3 <- vst(dds_a3)
sig <- data_a3 %>% filter(padj < 0.1)
mat <- assay(vst_a3)[rownames(sig), ]
mt_a3$Treatment_Thermal <- factor(mt_a3$Treatment_Thermal, levels = c("Control", "Heat"))
mat_a3 <- mat[, order(mt_a3$Treatment_Thermal)]
con_a3 <- mt_a3[order(mt_a3$Treatment_Thermal), ]


pheatmap(
  mat_a3,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = FALSE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)

##Maqe
vst_m3 <- vst(dds_m3)
sig <- data_m3 %>% filter(padj < 0.1)
mat <- assay(vst_m3)[rownames(sig), ]
meta_D3$Treatment_Thermal <- factor(meta_D3$Treatment_Thermal, levels = c("Control", "Heat"))
mat_m3 <- mat[, order(meta_D3$Treatment_Thermal)]
con_m3 <- meta_D3[order(meta_D3$Treatment_Thermal), ]


pheatmap(
  mat_m3,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = FALSE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)

##GO MWU

##Amil
##load top gene files 
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Ind-DEG-Ann-Code/Day3")

data_a3 <- rownames_to_column(data_a3, var = "rownames")

##Functional enrichment prep - defining sig orthos as those with padj <0.1
a3_iso_pad <- data.frame(rownames = data_a3$rownames, padj = data_a3$padj)
a3_iso_pad$padj[is.na(a3_iso_pad$padj)] <- 1
a3_iso_pad$mwu_measure <- ifelse(a3_iso_pad$padj < 0.1, 1, 0)

sum(a3_iso_pad$mwu_measure == 1)
##exact result from deseq

##Need to extract just columns 3 and 4 now
a3_input <- a3_iso_pad[, c("rownames", "mwu_measure")]

write.csv(a3_input, "a3_input.csv", row.names = FALSE) ##Make sure to take off 1st column with numbers 

##Need to convert orthologs to species specific gene-ids or isotigs to annotate to go terms 
##Need to also only extract geneid and logfoldchange values for input file

##Have to convert Rstudio tables into txt format 


# Edit these to match your data file names: 
input="a3_input.csv" # two columns of comma-separated values: gene id, continuous measure of significance. To perform standard GO enrichment analysis based on Fisher's exact test, use binary measure (0 or 1, i.e., either sgnificant or not).
goAnnotations="amil_iso2go.tab" # two-column, tab-delimited, one line per gene, multiple GO terms separated by semicolon. If you have multiple lines per gene, use nrify_GOtable.pl prior to running this script.
goDatabase="go.obo" # download from http://www.geneontology.org/GO.downloads.ontology.shtml
#goDivision="MF" # either MF, or BP, or CC
source("gomwu.functions.R")

# ------------- Calculating stats
# It might take a few minutes for MF and BP. Do not rerun it if you just want to replot the data with different cutoffs, go straight to gomwuPlot. If you change any of the numeric values below, delete the files that were generated in previos runs first.

library(ape)

goDivision = "MF"
goDivision2="BP"
goDivision3="CC"

##For amil d3

summary(a3_input)
input
gomwuStats(input, goDatabase, goAnnotations, goDivision,  perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant goterms
gomwuStats(input, goDatabase, goAnnotations, goDivision2, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant goterms
gomwuStats(input, goDatabase, goAnnotations, goDivision3, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant go terms. 


##For Gcol 
##load top gene files 
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Ind-DEG-Ann-Code/Day3")

data_go3 <- rownames_to_column(data_go3, var = "rownames")

##Functional enrichment prep - defining sig orthos as those with padj <0.1
g3_iso_pad <- data.frame(rownames = data_go3$rownames, padj = data_go3$padj)
g3_iso_pad$padj[is.na(g3_iso_pad$padj)] <- 1
g3_iso_pad$mwu_measure <- ifelse(g3_iso_pad$padj < 0.1, 1, 0)

sum(g3_iso_pad$mwu_measure == 1)
##exact result from deseq

##Need to extract just columns 3 and 4 now
g3_input <- g3_iso_pad[, c("rownames", "mwu_measure")]

write.csv(g3_input, "g3_input.csv", row.names = FALSE) ##Make sure to take off 1st column with numbers 

##Need to convert orthologs to species specific gene-ids or isotigs to annotate to go terms 
##Need to also only extract geneid and logfoldchange values for input file

##Have to convert Rstudio tables into txt format 


# Edit these to match your data file names: 
input="g3_input.csv" # two columns of comma-separated values: gene id, continuous measure of significance. To perform standard GO enrichment analysis based on Fisher's exact test, use binary measure (0 or 1, i.e., either sgnificant or not).
goAnnotations="gcol_iso2go.tab" # two-column, tab-delimited, one line per gene, multiple GO terms separated by semicolon. If you have multiple lines per gene, use nrify_GOtable.pl prior to running this script.
goDatabase="go.obo" # download from http://www.geneontology.org/GO.downloads.ontology.shtml
#goDivision="MF" # either MF, or BP, or CC
source("gomwu.functions.R")

# ------------- Calculating stats
# It might take a few minutes for MF and BP. Do not rerun it if you just want to replot the data with different cutoffs, go straight to gomwuPlot. If you change any of the numeric values below, delete the files that were generated in previos runs first.

library(ape)

goDivision = "MF"
goDivision2="BP"
goDivision3="CC"

##For gcol d3

summary(g3_input)

gomwuStats(input, goDatabase, goAnnotations, goDivision,  perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant goterms
gomwuStats(input, goDatabase, goAnnotations, goDivision2, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##BP results done on HPC - check accompanying code script 
##No significant goterms 
gomwuStats(input, goDatabase, goAnnotations, goDivision3, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant go terms. 

##Maqe 
##load top gene files 
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Ind-DEG-Ann-Code/Day3")

data_m3 <- rownames_to_column(data_m3, var = "rownames")

##Functional enrichment prep - defining sig orthos as those with padj <0.1
m3_iso_pad <- data.frame(rownames = data_m3$rownames, padj = data_m3$padj)
m3_iso_pad$padj[is.na(m3_iso_pad$padj)] <- 1
m3_iso_pad$mwu_measure <- ifelse(m3_iso_pad$padj < 0.1, 1, 0)

sum(m3_iso_pad$mwu_measure == 1)
##exact result from deseq

##Need to extract just columns 3 and 4 now
m3_input <- m3_iso_pad[, c("rownames", "mwu_measure")]

write.csv(m3_input, "m3_input.csv", row.names = FALSE) ##Make sure to take off 1st column with numbers 

##Need to convert orthologs to species specific gene-ids or isotigs to annotate to go terms 
##Need to also only extract geneid and logfoldchange values for input file

##Have to convert Rstudio tables into txt format 


# Edit these to match your data file names: 
input="m3_input.csv" # two columns of comma-separated values: gene id, continuous measure of significance. To perform standard GO enrichment analysis based on Fisher's exact test, use binary measure (0 or 1, i.e., either sgnificant or not).
goAnnotations="maqe_iso2go.tab" # two-column, tab-delimited, one line per gene, multiple GO terms separated by semicolon. If you have multiple lines per gene, use nrify_GOtable.pl prior to running this script.
goDatabase="go.obo" # download from http://www.geneontology.org/GO.downloads.ontology.shtml
#goDivision="MF" # either MF, or BP, or CC
source("gomwu.functions.R")

# ------------- Calculating stats
# It might take a few minutes for MF and BP. Do not rerun it if you just want to replot the data with different cutoffs, go straight to gomwuPlot. If you change any of the numeric values below, delete the files that were generated in previos runs first.

library(ape)

goDivision = "MF"
goDivision2="BP"
goDivision3="CC"

##For maqe d3

summary(m3_input)

gomwuStats(input, goDatabase, goAnnotations, goDivision,  perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##2 significant goterms
gomwuStats(input, goDatabase, goAnnotations, goDivision2, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##BP results done on HPC - check accompanying code script 
##3 significant go terms 
gomwuStats(input, goDatabase, goAnnotations, goDivision3, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##7 significant go terms. 


###Using man whit test or continous data 
##Amil
##load top gene files 
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Ind-DEG-Ann-Code/Day3")

data_a3 <- rownames_to_column(data_a3, var = "rownames")

##Functional enrichment prep - defining sig orthos as those with padj <0.1
a3_pval<- data.frame(rownames = data_a3$rownames, padj = data_a3$padj)
a3_pval$mwu_measure <- -log10(data_a3$pvalue) * sign(data_a3$log2FoldChange)


##Need to extract just columns 3 and 4 now
a3_input_man <- a3_pval[, c("rownames", "mwu_measure")]

write.csv(a3_input_man, "a3_input_man.csv", row.names = FALSE) ##Make sure to take off 1st column with numbers 

##Need to convert orthologs to species specific gene-ids or isotigs to annotate to go terms 
##Need to also only extract geneid and logfoldchange values for input file

##Have to convert Rstudio tables into txt format 


# Edit these to match your data file names: 
input="a3_input_man.csv" # two columns of comma-separated values: gene id, continuous measure of significance. To perform standard GO enrichment analysis based on Fisher's exact test, use binary measure (0 or 1, i.e., either sgnificant or not).
goAnnotations="amil_iso2go.tab" # two-column, tab-delimited, one line per gene, multiple GO terms separated by semicolon. If you have multiple lines per gene, use nrify_GOtable.pl prior to running this script.
goDatabase="go.obo" # download from http://www.geneontology.org/GO.downloads.ontology.shtml
#goDivision="MF" # either MF, or BP, or CC
source("gomwu.functions.R")

# ------------- Calculating stats
# It might take a few minutes for MF and BP. Do not rerun it if you just want to replot the data with different cutoffs, go straight to gomwuPlot. If you change any of the numeric values below, delete the files that were generated in previos runs first.

library(ape)

goDivision = "MF"
goDivision2="BP"
goDivision3="CC"

##For amil d3

summary(a3_input_man)
input
gomwuStats(input, goDatabase, goAnnotations, goDivision,  perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant goterms w/man whit approach
gomwuStats(input, goDatabase, goAnnotations, goDivision2, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant goterms w man whit approach
gomwuStats(input, goDatabase, goAnnotations, goDivision3, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant go term w/man whit approach 

##No siginifcant goterms 

##For Gcol 
##load top gene files 
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Ind-DEG-Ann-Code/Day3")

data_go3 <- rownames_to_column(data_go3, var = "rownames")

##Functional enrichment prep - defining sig orthos as those with padj <0.1
go3_pval<- data.frame(rownames = data_go3$rownames, padj = data_go3$padj)
go3_pval$mwu_measure <- -log10(data_go3$pvalue) * sign(data_go3$log2FoldChange)


##Need to extract just columns 3 and 4 now
g3_input_man <- go3_pval[, c("rownames", "mwu_measure")]

write.csv(g3_input_man, "g3_input_man.csv", row.names = FALSE) ##Make sure to take off 1st column with numbers 

##Need to convert orthologs to species specific gene-ids or isotigs to annotate to go terms 
##Need to also only extract geneid and logfoldchange values for input file

##Have to convert Rstudio tables into txt format 


# Edit these to match your data file names: 
input="g3_input_man.csv" # two columns of comma-separated values: gene id, continuous measure of significance. To perform standard GO enrichment analysis based on Fisher's exact test, use binary measure (0 or 1, i.e., either sgnificant or not).
goAnnotations="gcol_iso2go.tab" # two-column, tab-delimited, one line per gene, multiple GO terms separated by semicolon. If you have multiple lines per gene, use nrify_GOtable.pl prior to running this script.
goDatabase="go.obo" # download from http://www.geneontology.org/GO.downloads.ontology.shtml
#goDivision="MF" # either MF, or BP, or CC
source("gomwu.functions.R")

# ------------- Calculating stats
# It might take a few minutes for MF and BP. Do not rerun it if you just want to replot the data with different cutoffs, go straight to gomwuPlot. If you change any of the numeric values below, delete the files that were generated in previos runs first.

library(ape)

goDivision = "MF"
goDivision2="BP"
goDivision3="CC"

##For gcol d3

summary(g3_input_man)

gomwuStats(input, goDatabase, goAnnotations, goDivision,  perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##3 GOterms with manwhit method 
gomwuStats(input, goDatabase, goAnnotations, goDivision2, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##BP results done on HPC - check accompanying code script 
##6 significant goterms with manwhit method 
gomwuStats(input, goDatabase, goAnnotations, goDivision3, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##2 GOterms with manwhit method 


quartz()
results=gomwuPlot(input,goAnnotations,goDivision,
                  absValue=-log(0.05,10),  # genes with the measure value exceeding this will be counted as "good genes". This setting is for signed log-pvalues. Specify absValue=0.001 if you are doing Fisher's exact test for standard GO enrichment or analyzing a WGCNA module (all non-zero genes = "good genes").
                  #	absValue=1, # un-remark this if you are using log2-fold changes
                  level1=0.1, # FDR threshold for plotting. Specify level1=1 to plot all GO categories containing genes exceeding the absValue.
                  level2=0.05, # FDR cutoff to print in regular (not italic) font.
                  level3=0.01, # FDR cutoff to print in large bold font.
                  txtsize=1.2,    # decrease to fit more on one page, or increase (after rescaling the plot so the tree fits the text) for better "word cloud" effect
                  treeHeight=0.5, # height of the hierarchical clustering tree
                  colors=c("dodgerblue2","firebrick1","skyblue2","lightcoral") # these are default colors, un-remar and change if needed
)

quartz()
results2=gomwuPlot(input,goAnnotations,goDivision2,
                  absValue=-log(0.05,10),  # genes with the measure value exceeding this will be counted as "good genes". This setting is for signed log-pvalues. Specify absValue=0.001 if you are doing Fisher's exact test for standard GO enrichment or analyzing a WGCNA module (all non-zero genes = "good genes").
                  #	absValue=1, # un-remark this if you are using log2-fold changes
                  level1=0.1, # FDR threshold for plotting. Specify level1=1 to plot all GO categories containing genes exceeding the absValue.
                  level2=0.05, # FDR cutoff to print in regular (not italic) font.
                  level3=0.01, # FDR cutoff to print in large bold font.
                  txtsize=1.2,    # decrease to fit more on one page, or increase (after rescaling the plot so the tree fits the text) for better "word cloud" effect
                  treeHeight=0.5, # height of the hierarchical clustering tree
                  colors=c("dodgerblue2","firebrick1","skyblue2","lightcoral") # these are default colors, un-remar and change if needed
)

quartz()
results3=gomwuPlot(input,goAnnotations,goDivision3,
                  absValue=-log(0.05,10),  # genes with the measure value exceeding this will be counted as "good genes". This setting is for signed log-pvalues. Specify absValue=0.001 if you are doing Fisher's exact test for standard GO enrichment or analyzing a WGCNA module (all non-zero genes = "good genes").
                  #	absValue=1, # un-remark this if you are using log2-fold changes
                  level1=0.1, # FDR threshold for plotting. Specify level1=1 to plot all GO categories containing genes exceeding the absValue.
                  level2=0.05, # FDR cutoff to print in regular (not italic) font.
                  level3=0.01, # FDR cutoff to print in large bold font.
                  txtsize=1.2,    # decrease to fit more on one page, or increase (after rescaling the plot so the tree fits the text) for better "word cloud" effect
                  treeHeight=0.5, # height of the hierarchical clustering tree
                  colors=c("dodgerblue2","firebrick1","skyblue2","lightcoral") # these are default colors, un-remar and change if needed
)


##Maqe 
##load top gene files 
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Ind-DEG-Ann-Code/Day3")

data_m3 <- rownames_to_column(data_m3, var = "rownames")

m3_pval<- data.frame(rownames = data_m3$rownames, padj = data_m3$padj)
m3_pval$mwu_measure <- -log10(data_m3$pvalue) * sign(data_m3$log2FoldChange)


##Need to extract just columns 3 and 4 now
m3_input_man <- m3_pval[, c("rownames", "mwu_measure")]

write.csv(m3_input_man, "m3_input_man.csv", row.names = FALSE) ##Make sure to take off 1st column with numbers 

##Need to convert orthologs to species specific gene-ids or isotigs to annotate to go terms 
##Need to also only extract geneid and logfoldchange values for input file

##Have to convert Rstudio tables into txt format 


# Edit these to match your data file names: 
input="m3_input_man.csv" # two columns of comma-separated values: gene id, continuous measure of significance. To perform standard GO enrichment analysis based on Fisher's exact test, use binary measure (0 or 1, i.e., either sgnificant or not).
goAnnotations="maqe_iso2go.tab" # two-column, tab-delimited, one line per gene, multiple GO terms separated by semicolon. If you have multiple lines per gene, use nrify_GOtable.pl prior to running this script.
goDatabase="go.obo" # download from http://www.geneontology.org/GO.downloads.ontology.shtml
#goDivision="MF" # either MF, or BP, or CC
source("gomwu.functions.R")

# ------------- Calculating stats
# It might take a few minutes for MF and BP. Do not rerun it if you just want to replot the data with different cutoffs, go straight to gomwuPlot. If you change any of the numeric values below, delete the files that were generated in previos runs first.

library(ape)

goDivision = "MF"
goDivision2="BP"
goDivision3="CC"

##For maqe d3

summary(m3_input_man)

gomwuStats(input, goDatabase, goAnnotations, goDivision,  perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##2 significant goterms w/manwhit method
gomwuStats(input, goDatabase, goAnnotations, goDivision2, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##BP results done on HPC - check accompanying code script 
##3 significant go terms w/manwhit method
gomwuStats(input, goDatabase, goAnnotations, goDivision3, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##10 significant go terms w/manwhit method

results=gomwuPlot(input,goAnnotations,goDivision,
                  absValue=-log(0.05,10),  # genes with the measure value exceeding this will be counted as "good genes". This setting is for signed log-pvalues. Specify absValue=0.001 if you are doing Fisher's exact test for standard GO enrichment or analyzing a WGCNA module (all non-zero genes = "good genes").
                  #	absValue=1, # un-remark this if you are using log2-fold changes
                  level1=0.1, # FDR threshold for plotting. Specify level1=1 to plot all GO categories containing genes exceeding the absValue.
                  level2=0.05, # FDR cutoff to print in regular (not italic) font.
                  level3=0.01, # FDR cutoff to print in large bold font.
                  txtsize=1.2,    # decrease to fit more on one page, or increase (after rescaling the plot so the tree fits the text) for better "word cloud" effect
                  treeHeight=0.5, # height of the hierarchical clustering tree
                  colors=c("dodgerblue2","firebrick1","skyblue2","lightcoral") # these are default colors, un-remar and change if needed
)

quartz()
results2=gomwuPlot(input,goAnnotations,goDivision2,
                   absValue=-log(0.05,10),  # genes with the measure value exceeding this will be counted as "good genes". This setting is for signed log-pvalues. Specify absValue=0.001 if you are doing Fisher's exact test for standard GO enrichment or analyzing a WGCNA module (all non-zero genes = "good genes").
                   #	absValue=1, # un-remark this if you are using log2-fold changes
                   level1=0.1, # FDR threshold for plotting. Specify level1=1 to plot all GO categories containing genes exceeding the absValue.
                   level2=0.05, # FDR cutoff to print in regular (not italic) font.
                   level3=0.01, # FDR cutoff to print in large bold font.
                   txtsize=1.2,    # decrease to fit more on one page, or increase (after rescaling the plot so the tree fits the text) for better "word cloud" effect
                   treeHeight=0.5, # height of the hierarchical clustering tree
                   colors=c("dodgerblue2","firebrick1","skyblue2","lightcoral") # these are default colors, un-remar and change if needed
)

quartz()
results3=gomwuPlot(input,goAnnotations,goDivision3,
                   absValue=-log(0.05,10),  # genes with the measure value exceeding this will be counted as "good genes". This setting is for signed log-pvalues. Specify absValue=0.001 if you are doing Fisher's exact test for standard GO enrichment or analyzing a WGCNA module (all non-zero genes = "good genes").
                   #	absValue=1, # un-remark this if you are using log2-fold changes
                   level1=0.1, # FDR threshold for plotting. Specify level1=1 to plot all GO categories containing genes exceeding the absValue.
                   level2=0.05, # FDR cutoff to print in regular (not italic) font.
                   level3=0.01, # FDR cutoff to print in large bold font.
                   txtsize=1.2,    # decrease to fit more on one page, or increase (after rescaling the plot so the tree fits the text) for better "word cloud" effect
                   treeHeight=0.5, # height of the hierarchical clustering tree
                   colors=c("dodgerblue2","firebrick1","skyblue2","lightcoral") # these are default colors, un-remar and change if needed
)

