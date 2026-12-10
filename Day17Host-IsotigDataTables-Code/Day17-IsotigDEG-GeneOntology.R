#####DESEQ2
BiocManager::install("WGCNA", force = TRUE)
install.packages("WGCNA")   # WGCNA is available on CRAN
library(tidyverse)
library(DESeq2)
library(dplyr)
library(vctrs)
library(tidyr)
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/amil/DESeq2")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Amil_AllCountsNH.tab"  # Use the actual file name and extension
all_data_a17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_a17
colnames(all_data_a17)
columns_to_remove <- c("Amil.C3.1", "Amil.C1.1", "Amil.C1.2", "Amil.C1.3", "Amil.C1.4", "Amil.C3.2", "Amil.C3.3", "Amil.C3.4", "Amil.H1.1", "Amil.H1.2", "Amil.H1.3", "Amil.H1.4", "Amil.H1.5", "Amil.H3.1", "Amil.H3.2", "Amil.H3.3", "Amil.H3.4", "Amil.H3.5")
all_data_a17 <- all_data_a17 %>% select(-one_of(columns_to_remove))
all_data_a17
# Use filter() to retain only the defined rows
m_a <- "TraitData-amil.csv"
met_a <- read.csv(m_a, header = TRUE, row.names = 1)

m_a_D17 = filter(met_a, Treatment == "CD17" | Treatment == "HD17") 
m_a_D17$SampleNames

counts<-all_data_a17
nrow(counts)  ##Stayed at 40259 genes. For amil dataset. 
colnames(all_data_a17)

Heat <- m_a_D17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_a17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_a17)) >= 10
dds_a17 <- dds_a17[keep,]
dds_a17
##down to 24605 genes after filtering.

## Check the size factors
sizeFactors(dds_a17)
colSums(counts(dds_a17))
plotDispEsts(dds_a17)

##calculate DESEQ
dds_a17 <- DESeq(dds_a17)
res_a17 <- results(dds_a17)
res_a17

summary(res_a17)
sum(res_a17$padj < 0.1, na.rm=TRUE)
##up 67, down 51
data_a17 <- data.frame(res_a17)

data_a17 <- data_a17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_a17)

top <- 118

top_genes_amild17 <- bind_rows(
  data_a17 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
  data_a17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top)
)

write.table(top_genes_amild17, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Amil_Day17TopH.txt")


##Gach Day 17
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/gach/DESeq2")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Gach_allcounts.tab"  # Use the actual file name and extension
all_data_gc17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_gc17
colnames(all_data_gc17)
columns_to_remove <- c("Gachi.C1.7", "Gach.C1.1",   "Gach.C1.2",   "Gach.C1.3",   "Gach.C1.4",   "Gach.C1.5",  
                       "Gach.C1.6",   "Gach.C3.1",   "Gach.C3.2",   "Gach.C3.4",   "Gach.C3.5",  
                       "Gach.C3.6", "Gach.H1.1",   "Gach.H1.2",  
                       "Gach.H1.3",   "Gach.H1.4",   "Gach.H1.5",   "Gach.H1.7",   "Gach.H1.8",  
                       "Gach.H1.9",   "Gach.H3.1",   "Gach.H3.2",   "Gach.H3.3",   "Gach.H3.4",
                       "Gach.H3.4", "Gach.H3.5",   "Gach.H3.6", "Gach.H3.4.a", "Gach.H3.4.b")

all_data_gc17 <- all_data_gc17 %>% select(-one_of(columns_to_remove))
all_data_gc17


# Use filter() to retain only the defined rows
m_gc <- "TraitData-gach.csv"
mt_gc <- read.csv(m_gc, header = TRUE, row.names = 1)

mt_gc

mt_gc <- mt_gc %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_gc

mt_gc17 = filter(mt_gc, Treatment == "CD17" | Treatment == "HD17") 
mt_gc17$SampleNames

counts<-all_data_gc17
nrow(counts)  ##Stayed at 23798 genes. For gach dataset. 
colnames(all_data_gc17)

Heat <- mt_gc17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gc17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gc17)) >= 10
dds_gc17 <- dds_gc17[keep,]
dds_gc17
##Down to 15874 genes. 

## Check the size factors
sizeFactors(dds_gc17)
colSums(counts(dds_gc17))
colSums(counts(dds_gc17, normalized=T))
plotDispEsts(dds_gc17)


##calculate DESEQ
dds_gc17 <- DESeq(dds_gc17)
res_gc17 <- results(dds_gc17)
res_gc17

summary(res_gc17)
##3 Upreg genes, 2 down reg.

data_gc17 <- data.frame(res_gc17)
head(data_gc17)

data_gc17 <- data_gc17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_gc17)

top <- 5

top_genes_gachd17 <- bind_rows(
  data_gc17 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
  data_gc17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top)
)

write.table(top_genes_gachd17, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Gach_Day17TopH.txt")

##Gast Day 17
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/gast/DESeq2")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Gast_AllCountsNH.tab"  # Use the actual file name and extension
all_data_gs17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_gs17
colnames(all_data_gs17)
columns_to_remove <- c( "Gast.C1.1", "Gast.C1.2", "Gast.C1.3", "Gast.C3.1", "Gast.C3.2", "Gast.C3.3",
                       "Gast.C3.4", "Gast.C3.5", "Gast.H1.1", "Gast.H1.2",
                        "Gast.H1.3", "Gast.H3.1", "Gast.H3.2", "Gast.H3.3", "Gast.H3.4", "Gast.H3.5")
all_data_gs17 <- all_data_gs17 %>% select(-one_of(columns_to_remove))
colnames(all_data_gs17)


# Use filter() to retain only the defined rows
m_gs<- "TraitData-gast.csv"
mt_gs <- read.csv(m_gs, header = TRUE, row.names = 1)

mt_gs <- mt_gs %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_gs

mt_gs17 = filter(mt_gs, Treatment == "CD17" | Treatment == "HD17") 
mt_gs17$SampleNames

counts<-all_data_gs17
nrow(counts)  ##Stayed at 39740 genes. For gast dataset. 

Heat <- mt_gs17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gs17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gs17)) >= 10
dds_gs17 <- dds_gs17[keep,]
dds_gs17
##went down to 10520 genes

##calculate DESEQ
dds_gs17 <- DESeq(dds_gs17)
res_gs17 <- results(dds_gs17)
res_gs17

summary(res_gs17)
###zero up or down regulated genes. This species just does not have enough read depth or quality.  

##Gcol Day 17
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/gcol/DESeq2")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Gcol_AllCountsNH.tab"  # Use the actual file name and extension
all_data_go17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_go17
colnames(all_data_go17)
columns_to_remove <- c("Gcol.H1.1", "Gcol.H1.2", "Gcol.H1.3", "Gcol.H1.4", "Gcol.H1.5",
                        "Gcol.H3.1", "Gcol.H3.2", "Gcol.C1.1", "Gcol.C1.2", "Gcol.C1.3", "Gcol.C1.4", "Gcol.C3.1", "Gcol.C3.2",
                       "Gcol.C3.3", "Gcol.C3.4")
all_data_go17 <- all_data_go17 %>% select(-one_of(columns_to_remove))
colnames(all_data_go17)


# Use filter() to retain only the defined rows
m_go <- "TraitData-gcol.csv"
mt_go <- read.csv(m_go, header = TRUE, row.names = 1)

mt_go

mt_go <- mt_go %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_go17 = filter(mt_go, Treatment == "CD17" | Treatment == "HD17") 
mt_go17$SampleNames

counts<-all_data_go17
nrow(counts)  ##Stayed at 32590 genes. For amil dataset. 
colnames(counts)

Heat <- mt_go17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 
 
dds_go17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_go17)) >= 10
dds_go17 <- dds_go17[keep,]
dds_go17
##down to 23603 genes. 

## Check the size factors
sizeFactors(dds_go17)
colSums(counts(dds_go17))
colSums(counts(dds_go17, normalized=T))
plotDispEsts(dds_go17)


##calculate DESEQ
dds_go17 <- DESeq(dds_go17)
res_go17 <- results(dds_go17)
res_go17

summary(res_go17)
data_go17 <- data.frame(res_go17)
head(data_go17)
##Just one upregulated gene. 

data_go17 <- data_go17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_go17)

top <- 1

top_genes_gcold17 <- bind_rows(
  data_go17 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
  data_go17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top)
)

write.table(top_genes_gcold17, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Gcol_Day17TopH.txt")

##Maqe Day 17
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/maqe/DESeq2")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Maqe_AllCountsNH.tab"  # Use the actual file name and extension
all_data_m17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_m17
colnames(all_data_m17)
columns_to_remove <- c("Maqe.C1.1", "Maqe.C1.2", "Maqe.C1.3", "Maqe.C1.4", "Maqe.C1.5", "Maqe.C1.6",
                        "Maqe.C1.7", "Maqe.C1.8", "Maqe.C3.1", "Maqe.C3.2", "Maqe.C3.3", "Maqe.C3.4",
                        "Maqe.C3.5", "Maqe.C3.6", "Maqe.C3.7", "Maqe.C3.8", "Maqe.H1.1", "Maqe.H1.2", "Maqe.H1.3",
                       "Maqe.H1.4", "Maqe.H1.5", "Maqe.H1.6", "Maqe.H1.7", "Maqe.H3.1", "Maqe.H3.2", "Maqe.H3.3",
                       "Maqe.H3.4", "Maqe.H3.5",
                        "Maqe.H3.6", "Maqe.H3.7", "Maqe.H3.8", "Maqe.H3.9", "Maqe.CX.8")

all_data_m17 <- all_data_m17 %>% select(-one_of(columns_to_remove))
all_data_m17


# Use filter() to retain only the defined rows
m_m <- "TraitData-maqe.csv"
mt_m <- read.csv(m_m, header = TRUE, row.names = 1)

mt_m

mt_m <- mt_m %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_m

mt_m17 = filter(mt_m, Treatment == "CD17" | Treatment == "HD17") 
mt_m17$SampleNames

counts<-all_data_m17
nrow(counts)  ##Stayed at 26024 genes. For maqe dataset. 
colnames(counts)

Heat <- mt_m17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 
 
dds_m17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_m17)) >= 10
dds_m17 <- dds_m17[keep,]
dds_m17
#18380 genes left. 

## Check the size factors
sizeFactors(dds_m17)
colSums(counts(dds_m17))
colSums(counts(dds_m17, normalized=T))
plotDispEsts(dds_m17)


##calculate DESEQ
dds_m17 <- DESeq(dds_m17)
res_m17 <- results(dds_m17)
res_m17
data_m17 <- data.frame(res_m17)
head(data_m17)

summary(res_m17)

##235 up and 151 down

data_m17 <- data_m17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_m17)

top <- 386

top_genes_maqed17 <- bind_rows(
  data_m17 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
  data_m17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top)
)

write.table(top_genes_maqed17, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Maqe_Day17TopH.txt")


##Plob Day 17
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/plob/DESeq2")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Plob_AllCountsNH.tab"  # Use the actual file name and extension
all_data_p17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_p17
colnames(all_data_p17)
columns_to_remove <- c( "Plob.C1.1", "Plob.C1.2", "Plob.C1.3", "Plob.C3.1", "Plob.C3.2", "Plob.C3.3",
                         "Plob.C3.4", "Plob.C3.5", "Plob.C3.6", "Plob.C3.7", "Plob.H1.1", "Plob.H1.2",
                         "Plob.H1.3", "Plob.H1.4", "Plob.H1.5", "Plob.H1.6", "Plob.H1.7", "Plob.H3.1",
                         "Plob.H3.2", "Plob.H3.3", "Plob.H3.4", "Plob.H3.5", "Plob.H3.6", "Plob.H3.7",
                        "Plob.H3.8", "Plob.HX.1", "Plob.CX.5")

all_data_p17 <- all_data_p17 %>% select(-one_of(columns_to_remove))
all_data_p17


# Use filter() to retain only the defined rows
m_p <- "TraitData-plob.csv"
mt_p <- read.csv(m_p, header = TRUE, row.names = 1)

mt_p

mt_p <- mt_p %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_p

mt_p17 = filter(mt_p, Treatment == "CD17" | Treatment == "HD17") 
mt_p17$SampleNames

counts<-all_data_p17
nrow(counts)  ##Stayed at 22332 genes. For amil dataset. 

Heat <- mt_p17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_p17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_p17)) >= 10
dds_p17 <- dds_p17[keep,]
dds_p17
#8174 genes remaining. 

## Check the size factors
sizeFactors(dds_p17)
colSums(counts(dds_p17))
colSums(counts(dds_p17, normalized=T))
plotDispEsts(dds_p17)

##calculate DESEQ
dds_p17 <- DESeq(dds_p17)
res_p17 <- results(dds_p17)
res_p17

summary(res_p17)

sum(res_p17$padj < 0.1, na.rm=TRUE)
##60 genes upregulated , 12 downregulated.

data_p17 <- data.frame(res_p17)
head(data_p17)

data_p17 <- data_p17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_p17)

top <- 72

top_genes_p17 <- bind_rows(
  data_p17%>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
  data_p17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top)
)

write.table(top_genes_p17, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Plob_Day17TopH.txt")


##Updated Pheatmaps 
library(pheatmap)
##Amil
vst_a17 <- vst(dds_a17)
sig <- data_a17 %>% filter(padj < 0.1)
mat <- assay(vst_a17)[rownames(sig), ]
m_a_D17$Treatment_Thermal <- factor(m_a_D17$Treatment_Thermal, levels = c("Control", "Heat"))
mat_a17 <- mat[, order(m_a_D17$Treatment_Thermal)]
con_a17 <- m_a_D17[order(m_a_D17$Treatment_Thermal), ]


pheatmap(
  mat_a17,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = FALSE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)
##Maqe
vst_m17 <- vst(dds_m17)
sig <- data_m17 %>% filter(padj < 0.1)
mat <- assay(vst_m17)[rownames(sig), ]
mt_m17$Treatment_Thermal <- factor(mt_m17$Treatment_Thermal, levels = c("Control", "Heat"))
mat_m17 <- mat[, order(mt_m17$Treatment_Thermal)]
con_m17 <- mt_m17[order(mt_m17$Treatment_Thermal), ]


pheatmap(
  mat_m17,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = FALSE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)

##Plob
vst_p17 <- vst(dds_p17)
sig <- data_p17 %>% filter(padj < 0.1)
mat <- assay(vst_p17)[rownames(sig), ]
mt_p17$Treatment_Thermal <- factor(mt_p17$Treatment_Thermal, levels = c("Control", "Heat"))
mat_p17 <- mat[, order(mt_p17$Treatment_Thermal)]
con_p17 <- mt_p17[order(mt_p17$Treatment_Thermal), ]


pheatmap(
  mat_p17,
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
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Ind-DEG-Ann-Code/Day17")

data_a17 <- rownames_to_column(data_a17, var = "rownames")

##Functional enrichment prep - defining sig orthos as those with padj <0.1
a17_iso_pad <- data.frame(rownames = data_a17$rownames, padj = data_a17$padj)
a17_iso_pad$padj[is.na(a17_iso_pad$padj)] <- 1
a17_iso_pad$mwu_measure <- ifelse(a17_iso_pad$padj < 0.1, 1, 0)

sum(a17_iso_pad$mwu_measure == 1)
##exact result from deseq

##Need to extract just columns 3 and 4 now
a17_input <- a17_iso_pad[, c("rownames", "mwu_measure")]

write.csv(a17_input, "a17_input.csv", row.names = FALSE) ##Make sure to take off 1st column with numbers 

##Need to convert orthologs to species specific gene-ids or isotigs to annotate to go terms 
##Need to also only extract geneid and logfoldchange values for input file

##Have to convert Rstudio tables into txt format 


# Edit these to match your data file names: 
input="a17_input.csv" # two columns of comma-separated values: gene id, continuous measure of significance. To perform standard GO enrichment analysis based on Fisher's exact test, use binary measure (0 or 1, i.e., either sgnificant or not).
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

##For amil d17

summary(a17_input)

gomwuStats(input, goDatabase, goAnnotations, goDivision,  perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant goterms
gomwuStats(input, goDatabase, goAnnotations, goDivision2, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##1!!! significant goterm
gomwuStats(input, goDatabase, goAnnotations, goDivision3, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant go terms. 


##For Plob 
##load top gene files 
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Ind-DEG-Ann-Code/Day17")

data_p17 <- rownames_to_column(data_p17, var = "rownames")

##Functional enrichment prep - defining sig orthos as those with padj <0.1
p17_iso_pad <- data.frame(rownames = data_p17$rownames, padj = data_p17$padj)
p17_iso_pad$padj[is.na(p17_iso_pad$padj)] <- 1
p17_iso_pad$mwu_measure <- ifelse(p17_iso_pad$padj < 0.1, 1, 0)

sum(p17_iso_pad$mwu_measure == 1)
##exact result from deseq

##Need to extract just columns 3 and 4 now
p17_input <- p17_iso_pad[, c("rownames", "mwu_measure")]

write.csv(p17_input, "p17_input.csv", row.names = FALSE) ##Make sure to take off 1st column with numbers 

##Need to convert orthologs to species specific gene-ids or isotigs to annotate to go terms 
##Need to also only extract geneid and logfoldchange values for input file

##Have to convert Rstudio tables into txt format 


# Edit these to match your data file names: 
input="p17_input.csv" # two columns of comma-separated values: gene id, continuous measure of significance. To perform standard GO enrichment analysis based on Fisher's exact test, use binary measure (0 or 1, i.e., either sgnificant or not).
goAnnotations="plob_iso2go.tab" # two-column, tab-delimited, one line per gene, multiple GO terms separated by semicolon. If you have multiple lines per gene, use nrify_GOtable.pl prior to running this script.
goDatabase="go.obo" # download from http://www.geneontology.org/GO.downloads.ontology.shtml
#goDivision="MF" # either MF, or BP, or CC
source("gomwu.functions.R")

# ------------- Calculating stats
# It might take a few minutes for MF and BP. Do not rerun it if you just want to replot the data with different cutoffs, go straight to gomwuPlot. If you change any of the numeric values below, delete the files that were generated in previos runs first.

library(ape)

goDivision = "MF"
goDivision2="BP"
goDivision3="CC"

##For plob d17

summary(p17_input)
input


gomwuStats(input, goDatabase, goAnnotations, goDivision,  perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant goterms
gomwuStats(input, goDatabase, goAnnotations, goDivision2, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##BP results done on HPC - check accompanying code script 
#No significant goterms
gomwuStats(input, goDatabase, goAnnotations, goDivision3, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant go terms. 

##Maqe 
##load top gene files 
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Ind-DEG-Ann-Code/Day17")

data_m17 <- rownames_to_column(data_m17, var = "rownames")

##Functional enrichment prep - defining sig orthos as those with padj <0.1
m17_iso_pad <- data.frame(rownames = data_m17$rownames, padj = data_m17$padj)
m17_iso_pad$padj[is.na(m17_iso_pad$padj)] <- 1
m17_iso_pad$mwu_measure <- ifelse(m17_iso_pad$padj < 0.1, 1, 0)

sum(m17_iso_pad$mwu_measure == 1)
##exact result from deseq

##Need to extract just columns 3 and 4 now
m17_input <- m17_iso_pad[, c("rownames", "mwu_measure")]

write.csv(m17_input, "m17_input.csv", row.names = FALSE) ##Make sure to take off 1st column with numbers 

##Need to convert orthologs to species specific gene-ids or isotigs to annotate to go terms 
##Need to also only extract geneid and logfoldchange values for input file

##Have to convert Rstudio tables into txt format 


# Edit these to match your data file names: 
input="m17_input.csv" # two columns of comma-separated values: gene id, continuous measure of significance. To perform standard GO enrichment analysis based on Fisher's exact test, use binary measure (0 or 1, i.e., either sgnificant or not).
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

##For maqe d17

summary(m17_input)

gomwuStats(input, goDatabase, goAnnotations, goDivision,  perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##2 significant goterms
gomwuStats(input, goDatabase, goAnnotations, goDivision2, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##BP results done on HPC - check accompanying code script 
##No significant go terms
gomwuStats(input, goDatabase, goAnnotations, goDivision3, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##3 significant go terms. 

###Using man whit test or continous data 
##Amil
##load top gene files 
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Ind-DEG-Ann-Code/Day17")

data_a17 <- rownames_to_column(data_a17, var = "rownames")

##Functional enrichment prep - defining sig orthos as those with padj <0.1
a17_pval<- data.frame(rownames = data_a17$rownames, padj = data_a17$padj)
a17_pval$mwu_measure <- -log10(data_a17$pvalue) * sign(data_a17$log2FoldChange)


##Need to extract just columns 3 and 4 now
a17_input_man <- a17_pval[, c("rownames", "mwu_measure")]

write.csv(a17_input_man, "a17_input_man.csv", row.names = FALSE) ##Make sure to take off 1st column with numbers 

##Need to convert orthologs to species specific gene-ids or isotigs to annotate to go terms 
##Need to also only extract geneid and logfoldchange values for input file

##Have to convert Rstudio tables into txt format 


# Edit these to match your data file names: 
input="a17_input_man.csv" # two columns of comma-separated values: gene id, continuous measure of significance. To perform standard GO enrichment analysis based on Fisher's exact test, use binary measure (0 or 1, i.e., either sgnificant or not).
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

##For amil d17

summary(a17_input_man)
input
gomwuStats(input, goDatabase, goAnnotations, goDivision,  perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant goterms w/man whit approach
gomwuStats(input, goDatabase, goAnnotations, goDivision2, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant goterms w man whit approach
gomwuStats(input, goDatabase, goAnnotations, goDivision3, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No significant go term w/man whit approach 

##For Plob
##load top gene files 
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Ind-DEG-Ann-Code/Day17")

data_p17 <- rownames_to_column(data_p17, var = "rownames")

##Functional enrichment prep - defining sig orthos as those with padj <0.1
p17_pval<- data.frame(rownames = data_p17$rownames, padj = data_p17$padj)
p17_pval$mwu_measure <- -log10(data_p17$pvalue) * sign(data_p17$log2FoldChange)


##Need to extract just columns 3 and 4 now
p17_input_man <- p17_pval[, c("rownames", "mwu_measure")]

write.csv(p17_input_man, "p17_input_man.csv", row.names = FALSE) ##Make sure to take off 1st column with numbers 

##Need to convert orthologs to species specific gene-ids or isotigs to annotate to go terms 
##Need to also only extract geneid and logfoldchange values for input file

##Have to convert Rstudio tables into txt format 


# Edit these to match your data file names: 
input="p17_input_man.csv" # two columns of comma-separated values: gene id, continuous measure of significance. To perform standard GO enrichment analysis based on Fisher's exact test, use binary measure (0 or 1, i.e., either sgnificant or not).
goAnnotations="plob_iso2go.tab" # two-column, tab-delimited, one line per gene, multiple GO terms separated by semicolon. If you have multiple lines per gene, use nrify_GOtable.pl prior to running this script.
goDatabase="go.obo" # download from http://www.geneontology.org/GO.downloads.ontology.shtml
#goDivision="MF" # either MF, or BP, or CC
source("gomwu.functions.R")

# ------------- Calculating stats
# It might take a few minutes for MF and BP. Do not rerun it if you just want to replot the data with different cutoffs, go straight to gomwuPlot. If you change any of the numeric values below, delete the files that were generated in previos runs first.

library(ape)

goDivision = "MF"
goDivision2="BP"
goDivision3="CC"

##For plob d17

summary(p17_input_man)

gomwuStats(input, goDatabase, goAnnotations, goDivision,  perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##No goterms with manwhit method 
gomwuStats(input, goDatabase, goAnnotations, goDivision2, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##BP results done on HPC - check accompanying code script 
##No significant goterms w/man whit method
gomwuStats(input, goDatabase, goAnnotations, goDivision3, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##1 GOterm with manwhit method 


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

###Issue with plotting 1 result because plotting function does not allow. 
##result is downreg 3/25 cytosolic large ribosomal subunit for CC 

##Maqe 
##load top gene files 
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/Within-SpeciesExpression-Tables/Ind-DEG-Ann-Code/Day17")

data_m17 <- rownames_to_column(data_m17, var = "rownames")

m17_pval<- data.frame(rownames = data_m17$rownames, padj = data_m17$padj)
m17_pval$mwu_measure <- -log10(data_m17$pvalue) * sign(data_m17$log2FoldChange)


##Need to extract just columns 3 and 4 now
m17_input_man <- m17_pval[, c("rownames", "mwu_measure")]

write.csv(m17_input_man, "m17_input_man.csv", row.names = FALSE) ##Make sure to take off 1st column with numbers 

##Need to convert orthologs to species specific gene-ids or isotigs to annotate to go terms 
##Need to also only extract geneid and logfoldchange values for input file

##Have to convert Rstudio tables into txt format 


# Edit these to match your data file names: 
input="m17_input_man.csv" # two columns of comma-separated values: gene id, continuous measure of significance. To perform standard GO enrichment analysis based on Fisher's exact test, use binary measure (0 or 1, i.e., either sgnificant or not).
goAnnotations="maqe_iso2go.tab" # two-column, tab-delimited, one line per gene, multiple GO terms separated by semicolon. If you have multiple lines per gene, use nrify_GOtable.pl prior to running this script.
goDatabase="go.obo" # download from http://www.geneontology.org/GO.downloads.ontology.shtml
#goDivision="MF" # either MF, or BP, or CC
source("gomwu.functions.R")

# ------------- Calculating stats
# It might take a few minutes for MF and BP. Do not rerun it if you just want to replot the data with different cutoffs, go straight to gomwuPlot. If you change any of the numeric values below, delete the files that were generated in previos runs first.

goDivision = "MF"
goDivision2="BP"
goDivision3="CC"

##For maqe d17

summary(m17_input_man)

gomwuStats(input, goDatabase, goAnnotations, goDivision,  perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##0 significant goterms w/manwhit method
gomwuStats(input, goDatabase, goAnnotations, goDivision2, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##BP results done on HPC - check accompanying code script 
##1 significant go terms w/manwhit method
gomwuStats(input, goDatabase, goAnnotations, goDivision3, perlPath="C:/Strawberry/perl/bin/perl.exe", smallest=1, clusterCutHeight=0.25) 
##6 significant go terms w/manwhit method 
input = "BP_m17_input_man.csv"
# Correct input variable definition
input = "m17_input_man.csv"

file.exists("MWU_BP_m17_input_man.csv")

quartz()
results2=gomwuPlot(input,goAnnotations,goDivision2,
                   absValue=-log(0.05,10),  # genes with the measure value exceeding this will be counted as "good genes". This setting is for signed log-pvalues. Specify absValue=0.001 if you are doing Fisher's exact test for standard GO enrichment or analyzing a WGCNA module (all non-zero genes = "good genes").
                   #	absValue=1, # un-remark this if you are using log2-fold changes
                   level1=0.75, # FDR threshold for plotting. Specify level1=1 to plot all GO categories containing genes exceeding the absValue.
                   level2=0.1, # FDR cutoff to print in regular (not italic) font.
                   level3=0.05, # FDR cutoff to print in large bold font.
                   txtsize=1.2,    # decrease to fit more on one page, or increase (after rescaling the plot so the tree fits the text) for better "word cloud" effect
                   treeHeight=0.5, # height of the hierarchical clustering tree
                   colors=c("dodgerblue2","firebrick1","skyblue2","lightcoral") # these are default colors, un-remar and change if needed
)


###Has the same dimensional issue since it only had one significant reuslt
##Significant result <0.1 3/17 organic cation transport 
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

