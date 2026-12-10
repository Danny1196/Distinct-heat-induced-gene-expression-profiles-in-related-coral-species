#####DESEQ2
BiocManager::install("WGCNA", force = TRUE)
install.packages("WGCNA")   # WGCNA is available on CRAN
library(tidyverse)
library(DESeq2)
library(dplyr)
library(vctrs)
library(tidyr)
##Gast Control Day 1
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/Gast-Gach")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "gast_orthocounts_gach.tab"  # Use the actual file name and extension
all_data_gast1<- read.table(file_name, header = TRUE, row.names = 1)
head(all_data_gast1)
colnames(all_data_gast1)


columns_to_remove <- c("Gast.C3.1","Gast.C3.2", "Gast.C3.3", "Gast.C3.4", "Gast.C3.5", "Gast.CX.1", 
                       "Gast.CX.2", "Gast.H3.1", "Gast.H3.2", "Gast.HX.2", "Gast.H3.3", "Gast.H3.4", "Gast.H3.5", "Gast.HX.1" 
                    )
all_data_gast1 <- all_data_gast1 %>% select(-one_of(columns_to_remove))
colnames(all_data_gast1)


# Use filter() to retain only the defined rows
m_gast <- "TraitData_gast.csv"
mt_gast <- read.csv(m_gast, header = TRUE, row.names = 1)

mt_gast

mt_gast <- mt_gast %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_gast1 = filter(mt_gast, Treatment == "CD1" | Treatment == "HD1") 

mt_gast1$SampleNames

counts<-all_data_gast1
nrow(counts)  ##Stayed at 4989 genes. For gach dataset. 
colnames(counts)

Heat <- mt_gast1$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gast1<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gast1)) >= 10
dds_gast1 <- dds_gast1[keep,]
dds_gast1
##down to 3443 genes. 

##calculate DESEQ
dds_gast1 <- DESeq(dds_gast1)

## Check the size factors
sizeFactors(dds_gast1)
colSums(counts(dds_gast1))
colSums(counts(dds_gast1, normalized=T))
plotDispEsts(dds_gast1)
res_gast1 <- results(dds_gast1)
res_gast1


summary(res_gast1)

##1 downregulated DEO in Gast Day 1 samples 

##Gast Day 3
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/Gast-Gach/")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "gast_orthocounts_gach.tab"   # Use the actual file name and extension
all_data_gast3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_gast3
colnames(all_data_gast3)
columns_to_remove <- c("Gast.C1.1", "Gast.C1.2", "Gast.C1.3",
                       "Gast.CX.1", "Gast.CX.2", "Gast.HX.1", "Gast.H1.1",
                       "Gast.H1.2", "Gast.H1.3", "Gast.HX.2", "Gast.C3.2", "Gast.H3.2")
all_data_gast3 <- all_data_gast3 %>% select(-one_of(columns_to_remove))
colnames(all_data_gast3)


# Use filter() to retain only the defined rows
m_gast <- "TraitData-gast.csv"
mt_gast <- read.csv(m_gast, header = TRUE, row.names = 1)

mt_gast

mt_gast<- mt_gast %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_gast3 = filter(mt_gast, Treatment == "CD3" | Treatment == "HD3") 

mt_gast3$SampleNames

counts<-all_data_gast3
nrow(counts)  ##Stayed at 4989 genes. 
colnames(counts)

Heat <- mt_gast3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gast3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gast3)) >= 10
dds_gast3 <- dds_gast3[keep,]
dds_gast3

#2924 orthologs left 

##calculate DESEQ
dds_gast3 <- DESeq(dds_gast3)

## Check the size factors
sizeFactors(dds_gast3)
colSums(counts(dds_gast3))
colSums(counts(dds_gast3, normalized=T))
plotDispEsts(dds_gast3)
res_gast3 <- results(dds_gast3)
res_gast3


summary(res_gast3)
#No DEOs 

sum(res_gast1$padj < 0.1, na.rm=TRUE)

head(res[order(res$padj),], 10)

##Day 17 just for formality. Heat only has one sample 
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/Gast-Gach/")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "gast_orthocounts_gach.tab"   # Use the actual file name and extension
all_data_gast17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_gast17
colnames(all_data_gast17)
columns_to_remove <- c( "Gast.C1.1", "Gast.C1.2", "Gast.C1.3", "Gast.C3.1", "Gast.C3.2", "Gast.C3.3",
                        "Gast.C3.4", "Gast.C3.5", "Gast.H1.1", "Gast.H1.2",
                        "Gast.H1.3", "Gast.HX.2", "Gast.H3.1", "Gast.H3.2", "Gast.H3.3", "Gast.H3.4", "Gast.H3.5")
all_data_gast17 <- all_data_gast17 %>% select(-one_of(columns_to_remove))
colnames(all_data_gast17)


# Use filter() to retain only the defined rows
m_gast <- "TraitData-gast.csv"
mt_gast <- read.csv(m_gast, header = TRUE, row.names = 1)

mt_gast

mt_gast<- mt_gast %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_gast17 = filter(mt_gast, Treatment == "CD17" | Treatment == "HD17") 

mt_gast17$SampleNames

counts<-all_data_gast17
nrow(counts)  ##Stayed at 4989 genes. 
colnames(counts)

Heat <- mt_gast17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gast17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gast17)) >= 10
dds_gast17 <- dds_gast17[keep,]
dds_gast17

#2600 orthologs left 

##calculate DESEQ
dds_gast17 <- DESeq(dds_gast17)

## Check the size factors
sizeFactors(dds_gast17)
colSums(counts(dds_gast17))
colSums(counts(dds_gast17, normalized=T))
plotDispEsts(dds_gast17)
res_gast17 <- results(dds_gast17)
res_gast17


summary(res_gast17)

##Table for Day 1
data_gast1 <- data.frame(res_gast1)

data_gast1 <- rownames_to_column(data_gast1, var = "rownames")
head(data_gast1)

data_gast1 <- data_gast1 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_gast1)

top <- 1

top_genes_gast1 <- bind_rows(
  data_gast1 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
  data_gast1 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top)
)

top_genes_gast1

save(top_genes_gast1, file =  "top_genes_gast1.RData")

##Gach Day 1 ##

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "gach_orthocounts_gast.tab"  # Use the actual file name and extension
all_data_gach1 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_gach1
colnames(all_data_gach1)
columns_to_remove <- c("Gach.C1.4", "Gach.C3.7", "Gach.C3.1", "Gach.C3.4", "Gach.C3.5", "Gach.C3.6", "Gach.CX.1", "Gach.CX.2",
                       "Gach.CX.3", "Gach.CX.4", "Gach.CX.5", "Gach.CX.6", "Gach.CX.7",  "Gach.H3.1",  "Gach.H3.2",  "Gach.H3.3",
                       "Gach.H3.4", "Gach.H3.5", "Gach.H3.6", "Gach.HX.1", "Gach.HX.2", "Gach.HX.3",
                       "Gach.HX.4", "Gach.HX.5", "Gach.H3.7", "Gach.C3.2", "Gach.C3.3", "Gach.H1.5", "Gach.H1.6" )

all_data_gach1 <- all_data_gach1 %>% select(-one_of(columns_to_remove))
all_data_gach1


# Use filter() to retain only the defined rows
m_gach1 <- "TraitData_gach.csv"
mt_gach1 <- read.csv(m_gach1, header = TRUE, row.names = 1)

mt_gach1

mt_gach1 <- mt_gach1 %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_gach1 = filter(mt_gach1, Treatment == "CD1" | Treatment == "HD1") 
mt_gach1$SampleNames

counts<-all_data_gach1
nrow(counts)  ##Stayed at 5104 genes. 
colnames(counts)

Heat <- mt_gach1$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gach1<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gach1)) >= 10
dds_gach1<- dds_gach1[keep,]
dds_gach1
#4210 genes remaining. 

##calculate DESEQ
dds_gach1 <- DESeq(dds_gach1)

## Check the size factors
sizeFactors(dds_gach1)
colSums(counts(dds_gach1))
colSums(counts(dds_gach1, normalized=T))
plotDispEsts(dds_gach1)
res_gach1 <- results(dds_gach1)
res_gach1

summary(res_gach1)
###No up or downregulated genes at Day 1

##Gach Day3

file_name <- "gach_orthocounts_gast.tab"  # Use the actual file name and extension
all_data_gach3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_gach3
colnames(all_data_gach3)
columns_to_remove <- c("Gach.C1.2", "Gach.H1.7","Gach.H1.8", "Gach.H1.9", "Gach.H1.1", "Gach.H1.2", "Gach.H1.3",  "Gach.H1.4", "Gach.C1.1", 
                       "Gach.C1.3","Gach.C1.4", "Gach.C1.5","Gach.C1.6", "Gach.C1.7", "Gach.HX.1", "Gach.HX.2", "Gach.HX.3",
                      "Gach.HX.4", "Gach.HX.5", "Gach.CX.1", "Gach.CX.2","Gach.CX.3", "Gach.CX.4", "Gach.CX.5", "Gach.CX.6", 
                      "Gach.CX.7", "Gach.H1.5", "Gach.H1.6", "Gach.C3.2", "Gach.C3.3")

all_data_gach3 <- all_data_gach3 %>% dplyr::select(-one_of(columns_to_remove))
all_data_gach3


# Use filter() to retain only the defined rows
m_gach3 <- "TraitData_gach.csv"
mt_gach3 <- read.csv(m_gach3, header = TRUE, row.names = 1)

mt_gach3

mt_gach3 <- mt_gach3 %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_gach3

mt_gach3 = filter(mt_gach3, Treatment == "CD3" | Treatment == "HD3") 
mt_gach3$SampleNames

counts<-all_data_gach3
nrow(counts)  ##Stayed at 5104 genes.  
colnames(counts)

Heat <- mt_gach3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gach3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gach3)) >= 10
dds_gach3 <- dds_gach3[keep,]
dds_gach3
#3866 genes remaining. 

##calculate DESEQ
dds_gach3 <- DESeq(dds_gach3)

## Check the size factors
sizeFactors(dds_gach3)
colSums(counts(dds_gach3))
colSums(counts(dds_gach3, normalized=T))
plotDispEsts(dds_gach3)
res_gach3 <- results(dds_gach3)
res_gach3

summary(res_gach3)

##No up or downregulated genes. 

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "gach_orthocounts_gast.tab" # Use the actual file name and extension
all_data_gach17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_gach17
colnames(all_data_gach17)
columns_to_remove <- c("Gach.C1.2", "Gach.H1.7","Gach.H1.8", "Gach.H1.9", "Gach.H1.1", "Gach.H1.2", "Gach.H1.3",  "Gach.H1.4", "Gach.C1.1", 
                       "Gach.C1.3","Gach.C1.4", "Gach.C1.5","Gach.C1.6", "Gach.C1.7", "Gach.H1.5", "Gach.H1.6", "Gach.C3.2", "Gach.C3.3",
                       "Gach.C3.7", "Gach.C3.1", "Gach.C3.4", "Gach.C3.5", "Gach.C3.6", "Gach.H3.1",  "Gach.H3.2",  "Gach.H3.3",
                       "Gach.H3.4", "Gach.H3.5", "Gach.H3.6", "Gach.H3.7", "Gach.HX.1")

all_data_gach17 <- all_data_gach17 %>% select(-one_of(columns_to_remove))
all_data_gach17


# Use filter() to retain only the defined rows
m_gach17 <- "TraitData_Gach.csv"
mt_gach17 <- read.csv(m_gach17, header = TRUE, row.names = 1)

mt_gach17

mt_gach17 <- mt_gach17 %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_gach17

mt_gach17 = filter(mt_gach17, Treatment == "CD17" | Treatment == "HD17") 
mt_gach17$SampleNames

counts<-all_data_gach17
nrow(counts)  ##Stayed at 5104 genes. 
colnames(counts)

Heat <- mt_gach17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gach17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gach17)) >= 10
dds_gach17 <- dds_gach17[keep,]
dds_gach17
#4023 genes remaining. 

##calculate DESEQ
dds_gach17 <- DESeq(dds_gach17)

##calculate DESEQ
bl <- counts(dds_p17)

## Check the size factors
sizeFactors(dds_gach17)
colSums(counts(dds_gach17))
colSums(counts(dds_gach17, normalized=T))
plotDispEsts(dds_gach17)
res_gach17 <- results(dds_gach17)
res_gach17

summary(res_gach17)

sum(res_p17$padj < 0.1, na.rm=TRUE)
##73 genes upregulated , 5 downregulated.

data_gach17 <- data.frame(res_gach17)
data_gach17 <- rownames_to_column(data_gach17, var = "rownames")

head(data_gach17)

data_gach17 <- data_gach17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_gach17)

topp <- 78


top_genes_gach_ortho17 <- bind_rows(
  data_gach17%>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topp),
  data_gach17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topp)
)

save(top_genes_gach_ortho17, file = "top_genes_gach_ortho17.RData")

##check for overlap with the two top gene files 

load("top_genes_gast1.RData")
load("top_genes_gach_ortho17.RData")

inner_join(top_genes_gast1, top_genes_gach_ortho17, by = "rownames") ##nothing shared

##HeatMap for Gach 17
vst_gach17 <- vst(dds_gach17)
sig <- data_gach17 %>% filter(padj < 0.1)
mat <- assay(vst_gach17)[rownames(sig), ]
mt_gach17$Treatment_Thermal <- factor(mt_gach17$Treatment_Thermal, levels = c("Control", "Heat"))
mat_ga17 <- mat[, order(mt_gach17$Treatment_Thermal)]
con_ga17 <- mt_gach17[order(mt_gach17$Treatment_Thermal), ]


pheatmap(
  mat_ga17,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = FALSE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)