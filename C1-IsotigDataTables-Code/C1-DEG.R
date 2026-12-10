#####DESEQ2
library(tidyverse)
library(DESeq2)
library(dplyr)
library(vctrs)
library(tidyr)

setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/C1")
##Gcol Day 1
##Gcol Day 1
# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Gcol_C1counts.txt"  # Use the actual file name and extension
file_name <- "AllCounts_GcolC1.tab" 

all_data_g1 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_g1
colnames(all_data_g1)
columns_to_remove <- c( "Gcol.C3.1_mapC1", "Gcol.C3.2_mapC1", "Gcol.C3.3_mapC1", "Gcol.C3.4_mapC1",
                        "Gcol.H3.1_mapC1", "Gcol.H3.2_mapC1", "Gcol.C3.1_mapC1", "Gcol.C3.2_mapC1",
                        "Gcol.C3.3_mapC1", "Gcol.C3.4_mapC1", "Gcol.CX.1_mapC1", "Gcol.CX.2_mapC1", 
                        "Gcol.CX.3_mapC1", "Gcol.CX.4_mapC1", "Gcol.CX.5_mapC1", "Gcol.CX.6_mapC1", "Gcol.HX.1_mapC1",
                        "Gcol.HX.2_mapC1", "Gcol.HX.3_mapC1", "Gcol.HX.4_mapC1" )


all_data_g1 <- all_data_g1 %>% dplyr::select(-one_of(columns_to_remove))
colnames(all_data_g1)

# Use filter() to retain only the defined rows
m_g <- "TraitData-gcol.csv"
mt_g <- read.csv(m_g, header = TRUE, row.names = 1)

mt_g

mt_g <- mt_g %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_g

mt_g1 = filter(mt_g, Treatment == "CD1" | Treatment == "HD1") 
mt_g1$SampleNames

counts<-all_data_g1
nrow(counts)
colnames(counts)# 31258 isotigs

Heat <- mt_g1$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_g_c1<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_g_c1)) >= 10
dds_g_c1<- dds_g_c1[keep,]
dds_g_c1
 #14708 genes with combo mapping

##calculate DESEQ
dds_g_c1 <- DESeq(dds_g_c1)

## Check the size factors
sizeFactors(dds_g_c1)
colSums(counts(dds_g_c1))
colSums(counts(dds_g_c1, normalized=T))
plotDispEsts(dds_g_c1)
res_g_c1 <- results(dds_g_c1)
res_g_c1

summary(res_g_c1)
###No up or downregulated genes at Day 1

#Gcol Day3

file_name <- "Gcol_C1counts.txt"  # Use the actual file name and extension
file_name <- "AllCounts_GcolC1.tab" 

all_data_g3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_g3
colnames(all_data_g3)
columns_to_remove <- c("Gcol.CX.1_mapC1", "Gcol.CX.2_mapC1", "Gcol.CX.3_mapC1", "Gcol.CX.4_mapC1", "Gcol.CX.5_mapC1", "Gcol.CX.6_mapC1","Gcol.H1.1_mapC1", "Gcol.H1.2_mapC1", "Gcol.H1.3_mapC1", "Gcol.H1.4_mapC1", "Gcol.H1.5_mapC1",
                       "Gcol.C1.1_mapC1", "Gcol.C1.2_mapC1","Gcol.C1.3_mapC1", "Gcol.C1.4_mapC1",
                       "Gcol.CX.3_mapC1",  "Gcol.HX.1_mapC1", "Gcol.HX.2_mapC1", "Gcol.HX.3_mapC1", "Gcol.HX.4_mapC1")

all_data_g3 <- all_data_g3 %>% dplyr::select(-one_of(columns_to_remove))
colnames(all_data_g3)


# Use filter() to retain only the defined rows
m_g <- "TraitData-gcol.csv"
mt_g <- read.csv(m_g, header = TRUE, row.names = 1)

mt_g

mt_g <- mt_g %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_g

mt_g3 = filter(mt_g, Treatment == "CD3" | Treatment == "HD3") 
mt_g3$SampleNames

counts<-all_data_g3
nrow(counts)  ##Stayed at 32065 genes. 
colnames(counts)

Heat <- mt_g3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 


dds_gc_3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gc_3)) >= 10
dds_gc_3 <- dds_gc_3[keep,]
dds_gc_3
#11427 genes remaining. ##Went up to 11170 genes with combo map

##calculate DESEQ
dds_gc_3 <- DESeq(dds_gc_3)

## Check the size factors
sizeFactors(dds_gc_3)
colSums(counts(dds_gc_3))
colSums(counts(dds_gc_3, normalized=T))
plotDispEsts(dds_gc_3)
res_gc_3 <- results(dds_gc_3)
res_gc_3

summary(res_gc_3)

##With combo mapping 34 up and 11 down.

data_gc_3 <- data.frame(res_gc_3)
data_gc_3 <- rownames_to_column(data_gc_3, var = "rownames")

###Volcano Plot
data_gc_3 <- data_gc_3 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_gc_3)

topg <-45
 
top_genes_gc3 <- bind_rows(
  data_gc_3 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topg),
  data_gc_3 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topg)
)

top_genes_gc3
sort(top_genes_gc_3$rownames)

write.table(top_genes_gc3, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/C1/C1Gcol-D3-topgenes.txt")

write.csv(gcold3_up, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/C1/Gcol-D3-upreg.csv")
write.csv(gcold3_down, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/C1/Gcol-D3-dreg.csv")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Gcol_C1counts.txt"  # Use the actual file name and extension
file_name <- "AllCounts_GcolC1.tab" 

all_data_g17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_g17
colnames(all_data_g17)
columns_to_remove <- c( "Gcol.H1.1_mapC1", "Gcol.H1.2_mapC1", "Gcol.H1.3_mapC1", "Gcol.H1.4_mapC1", "Gcol.H1.5_mapC1",
                        "Gcol.H3.1_mapC1", "Gcol.H3.2_mapC1", "Gcol.C1.1_mapC1", "Gcol.C1.2_mapC1", "Gcol.C1.3_mapC1", "Gcol.C1.4_mapC1", "Gcol.C3.1_mapC1", "Gcol.C3.2_mapC1",
                        "Gcol.C3.3_mapC1", "Gcol.C3.4_mapC1", "Gcol.CX.3_mapC1")

all_data_g17 <- all_data_g17 %>% dplyr::select(-one_of(columns_to_remove))
all_data_g17
colnames(all_data_g17)

# Use filter() to retain only the defined rows
m_g <- "TraitData-gcol.csv"
mt_g <- read.csv(m_g, header = TRUE, row.names = 1)

mt_g

mt_g <- mt_g %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_g

mt_g17 = filter(mt_g, Treatment == "CD17" | Treatment == "HD17") 
mt_g17$SampleNames

counts<-all_data_g17
nrow(counts)  ##Stayed at 32065 genes.

Heat <- mt_g17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gc_17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gc_17)) >= 10
dds_gc_17 <- dds_gc_17[keep,]
dds_gc_17
#15634 genes remaining.

##calculate DESEQ
dds_gc_17 <- DESeq(dds_gc_17)


## Check the size factors
sizeFactors(dds_gc_17)
colSums(counts(dds_gc_17))
colSums(counts(dds_gc_17, normalized=T))
plotDispEsts(dds_gc_17)
res_gc_17 <- results(dds_gc_17)
res_gc_17

summary(res_gc_17)

sum(res_gc_17$padj < 0.1, na.rm=TRUE)
##0 genes upregulated , 1 downregulated. Result stayed the same with combo mapping 

data_gc_17 <- data.frame(res_gc_17)
data_gc_17 <- rownames_to_column(data_gc_17, var = "rownames")

head(data_gc_17)


data_gc_17 <- data.frame(res_gc_17)
data_gc_17 <- rownames_to_column(data_gc_17, var = "rownames")

data_gc_17 <- data_gc_17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_gc_17)

topg <-1


top_genes_gc_17 <- bind_rows(
  data_gc_17 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topg),
  data_gc_17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topg)
)


top_genes_gc_17

##Only two shared genes but very similar response interms of having 125 up and down regulated genes
sharedDEs_ampl <- inner_join(top_genes_am17, top_genes_p3, by = "rownames") 

inner_join(top_genes_g17, top_genes_g3, by = "rownames")
##Non shared

###heat map for gcol d3
vst_gc3 <- vst(dds_gc_3)
sig <- data_gc_3 %>% filter(padj < 0.1)
mat <- assay(vst_gc3)[rownames(sig), ]
mt_g3$Treatment_Thermal <- factor(mt_g3$Treatment_Thermal, levels = c("Control", "Heat"))
mat_gc3 <- mat[, order(mt_g3$Treatment_Thermal)]
con_g3 <- mt_g3[order(mt_g3$Treatment_Thermal), ]


pheatmap(
  mat_gc3,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = FALSE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)
