#####DESEQ2
library(tidyverse)
library(DESeq2)
library(dplyr)
library(vctrs)
library(tidyr)
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/Amil-Maqe")

# Day 1 comparions 
# Define the rows to retain (e.g., rows with IDs 2, 4, and 6). 
file_name <- "Amil_orthocounts_ma.tab"  # Use the actual file name and extension
all_data_o_a1 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_o_a1
colnames(all_data_o_a1)
columns_to_remove <- c("Amil.HX.1", "Amil.C3.1",  "Amil.CX.1", "Amil.CX.2", "Amil.CX.3", "Amil.CX.4", "Amil.CX.5", "Amil.CX.6", "Amil.HX.2", "Amil.HX.3", "Amil.HX.4", "Amil.C3.2", "Amil.H3.1", "Amil.H3.2", "Amil.H3.3", "Amil.H3.4", "Amil.H3.5", "Amil.C3.3", "Amil.C3.4" )
all_data_o_a1 <- all_data_o_a1 %>% select(-one_of(columns_to_remove))
all_data_o_a1

# Use filter() to retain only the defined rows
m_ao <- "TraitData-amil.csv"
met_ao <- read.csv(m_ao, header = TRUE, row.names = 1)

m_ao_D1 = filter(met_ao, Treatment == "CD1" | Treatment == "HD1") 
m_ao_D1$SampleNames

counts<-all_data_o_a1
nrow(counts)  ##Stayed at 5225 genes. For amil dataset. 
colnames(all_data_o_a1)

Heat <- m_ao_D1$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

 
dds_ao1<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_ao1)) >= 10
dds_ao1 <- dds_ao1[keep,]
dds_ao1
##down to 4497 genes after filtering.

##calculate DESEQ
dds_ao1 <- DESeq(dds_ao1)
## Check the size factors
sizeFactors(dds_ao1)
colSums(counts(dds_ao1))
plotDispEsts(dds_ao1)
res_ao1 <- results(dds_ao1)
res_ao1

summary(res_ao1)
##2 downregulated genes with the SingleCopy Orthos - 
data_ao1 <- data.frame(res_ao1)
data_ao1 <- rownames_to_column(data_ao1, var = "rownames")

head(data_ao1)

###Saving datatable
data_ao1 <- data_ao1 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_ao1)

topao1 <- 2

top_genes_ao1 <- bind_rows(
  data_ao1 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topao1),
  data_ao1 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topao1)
)


top_genes_ao1

save(top_genes_ao1, file = "topgenes-ao1.RData")

##Day 3 comparisons
# Define the rows to retain (e.g., rows with IDs 2, 4, and 6). 
file_name <- "Amil_orthocounts_ma.tab"  # Use the actual file name and extension
all_data_ao3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_ao3
colnames(all_data_ao3)
columns_to_remove <- c("Amil.C3.1", "Amil.C1.1", "Amil.C1.2", "Amil.C1.3", "Amil.C1.4", "Amil.H1.1", "Amil.H1.2", "Amil.H1.3", "Amil.H1.4", "Amil.H1.5", "Amil.HX.1", "Amil.CX.1", "Amil.CX.2", "Amil.CX.3", "Amil.CX.4", "Amil.CX.5", "Amil.CX.6", "Amil.HX.2", "Amil.HX.3", "Amil.HX.4" )
all_data_ao3 <- all_data_ao3 %>% select(-one_of(columns_to_remove))
all_data_ao3
# Use filter() to retain only the defined rows
m_ao <- "TraitData-amil.csv"
met_ao <- read.csv(m_ao, header = TRUE, row.names = 1)

m_ao_D3 = filter(met_ao, Treatment == "CD3" | Treatment == "HD3") 
m_ao_D3$SampleNames

counts<-all_data_ao3
nrow(counts)  ##Stayed at 5225 genes. For amil dataset. 
colnames(all_data_ao3)

Heat <- m_ao_D3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

 
dds_ao3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_ao3)) >= 10
dds_ao3 <- dds_ao3[keep,]
dds_ao3
##down to 4362 genes after filtering.

## Check the size factors
sizeFactors(dds_ao3)
colSums(counts(dds_ao3))
plotDispEsts(dds_ao3)
res_ao3 <- results(dds_ao3)
res_ao3

summary(res_ao3)
sum(res_ao3$padj < 0.1, na.rm=TRUE)
##2 downregulated genes with the SingleCopy Orthos - 1 upregulated single copy ortho 

data_ao3 <- data.frame(res_ao3)
data_ao3 <- rownames_to_column(data_ao3, var = "rownames")

head(data_ao3)
###Saving datatable
data_ao3 <- data_ao3 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_ao3)

topao3 <- 3

top_genes_ao3 <- bind_rows(
  data_ao3 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topao3),
  data_ao3 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topao3)
)


 save(top_genes_ao3, file = "topgenes-ao3.RData")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Amil_orthocounts_ma.tab"  # Use the actual file name and extension
all_data_ao17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_ao17
colnames(all_data_ao17)
columns_to_remove <- c("Amil.HX.1", "Amil.C3.1", "Amil.C1.1", "Amil.C1.2", "Amil.C1.3", "Amil.C1.4", "Amil.C3.2", "Amil.C3.3", "Amil.C3.4", "Amil.H1.1", "Amil.H1.2", "Amil.H1.3", "Amil.H1.4", "Amil.H1.5", "Amil.H3.1", "Amil.H3.2", "Amil.H3.3", "Amil.H3.4", "Amil.H3.5")
all_data_ao17 <- all_data_ao17 %>% select(-one_of(columns_to_remove))
all_data_ao17
# Use filter() to retain only the defined rows
m_ao <- "TraitData-amil.csv"
met_ao <- read.csv(m_ao, header = TRUE, row.names = 1)

m_ao_D17 = filter(met_ao, Treatment == "CD17" | Treatment == "HD17") 
m_ao_D17$SampleNames

counts<-all_data_ao17
nrow(counts)  ##Stayed at 5225 genes. For amil dataset. 
colnames(all_data_a17)

Heat <- m_ao_D17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 


dds_ao17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_ao17)) >= 10
dds_ao17 <- dds_ao17[keep,]
dds_ao17
##down to 4857 genes after filtering.

##calculate DESEQ
dds_ao17 <- DESeq(dds_ao17)

## Check the size factors
sizeFactors(dds_ao17)
colSums(counts(dds_ao17))
plotDispEsts(dds_ao17)
res_ao17 <- results(dds_ao17)
res_ao17

summary(res_ao17)
sum(res_ao17$padj < 0.1, na.rm=TRUE)
##up 36, down 55. 
data_ao17 <- data.frame(res_ao17)
data_ao17 <- rownames_to_column(data_ao17, var = "rownames")

head(data_ao17)


###Saving data table
data_ao17 <- data_ao17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_ao17)

topa <- 91

Up-regulated and Down-regulated and sorting by the adjusted p-value. 
top_genes_ao17 <- bind_rows(
  data_ao17 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topa),
  data_ao17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topa)
)

save(top_genes_ao17, file = "topgenes-ao17.RData")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Maqe_orthocounts_am.tab"  # Use the actual file name and extension
all_data_mo1 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_mo1
colnames(all_data_mo1)
columns_to_remove <- c("Maqe.C1.8","Maqe.CX.1", "Maqe.CX.2", "Maqe.CX.3", "Maqe.CX.4", "Maqe.CX.5",
                       "Maqe.CX.6", "Maqe.CX.7", "Maqe.CX.8", "Maqe.C3.1", "Maqe.C3.2", "Maqe.C3.3", "Maqe.C3.4",
                       "Maqe.C3.5", "Maqe.C3.6", "Maqe.C3.7", "Maqe.C3.8", "Maqe.H3.1", "Maqe.H3.2", "Maqe.H3.3",
                       "Maqe.H3.4", "Maqe.H3.5", "Maqe.H3.6", "Maqe.H3.7", "Maqe.H3.8", "Maqe.H3.9", "Maqe.HX.1", "Maqe.HX.2",
                      "Maqe.HX.3", "Maqe.HX.4", "Maqe.HX.5", "Maqe.HX.6", "Maqe.HX.7", "Maqe.HX.8")

all_data_mo1 <- all_data_mo1 %>% select(-one_of(columns_to_remove))
all_data_mo1


# Use filter() to retain only the defined rows
m_mo <- "TraitData-M.csv"
mt_mo<- read.csv(m_mo, header = TRUE, row.names = 1)

mt_mo

mt_mo <- mt_mo %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_mo

mt_mo1 = filter(mt_mo, Treatment == "CD1" | Treatment == "HD1") 
mt_mo1$SampleNames

counts<-all_data_mo1
nrow(counts)  ##Stayed at 5166 genes. For maqe dataset. 
colnames(counts)

Heat <- mt_mo1$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 
 
dds_mo1<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_mo1)) >= 10
dds_mo1 <- dds_mo1[keep,]
dds_mo1
#4773 genes left. 

## Check the size factors
dds_mo1 <- estimateSizeFactors(dds_mo1)
dds_mo1 <- estimateDispersions(dds_mo1)
sizeFactors(dds_mo1)
colSums(counts(dds_mo1))
colSums(counts(dds_mo1, normalized=T))
plotDispEsts(dds_mo1)


##calculate DESEQ
dds_mo1 <- DESeq(dds_mo1)
res_mo1 <- results(dds_mo1)
res_mo1
data_mo1 <- data.frame(res_mo1)
data_mo1 <- rownames_to_column(data_mo1, var = "rownames")

data_mo1$rownames
head(data_mo1)

summary(res_mo1)
##Reduced ortholog gene set identified 9 upregulated genes and 7 downregulated.

sum(res_mo1$padj < 0.1, na.rm=TRUE)


###Saving data table
data_mo1 <- data_mo1 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_mo1)

top <- 16

Up-regulated and Down-regulated and sorting by the adjusted p-value. 
top_genes_mo1 <- bind_rows(
  data_mo1 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
  data_mo1 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
)

save(top_genes_mo1, file = "topgenes-mo1.RData")

top_genes_mo1$rownames

##Maqe Day 3
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/Amil-Maqe")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Maqe_orthocounts_am.tab"  # Use the actual file name and extension
all_data_mo3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_mo3
colnames(all_data_mo3)
columns_to_remove <- c("Maqe.C1.1", "Maqe.C1.2", "Maqe.C1.3", "Maqe.C1.4", "Maqe.C1.5", "Maqe.C1.6", "Maqe.C1.7",
                       "Maqe.C1.8", "Maqe.CX.1", "Maqe.CX.2", "Maqe.CX.3", "Maqe.CX.4", "Maqe.CX.5",
                       "Maqe.CX.6", "Maqe.CX.7", "Maqe.CX.8", "Maqe.H3.1", "Maqe.HX.1", "Maqe.HX.2",
                       "Maqe.HX.3", "Maqe.HX.4", "Maqe.HX.5", "Maqe.HX.6", "Maqe.HX.7", "Maqe.HX.8", "Maqe.H1.1", 
                       "Maqe.H1.2", "Maqe.H1.3", "Maqe.H1.4",
                        "Maqe.H1.5","Maqe.H1.6", "Maqe.H1.7", "Maqe.C3.4", "Maqe.C3.5" )

all_data_mo3 <- all_data_mo3 %>% select(-one_of(columns_to_remove))
all_data_mo3


# Use filter() to retain only the defined rows
m_mo <- "TraitData-M.csv"
mt_mo <- read.csv(m_mo, header = TRUE, row.names = 1)

mt_mo

mt_mo <- mt_mo %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_mo

mt_mo3 = filter(mt_mo, Treatment == "CD3" | Treatment == "HD3") 
mt_mo3$SampleNames

counts<-all_data_mo3
nrow(counts)  ##Stayed at 5166 genes. For maqe dataset. 
colnames(counts)

Heat <- mt_mo3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 


dds_mo3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_mo3)) >= 10
dds_mo3 <- dds_mo3[keep,]
dds_mo3
#4627 genes left. 


##calculate DESEQ
dds_mo3 <- DESeq(dds_mo3)
res_mo3 <- results(dds_mo3)
res_mo3
data_mo3 <- data.frame(res_mo3)
data_mo3 <- rownames_to_column(data_mo3, var = "rownames")

data_m3$rownames
head(data_m3)

summary(res_mo3)
##No up or down regulated genes 

sum(res_m3$padj < 0.1, na.rm=TRUE)

##Maqe Day 17
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/Amil-Maqe")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Maqe_orthocounts_am.tab"  # Use the actual file name and extension
all_data_mo17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_mo17
colnames(all_data_mo17)
columns_to_remove <- c("Maqe.C1.1", "Maqe.C1.2", "Maqe.C1.3", "Maqe.C1.4", "Maqe.C1.5", "Maqe.C1.6",
                       "Maqe.C1.7", "Maqe.C1.8", "Maqe.C3.1", "Maqe.C3.2", "Maqe.C3.3", "Maqe.C3.4",
                       "Maqe.C3.5", "Maqe.C3.6", "Maqe.C3.7", "Maqe.C3.8", "Maqe.H1.1", "Maqe.H1.2", "Maqe.H1.3",
                       "Maqe.H1.4", "Maqe.H1.5", "Maqe.H1.6", "Maqe.H1.7", "Maqe.H3.1", "Maqe.H3.2", "Maqe.H3.3",
                       "Maqe.H3.4", "Maqe.H3.5",
                       "Maqe.H3.6", "Maqe.H3.7", "Maqe.H3.8", "Maqe.H3.9", "Maqe.CX.8")

all_data_mo17 <- all_data_mo17 %>% select(-one_of(columns_to_remove))
all_data_mo17


# Use filter() to retain only the defined rows
m_mo <- "TraitData-M.csv"
mt_mo <- read.csv(m_mo, header = TRUE, row.names = 1)

mt_mo

mt_mo <- mt_mo %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_mo

mt_mo17 = filter(mt_mo, Treatment == "CD17" | Treatment == "HD17") 
mt_mo17$SampleNames

counts<-all_data_mo17
nrow(counts)  ##Stayed at 5166 genes. For maqe dataset. 
colnames(counts)

Heat <- mt_mo17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

 
dds_mo17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_mo17)) >= 10
dds_mo17 <- dds_mo17[keep,]
dds_mo17
#4671 genes left. 


##calculate DESEQ
dds_mo17 <- DESeq(dds_mo17)

res_mo17 <- results(dds_mo17)
res_mo17
data_mo17 <- data.frame(res_mo17)
data_mo17 <- rownames_to_column(data_mo17, var = "rownames")

data_mo17$rownames
head(data_mo17)

summary(res_mo17)
##Reduced ortholog gene set identified 48 upregulated genes and 25 downregulated.

sum(res_mo17$padj < 0.1, na.rm=TRUE)


###Saving datatable
data_mo17 <- data_mo17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_mo17)

top <- 73

Up-regulated and Down-regulated and sorting by the adjusted p-value. 
top_genes_mo17 <- bind_rows(
  data_mo17 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
  data_mo17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(top),
)

save(top_genes_mo17, file = "topgenes-mo17.RData")

###Check over lap between ortholog lists
inner_join(top_genes_ao1, top_genes_ao3, by = "rownames") ##nothing shared
inner_join(top_genes_ao1, top_genes_ao17, by = "rownames") ##nothing shared
inner_join(top_genes_ao1, top_genes_mo1, by = "rownames") ##1  ortholog shared - downregulated in both species
inner_join(top_genes_ao1, top_genes_mo17, by = "rownames") ##No ortholog shared
inner_join(top_genes_ao3, top_genes_ao17, by = "rownames") ##No ortholog shared
inner_join(top_genes_ao3, top_genes_mo1, by = "rownames") ##No ortholog shared
inner_join(top_genes_ao3, top_genes_mo17, by = "rownames") ##No ortholog shared 
inner_join(top_genes_ao17, top_genes_mo17, by = "rownames") ##3 othologs shared - upregulated in both species


###Heat maps 
library(pheatmap)

vst_ao17 <- vst(dds_ao17)
sig <- data_ao17 %>% filter(padj < 0.1)
mat <- assay(vst_ao17)[rownames(sig), ]
m_ao_D17$Treatment_Thermal <- factor(m_ao_D17$Treatment_Thermal, levels = c("Control", "Heat"))
mat_ao17 <- mat[, order(m_ao_D17$Treatment_Thermal)]
con_ao17 <- m_ao_D17[order(m_ao_D17$Treatment_Thermal), ]


pheatmap(
  mat_ao17,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = FALSE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)


##amil d3


vst_a3 <- vst(dds_a3)
sig <- data_a3 %>% filter(padj < 0.1)
mat <- assay(vst_a3)[rownames(sig), ]
pheatmap(
  mat,
  color = rev(colorRampPalette(c("orange", "white", "turquoise"))(100)),
  cluster_cols = TRUE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row"
)

##maqe d17
vst_mo17 <- vst(dds_mo17)
sig <- data_mo17 %>% filter(padj < 0.1)
mat <- assay(vst_mo17)[sig$rownames, ]
mt_mo17$Treatment_Thermal <- factor(mt_mo17$Treatment_Thermal, levels = c("Control", "Heat"))
mat_mo17 <- mat[, order(mt_mo17$Treatment_Thermal)]
con_mo17 <- mt_mo17[order(mt_mo17$Treatment_Thermal), ]

pheatmap(
  mat_mo17,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = TRUE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)

