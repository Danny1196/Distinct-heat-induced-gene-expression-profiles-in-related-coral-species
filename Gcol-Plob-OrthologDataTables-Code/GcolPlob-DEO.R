#####DESEQ2
BiocManager::install("WGCNA", force = TRUE)
install.packages("WGCNA")   # WGCNA is available on CRAN
library(tidyverse)
library(DESeq2)
library(dplyr)
library(vctrs)
library(tidyr)
##Gcol Day 1
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/Gcol-Plob")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Gcol_orthocounts_pg.tab"  # Use the actual file name and extension
all_data_go1<- read.table(file_name, header = TRUE, row.names = 1)
head(all_data_go1)
colnames(all_data_go1)
columns_to_remove <- c("Gcol.C3.1", "Gcol.C3.2", "Gcol.C3.3", "Gcol.C3.4",
                       "Gcol.H3.1", "Gcol.H3.2", "Gcol.C3.1", "Gcol.C3.2",
                       "Gcol.C3.3", "Gcol.C3.4", "Gcol.CX.1", "Gcol.CX.2", 
                       "Gcol.CX.3", "Gcol.CX.4", "Gcol.CX.5", "Gcol.CX.6", "Gcol.HX.1",
                        "Gcol.HX.2", "Gcol.HX.3", "Gcol.HX.4")
all_data_go1 <- all_data_go1 %>% select(-one_of(columns_to_remove))
colnames(all_data_go1)


# Use filter() to retain only the defined rows
m_go <- "TraitData-gcol.csv"
mt_go <- read.csv(m_go, header = TRUE, row.names = 1)

mt_go

mt_go <- mt_go %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_go1 = filter(mt_go, Treatment == "CD1" | Treatment == "HD1") 

mt_go1<- mt_go1 %>% filter(SampleNames!= "Gcol.C1.5")
##C1.5 was mislabeled and og part of the Plob dataset. Need to retrieve the counts file. For now will move forward.  


mt_go1$SampleNames

counts<-all_data_go1
nrow(counts)  ##Stayed at 5468 genes. For gcol dataset. 
colnames(counts)

Heat <- mt_go1$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_go1<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_go1)) >= 10
dds_go1 <- dds_go1[keep,]
dds_go1
##down to 4543 genes. 

##calculate DESEQ
dds_go1 <- DESeq(dds_go1)

## Check the size factors
sizeFactors(dds_go1)
colSums(counts(dds_go1))
colSums(counts(dds_go1, normalized=T))
plotDispEsts(dds_go1)
res_go1 <- results(dds_go1)
res_go1


summary(res_go1)

##No up or downregulated genes in day 1 gcol

##Gcol Day 3
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/Gcol-Plob/")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Gcol_orthocounts_pg.tab"  # Use the actual file name and extension
all_data_go3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_go3
colnames(all_data_go3)
columns_to_remove <- c("Gcol.CX.1", "Gcol.CX.2", "Gcol.CX.3", "Gcol.CX.4", "Gcol.CX.5", "Gcol.CX.6","Gcol.H1.1", "Gcol.H1.2", "Gcol.H1.3", "Gcol.H1.4", "Gcol.H1.5","Gcol.C1.1", "Gcol.C1.2","Gcol.C1.3", "Gcol.C1.4", "Gcol.CX.3",  "Gcol.HX.1", "Gcol.HX.2", "Gcol.HX.3", "Gcol.HX.4")

all_data_go3 <- all_data_go3 %>% select(-one_of(columns_to_remove))
colnames(all_data_go3)

# Use filter() to retain only the defined rows
m_go <- "TraitData-gcol.csv"
mt_go <- read.csv(m_go, header = TRUE, row.names = 1)

mt_go

mt_go <- mt_go %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_go3 = filter(mt_go, Treatment == "CD3" | Treatment == "HD3") 

mt_go3$SampleNames

counts<-all_data_go3
nrow(counts)  ##Stayed at 5468 genes. For amil dataset. 
colnames(counts)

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

##down to 4266 genes. 

##calculate DESEQ
dds_go3 <- DESeq(dds_go3)

## Check the size factors
sizeFactors(dds_go3)
colSums(counts(dds_go3))
colSums(counts(dds_go3, normalized=T))
plotDispEsts(dds_go3)
res_go3 <- results(dds_go3)
res_go3

summary(res_go3)

##Only 9 upregulated genes , 33 downregulated genes at Day3. 
sum(res_go3$padj < 0.1, na.rm=TRUE)

data_go3 <- data.frame(res_go3)

data_go3 <- rownames_to_column(data_go3, var = "rownames")
head(data_go3)

##Just 3 upregulated genes. 
###save data tables
data_go3 <- data_go3 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_go3)


topgo <- 42

# getting top ortholog data table 
top_genes_go3 <- bind_rows(
  data_go3 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topgo),
  data_go3 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topgo)
)

top_genes_go3

#save top gene table 
save(top_genes_go3, file = "topgenes-go3.RData")

##Gcol Day 17
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/Gcol-Plob/")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Gcol_orthocounts_pg.tab"  # Use the actual file name and extension
all_data_go17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_go17
colnames(all_data_go17)
columns_to_remove <- c("Gcol.H1.1", "Gcol.H1.2", "Gcol.H1.3", "Gcol.H1.4", "Gcol.H1.5",
                       "Gcol.H3.1", "Gcol.H3.2", "Gcol.C1.1", "Gcol.C1.2", "Gcol.C1.3", "Gcol.C1.4", "Gcol.C3.1", "Gcol.C3.2",
                       "Gcol.C3.3", "Gcol.C3.4", "Gcol.CX.3")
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
nrow(counts)  ##Stayed at 5468 genes. For amil dataset. 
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
##down to 5059 genes. 

##calculate DESEQ
dds_go17 <- DESeq(dds_go17)

## Check the size factors
sizeFactors(dds_go17)
colSums(counts(dds_go17))
colSums(counts(dds_go17, normalized=T))
plotDispEsts(dds_go17)
res_go17 <- results(dds_go17)
res_go17

summary(res_go17)


##Only 3 upregulated genes in this dataset
sum(res_go17$padj < 0.1, na.rm=TRUE)

head(res[order(res$padj),], 10)

data_go17 <- data.frame(res_go17)

data_go17 <- rownames_to_column(data_go17, var = "rownames")
head(data_go17)

##Just 3 upregulated genes. 
data_go17 <- data_go17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_go17)

topgo <- 3
# getting top ortholog tables
top_genes_go17 <- bind_rows(
  data_go17 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topgo),
  data_go17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topgo)
)

top_genes_go17

save(top_genes_go17, file = "topgenes-go17.RData")


##Plob Day 1
##Plob Day 1
# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Plob_orthocounts_gp.tab"  # Use the actual file name and extension
all_data_p1 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_p1
colnames(all_data_p1)
columns_to_remove <- c( "Plob.CX.1", "Plob.CX.2", "Plob.CX.3", "Plob.CX.4",
                          "Plob.CX.5", "Plob.CX.6","Plob.C3.1", "Plob.C3.2", "Plob.C3.3",
                        "Plob.C3.4", "Plob.C3.5", "Plob.C3.6", "Plob.C3.7", "Plob.H3.1",
                        "Plob.H3.2", "Plob.H3.3", "Plob.H3.4", "Plob.H3.5", "Plob.H3.6", "Plob.H3.7",
                        "Plob.H3.8", "Plob.HX.1", "Plob.HX.1", "Plob.HX.2", "Plob.HX.3", "Plob.C1.2", "Plob.H1.2"  )

all_data_p1 <- all_data_p1 %>% select(-one_of(columns_to_remove))
all_data_p1


# Use filter() to retain only the defined rows
m_p <- "TraitData-plob.csv"
mt_p <- read.csv(m_p, header = TRUE, row.names = 1)

mt_p

mt_p <- mt_p %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_p

mt_p1 = filter(mt_p, Treatment == "CD1" | Treatment == "HD1") 
mt_p1$SampleNames

counts<-all_data_p1
nrow(counts)  ##Stayed at 5470 genes. For plob dataset. 

Heat <- mt_p1$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 
 
dds_p1<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_p1)) >= 10
dds_p1<- dds_p1[keep,]
dds_p1
#3486 genes remaining. 

##calculate DESEQ
dds_p1 <- DESeq(dds_p1)

## Check the size factors
sizeFactors(dds_p1)
colSums(counts(dds_p1))
colSums(counts(dds_p1, normalized=T))
plotDispEsts(dds_p1)
res_p1 <- results(dds_p1)
res_p1

summary(res_p1)
###No up or downregulated genes at Day 1

##Plob Day3

file_name <- "Plob_orthocounts_gp.tab"  # Use the actual file name and extension
all_data_p3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_p3
colnames(all_data_p3)
columns_to_remove <- c( "Plob.CX.1", "Plob.CX.2", "Plob.CX.3", "Plob.CX.4",
                        "Plob.CX.5", "Plob.CX.6", "Plob.C1.1", "Plob.C1.2", "Plob.C1.3", "Plob.C3.1", "Plob.H1.1", "Plob.H1.2",
                        "Plob.H1.3", "Plob.H1.4", "Plob.H1.5", "Plob.H1.6", "Plob.H1.7", "Plob.HX.1", "Plob.HX.2", "Plob.HX.3")

all_data_p3 <- all_data_p3 %>% dplyr::select(-one_of(columns_to_remove))
all_data_p3


# Use filter() to retain only the defined rows
m_p <- "TraitData-plob.csv"
mt_p <- read.csv(m_p, header = TRUE, row.names = 1)

mt_p

mt_p <- mt_p %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_p

mt_p3 = filter(mt_p, Treatment == "CD3" | Treatment == "HD3") 
mt_p3$SampleNames

counts<-all_data_p3
nrow(counts)  ##Stayed at 5470 genes. For amil dataset. 
colnames(counts)

Heat <- mt_p3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_p3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_p3)) >= 10
dds_p3 <- dds_p3[keep,]
dds_p3
#4166 genes remaining. 

##calculate DESEQ
dds_p3 <- DESeq(dds_p3)

## Check the size factors
sizeFactors(dds_p3)
colSums(counts(dds_p3))
colSums(counts(dds_p3, normalized=T))
plotDispEsts(dds_p3)
res_p3 <- results(dds_p3)
res_p3

summary(res_p3)

##No up or downregulated genes. 

##Day 17 
# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Plob_orthocounts_gp.tab"  # Use the actual file name and extension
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
nrow(counts)  ##Stayed at 5470 genes. For plob dataset. 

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
#2614 genes remaining. 

##calculate DESEQ
dds_p17 <- DESeq(dds_p17)


## Check the size factors
sizeFactors(dds_p17)
colSums(counts(dds_p17))
colSums(counts(dds_p17, normalized=T))
plotDispEsts(dds_p17)
res_p17 <- results(dds_p17)
res_p17

summary(res_p17)

sum(res_p17$padj < 0.1, na.rm=TRUE)
##27 genes upregulated , 3 downregulated.

data_p17 <- data.frame(res_p17)
data_p17 <- rownames_to_column(data_p17, var = "rownames")

head(data_p17)

data_p17 <- data_p17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_p17)

topp <- 30

# data table for top orthologs
top_genes_pg17 <- bind_rows(
  data_p17%>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topp),
  data_p17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topp)
)


save(top_genes_pg17, file = "topgenes-pg17.RData")


###Seeing overlap between top genes 
load("topgenes-pg17.RData")
load("topgenes-go3.RData")
load("topgenes-go17.RData")

inner_join(top_genes_go3, top_genes_go17, by = "rownames") ##nothing shared
inner_join(top_genes_go3, top_genes_pg17, by = "rownames") ##nothing shared
inner_join(top_genes_go17, top_genes_pg17, by = "rownames") ##nothing shared 

###LFC Heatmaps
##gcol d3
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


##gcol d17


vst_g17 <- vst(dds_go17)
sig <- data_go17 %>% filter(padj < 0.1)
mat <- assay(vst_g17)[rownames(sig), ]
mt_go17$Treatment_Thermal <- factor(mt_go17$Treatment_Thermal, levels = c("Control", "Heat"))
mat_g17 <- mat[, order(mt_go17$Treatment_Thermal)]
con_g17 <- mt_go17[order(mt_go17$Treatment_Thermal), ]
pheatmap(
  mat_g17,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = FALSE,  
  show_colnames = TRUE, 
  scale = "row"
)




##plob d17
#vst_p17 <- vst(dds_p17)
vst_p17 <- varianceStabilizingTransformation(dds_p17)
data_p17 <- rownames_to_column(data_p17, var = "rownames")
sig <- data_p17 %>% filter(padj < 0.1)
mat <- assay(vst_p17)[sig$rownames, ]
mt_p17$Treatment_Thermal <- factor(mt_p17$Treatment_Thermal, levels = c("Control", "Heat"))
mat_p17 <- mat[, order(mt_p17$Treatment_Thermal)]
con_p17 <- mt_p17[order(mt_p17$Treatment_Thermal), ]




pheatmap(
  mat_p17,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = TRUE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)