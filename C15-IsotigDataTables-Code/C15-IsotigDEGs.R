#####DESEQ2
library(tidyverse)
library(DESeq2)
library(dplyr)
library(vctrs)
library(tidyr)
##Amil C15 Day 1
setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/C15")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Amil_C15counts.txt"  # Use the actual file name and extension
file_name <- "AllCounts_AmilC15.tab"  # Use the actual file name and extension

all_data_ac1<- read.table(file_name, header = TRUE, row.names = 1)
colnames(all_data_ac1)
columns_to_remove <- c("Amil.C3.1_mapC15","Amil.HX.1_mapC15", "Amil.CX.1_mapC15", "Amil.CX.2_mapC15", "Amil.CX.3_mapC15", "Amil.CX.4_mapC15", "Amil.CX.5_mapC15", "Amil.CX.6_mapC15", "Amil.HX.2_mapC15", "Amil.HX.3_mapC15", "Amil.HX.4_mapC15", "Amil.C3.2_mapC15", "Amil.H3.1_mapC15", "Amil.H3.2_mapC15", "Amil.H3.3_mapC15", "Amil.H3.4_mapC15", "Amil.H3.5_mapC15", "Amil.C3.3_mapC15", "Amil.C3.4_mapC15",  "Amil_C3.1_mapC15", "Amil_C3.2_mapC15", "Amil.H1.2_mapC15")
all_data_ac1 <- all_data_ac1 %>% dplyr::select(-one_of(columns_to_remove))
colnames(all_data_ac1)
# Use filter() to retain only the defined rows
m_ac15 <- "TraitData-amilC15.csv"
met_ac15 <- read.csv(m_ac15, header = TRUE, row.names = 1)

m_ac15_D1 = filter(met_ac15, Treatment == "CD1" | Treatment == "HD1") 
m_ac15_D1$SampleNames

counts<-all_data_ac1
nrow(counts) # 18685 with combo mapped method.
colnames(all_data_ac1)
colnames(counts)
rownames(m_ac15_D1)

Heat <- m_ac15_D1$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 


dds_ac1<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_ac1)) >= 10
dds_ac1 <- dds_ac1[keep,]
dds_ac1
##Dropped to 8280 with combo mapping

##calculate DESEQ
dds_ac1 <- DESeq(dds_ac1)
## Check the size factors
sizeFactors(dds_ac1)
colSums(counts(dds_ac1))
plotDispEsts(dds_ac1)
res_ac1 <- results(dds_ac1)
res_ac1

summary(res_ac1)
sum(res_ac1$padj < 0.1, na.rm=TRUE)
###No differential Gene expression

##Day 3 comparisons
# Define the rows to retain (e.g., rows with IDs 2, 4, and 6). 
file_name <- "Amil_C15counts.txt"  # Use the actual file name and extension
file_name <- "AllCounts_AmilC15.tab" 
all_data_ac3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_ac3
colnames(all_data_ac3)
columns_to_remove <- c("Amil.C3.2_mapC15", "Amil_C3.1_mapC15", "Amil.C3.1_mapC15", "Amil.C1.1_mapC15", "Amil.C1.2_mapC15", "Amil.C1.3_mapC15", "Amil.C1.4_mapC15", "Amil.H1.1_mapC15", "Amil.H1.2_mapC15", "Amil.H1.3_mapC15", "Amil.H1.4_mapC15", "Amil.H1.5_mapC15", "Amil.HX.1_mapC15", "Amil.CX.1_mapC15", "Amil.CX.2_mapC15", "Amil.CX.3_mapC15", "Amil.CX.4_mapC15", "Amil.CX.5_mapC15", "Amil.CX.6_mapC15", "Amil.HX.2_mapC15", "Amil.HX.3_mapC15", "Amil.HX.4_mapC15", "Amil_H1.2_mapC15")
all_data_ac3 <- all_data_ac3 %>% dplyr::select(-one_of(columns_to_remove))
colnames(all_data_ac3)
# Use filter() to retain only the defined rows
m_a <- "TraitData-AmilC15.csv"
met_a <- read.csv(m_a, header = TRUE, row.names = 1)

m_ac15_D3 = filter(met_a, Treatment == "CD3" | Treatment == "HD3") 
m_ac15_D3

counts<-all_data_ac3
nrow(counts)  ##18685 genes
colnames(all_data_ac3)

Heat <- m_ac15_D3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_ac3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_ac3)) >= 10
dds_ac3 <- dds_ac3[keep,]
dds_ac3
##Down to 8362 with combo mapping 

##calculate DESEQ
dds_ac3 <- DESeq(dds_ac3)
## Check the size factors
sizeFactors(dds_ac3)
colSums(counts(dds_ac3))
plotDispEsts(dds_ac3)
res_ac3 <- results(dds_ac3)
res_ac3

summary(res_ac3)
sum(res_ac3$padj < 0.1, na.rm=TRUE)
### DR = 19, UR = 8

data_ac3 <- data.frame(res_ac3)
data_ac3 <- rownames_to_column(data_ac3, var = "rownames")

head(data_ac3)

data_ac3 <- data_ac3 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_ac3)

topa27 <- 27

top_genes_ac15_3 <- bind_rows(
  data_ac3 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topa27),
  data_ac3 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topa27)
)

save(top_genes_ac15_3, file = "top_genes-ac15_3.RData")

write.csv(top_genes_ac15_3, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/C15/top_genes_ac15_3.csv")


# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Amil_C15counts.txt"  # Use the actual file name and extension
file_name <- "AllCounts_AmilC15.tab" 

all_data_ac17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_ac17
colnames(all_data_ac17)
columns_to_remove <- c("Amil_H1.2_mapC15", "Amil.HX.1_mapC15", "Amil.C3.1_mapC15", "Amil_C3.1_mapC15", "Amil_C3.2_mapC15", "Amil.C1.1_mapC15", "Amil.C1.2_mapC15", "Amil.C1.3_mapC15", "Amil.C1.4_mapC15", "Amil.C3.2_mapC15", "Amil.C3.3_mapC15", "Amil.C3.4_mapC15", "Amil.H1.1_mapC15", "Amil.H1.2_mapC15", "Amil.H1.3_mapC15", "Amil.H1.4_mapC15", "Amil.H1.5_mapC15", "Amil.H3.1_mapC15", "Amil.H3.2_mapC15", "Amil.H3.3_mapC15", "Amil.H3.4_mapC15", "Amil.H3.5_mapC15")
all_data_ac17 <- all_data_ac17 %>% dplyr::select(-one_of(columns_to_remove))
colnames(all_data_ac17)
# Use filter() to retain only the defined rows
m_a <- "TraitData-amil.csv"
met_a <- read.csv(m_a, header = TRUE, row.names = 1)

m_ac15_D17 = filter(met_a, Treatment == "CD17" | Treatment == "HD17") 
m_ac15_D17$SampleNames

counts<-all_data_ac17
nrow(counts)  ##Stayed at 18685 genes. For amil dataset. 
colnames(all_data_ac17)

Heat <- m_ac15_D17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_ac15_17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_ac15_17)) >= 10
dds_ac15_17 <- dds_ac15_17[keep,]
dds_ac15_17
##9146 genes left after filtering 

##calculate DESEQ
dds_ac15_17 <- DESeq(dds_ac15_17)

## Check the size factors
sizeFactors(dds_ac15_17)
colSums(counts(dds_ac15_17))
plotDispEsts(dds_ac15_17)
res_ac15_17 <- results(dds_ac15_17)
res_ac15_17

summary(res_ac15_17)
sum(res_ac15_17$padj < 0.1, na.rm=TRUE)
# Up is 113 now and down is 19. 
data_ac15_17 <- data.frame(res_ac15_17)
data_ac15_17 <- rownames_to_column(data_ac15_17, var = "rownames")

head(data_ac15_17)

data_ac15_17 <- data_ac15_17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_ac15_17)

topa17 <- 132

top_genes_ac15_17 <- bind_rows(
  data_ac15_17 %>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topa17),
  data_ac15_17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topa17)
)


save(top_genes_ac15_17, file = "top_genes-ac15_17.RData")

write.csv(top_genes_ac15_17, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/C15/top_genes_ac15_17.csv")

df_sorted <- top_genes_ac15_17[order(top_genes_ac15_17$rownames), ]

up_genes <- df_sorted[df_sorted$Expression == "Up-regulated", ]
down_genes <- df_sorted[df_sorted$Expression == "Down-regulated", ]
am17_up <- up_genes$rownames
am17_down <- down_genes$rownames

write.csv(am17_up, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/C15/AmC15-D17-upreg.csv")
write.csv(am17_down, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/C15/AmC15-D17-dreg.csv")

##Plob Day 1
##Plob Day 1
# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Plob_C15counts.txt"  # Use the actual file name and extension
file_name <- "AllCounts_PlobC15.tab" 

all_data_pc15_1 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_pc15_1
colnames(all_data_pc15_1)
columns_to_remove <- c( "Plob.CX.4_mapC15", "Plob.CX.1_mapC15", "Plob.CX.15_mapC15", "Plob.CX.2_mapC15", "Plob.CX.3_mapC15", "Plob.CX.4",
                        "Plob.CX.5_mapC15", "Plob.CX.6_mapC15","Plob.C3.1_mapC15", "Plob.C3.2_mapC15", "Plob.C3.3_mapC15",
                        "Plob.C3.4_mapC15", "Plob.C3.5_mapC15", "Plob.C3.6_mapC15", "Plob.C3.7_mapC15", "Plob.H3.1_mapC15",
                        "Plob.H3.2_mapC15", "Plob.H3.3_mapC15", "Plob.H3.4_mapC15", "Plob.H3.5_mapC15", "Plob.H3.6_mapC15", "Plob.H3.7_mapC15",
                        "Plob.H3.8_mapC15", "Plob.HX.1_mapC15", "Plob.C3.2_mapC15", "Plob.HX.1_mapC15", "Plob.HX.2_mapC15", "Plob.HX.3_mapC15", "Plob.C1.2_mapC15", "Plob.H1.2_mapC15"  )

all_data_pc15_1 <- all_data_pc15_1 %>% dplyr::select(-one_of(columns_to_remove))
colnames(all_data_pc15_1)

all_data_pc15_1


# Use filter() to retain only the defined rows
m_pc15 <- "TraitData-plob.csv"
mt_pc15 <- read.csv(m_p, header = TRUE, row.names = 1)

mt_pc15

mt_pc15 <- mt_pc15 %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_pc15

mt_pc15 = filter(mt_pc15, Treatment == "CD1" | Treatment == "HD1") 
rownames(mt_pc15)
mt_pc15$SampleNames

counts<-all_data_pc15_1
colnames(counts)
nrow(counts)
colnames(counts)  ## 19002 for combo mapping. 

Heat <- mt_pc15$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_pc15_1<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_pc15_1)) >= 10
dds_pc15_1<- dds_pc15_1[keep,]
dds_pc15_1
# 7872 after combo mapping

##calculate DESEQ
dds_pc15_1 <- DESeq(dds_pc15_1)

## Check the size factors
sizeFactors(dds_pc15_1)
colSums(counts(dds_pc15_1))
colSums(counts(dds_pc15_1, normalized=T))
plotDispEsts(dds_pc15_1)
res_pc15_1 <- results(dds_pc15_1)
res_pc15_1

summary(res_pc15_1)
###No up or downregulated genes at Day 1

##Plob Day3

file_name <- "Plob_C15counts.txt"  # Use the actual file name and extension
file_name <- "AllCounts_PlobC15.tab" 

all_data_pc15_3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_pc15_3
colnames(all_data_pc15_3)
columns_to_remove <- c("Plob.C3.5_mapC15", "Plob.CX.1_mapC15", "Plob.C3.2_mapC15" , "Plob.CX.1_mapC15", "Plob.CX.2_mapC15", "Plob.CX.3_mapC15", "Plob.CX.4_mapC15",
                        "Plob.CX.5_mapC15", "Plob.CX.6_mapC15", "Plob.C1.1_mapC15", "Plob.C1.2_mapC15", "Plob.C1.3_mapC15", "Plob.C3.1_mapC15", "Plob.H1.1_mapC15", "Plob.H1.2_mapC15",
                        "Plob.H1.3_mapC15", "Plob.H1.4_mapC15", "Plob.H1.5_mapC15", "Plob.H1.6_mapC15", "Plob.H1.7_mapC15", "Plob.HX.1_mapC15", "Plob.HX.2_mapC15", "Plob.HX.3_mapC15")

all_data_pc15_3 <- all_data_pc15_3 %>% dplyr::select(-one_of(columns_to_remove))
colnames(all_data_pc15_3)


# Use filter() to retain only the defined rows
m_p <- "TraitData-plob2.csv"
mt_p <- read.csv(m_p, header = TRUE, row.names = 1)

mt_p

mt_p <- mt_p %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_p

mt_pc15_3 = filter(mt_p, Treatment == "CD3" | Treatment == "HD3") 
mt_pc15_3$SampleNames

counts<-all_data_pc15_3
nrow(counts)  ##Stayed at 19002 genes.  
colnames(counts)

Heat <- mt_pc15_3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_pc15_3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_pc15_3)) >= 10
dds_pc15_3 <- dds_pc15_3[keep,]
dds_pc15_3
 ##7523 gees remaining

##calculate DESEQ
dds_pc15_3 <- DESeq(dds_pc15_3)

## Check the size factors
sizeFactors(dds_pc15_3)
colSums(counts(dds_pc15_3))
colSums(counts(dds_pc15_3, normalized=T))
plotDispEsts(dds_pc15_3)
res_pc15_3 <- results(dds_pc15_3)
res_pc15_3

summary(res_pc15_3)

##No up or downregulated genes. with combo map as well.  

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "Plob_C15counts.txt"  # Use the actual file name and extension
file_name <- "AllCounts_PlobC15.tab" 

all_data_pc17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_pc17
colnames(all_data_pc17)
columns_to_remove <- c( "Plob.CX.1_mapC15","Plob.C3.2_mapC15", "Plob.CX.1_mapC15", "Plob.C1.1_mapC15", "Plob.C1.2_mapC15", "Plob.C1.3_mapC15", "Plob.C3.1_mapC15", "Plob.C3.2_mapC15", "Plob.C3.3_mapC15",
                        "Plob.C3.4_mapC15", "Plob.C3.5_mapC15", "Plob.C3.6_mapC15", "Plob.C3.7_mapC15", "Plob.H1.1_mapC15", "Plob.H1.2_mapC15",
                        "Plob.H1.3_mapC15", "Plob.H1.4_mapC15", "Plob.H1.5_mapC15", "Plob.H1.6_mapC15", "Plob.H1.7_mapC15", "Plob.H3.1_mapC15",
                        "Plob.H3.2_mapC15", "Plob.H3.3_mapC15", "Plob.H3.4_mapC15", "Plob.H3.5_mapC15", "Plob.H3.6_mapC15", "Plob.H3.7_mapC15",
                        "Plob.H3.8_mapC15", "Plob.HX.1_mapC15", "Plob.CX.5_mapC15")

all_data_pc17 <- all_data_pc17 %>% dplyr::select(-one_of(columns_to_remove))
all_data_pc17
colnames(all_data_pc17)

# Use filter() to retain only the defined rows
m_p <- "TraitData-plob2.csv"
mt_p <- read.csv(m_p, header = TRUE, row.names = 1)

mt_p

mt_p <- mt_p %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_p

mt_pc15_17 = filter(mt_p, Treatment == "CD17" | Treatment == "HD17") 
mt_pc15_17$SampleNames

counts<-all_data_pc17
nrow(counts)  ##Stayed at 19002 genes. For C15 Plob dataset. 
colnames(counts)

Heat <- mt_pc15_17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_pc15_17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_pc15_17)) >= 10
dds_pc15_17 <- dds_pc15_17[keep,]
dds_pc15_17
##7053 genes remaining after combo mapping

##calculate DESEQ
dds_pc15_17 <- DESeq(dds_pc15_17)

## Check the size factors
sizeFactors(dds_pc15_17)
colSums(counts(dds_pc15_17))
colSums(counts(dds_pc15_17, normalized=T))
plotDispEsts(dds_pc15_17)
res_pc15_17 <- results(dds_pc15_17)
res_pc15_17

summary(res_pc15_17)

sum(res_pc15_17$padj < 0.1, na.rm=TRUE)
###136 genes upregulated and 71 downregulated 

data_pc15_17 <- data.frame(res_pc15_17)
data_pc15_17 <- rownames_to_column(data_pc15_17, var = "rownames")

head(data_pc15_17)

###Volcano Plot
data_pc15_17 <- data_pc15_17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_pc15_17)

topp <- 207

top_genes_pc15_17 <- bind_rows(
  data_pc15_17%>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topp),
  data_pc15_17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topp)
)

save(top_genes_pc15_17, file = "top_genes_pc15_17.RData")
write.csv(top_genes_pc15_17, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/C15/top_genes_pc15_17.csv")

df_sorted <- top_genes_pg17[order(top_genes_pg17$rownames), ]

up_genes <- df_sorted[df_sorted$Expression == "Up-regulated", ]
down_genes <- df_sorted[df_sorted$Expression == "Down-regulated", ]

pg17_up <- up_genes$rownames
pg17_down <- down_genes$rownames

write.csv(pg17_up, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/C15/PlobC15-D17-upreg.csv")
write.csv(pg17_down, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/C15/PlobC15-D17-dreg.csv")

inner_join(top_genes_ac15_3, top_genes_ac15_17, by = "rownames")
##No shared isotigs between day 3 amil-c15 deg and day 17 amil-c15 deg

inner_join(top_genes_ac15_3, top_genes_pc15_17, by = "rownames")
##Three shared DEGs in day 3 amil-c15 and day 17 amil-c15. Same directions Up, down , down for isogroups in this order:
##isogroup - 12174 # no annotation, 19411 ##no annotation, 16834 ##Cytochrome c oxidase subunit 3

inner_join(top_genes_ac15_17, top_genes_pc15_17, by = "rownames")
##Three shared DEGs in day 3 amil-c15 and day 17 amil-c15. Same directions Up, down , down for isogroups in this order:
##isogroup - 14449 ##no annoataion, 7311 ##no annoatation, 20120 ##no annoataion 

##Venn Diagram for C15 comparions 3x3
install.packages("ggVennDiagram")
library("ggVennDiagram")

ortholog_list <- list(
  AmilC15_D3 = top_genes_ac15_3$rownames,
  AmilC15_D17= top_genes_ac15_17$rownames,
  PlobC15_D17 = top_genes_pc15_17$rownames
)

ggVennDiagram(ortholog_list) +
  scale_fill_gradient(low = "white", high = "goldenrod4")

##Heat maps C15 Amil D17
vst_ac15_17 <- vst(dds_ac15_17)
data_ac15_17 <- data.frame(res_ac15_17)
#data_ac17 <- rownames_to_column(data_ac17, var = "rownames")
sigac15_17 <- data_ac15_17 %>% filter(padj < 0.1)
mat <- assay(vst_ac15_17)[rownames(sigac15_17), ]
m_ac15_D17$Treatment_Thermal <- factor(m_ac15_D17$Treatment_Thermal, levels = c("Control", "Heat"))
mat_ac15_17 <- mat[, order(m_ac15_D17$Treatment_Thermal)]
con_ac15_17 <- m_ac15_D17[order(m_ac15_D17$Treatment_Thermal), ]

pheatmap(
  mat_ac15_17,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = FALSE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)


###heat map for C15 Plob d17
vst_c15_p17 <- vst(dds_pc15_17)
sig <- data_pc15_17 %>% filter(padj < 0.1)
mat <- assay(vst_c15_p17)[rownames(sig), ]
mt_pc15_17$Treatment_Thermal <- factor(mt_pc15_17$Treatment_Thermal, levels = c("Control", "Heat"))
mat_pc15_17 <- mat[, order(mt_pc15_17$Treatment_Thermal)]
con_pc15_17 <- mt_pc15_17[order(mt_pc15_17$Treatment_Thermal), ]


pheatmap(
  mat_pc15_17,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = FALSE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)