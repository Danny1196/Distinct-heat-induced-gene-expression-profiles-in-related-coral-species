##Gach D1 Day 1
##Gach D1 Day 1

setwd("C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/D1")

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "AllCounts-GachD1.tab" 

all_data_gd1_1 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_gd1_1
colnames(all_data_gd1_1)

columns_to_remove <- c("Gach.C1.4", "Gach.C3.7", "Gach.C3.1", "Gach.C3.4", "Gach.C3.5", "Gach.C3.6", "Gach.CX.1", "Gach.CX.2",
                                 "Gach.CX.3", "Gach.CX.4", "Gach.CX.5", "Gach.CX.6", "Gach.CX.7",  "Gach.H3.1",  "Gach.H3.2",  "Gach.H3.3",
                                 "Gach.H3.4", "Gach.H3.5", "Gach.H3.6", "Gach.HX.1", "Gach.HX.2", "Gach.HX.3",
                                 "Gach.HX.4", "Gach.HX.5", "Gach.H3.7", "Gach.C3.2", "Gach.C3.3", "Gach.H1.5", "Gach.H1.6" )

all_data_gd1_1 <- all_data_gd1_1 %>% dplyr::select(-one_of(columns_to_remove))
colnames(all_data_gd1_1)

all_data_gd1_1

# Use filter() to retain only the defined rows
m_gd1 <- "TraitData_gach.csv"
mt_gd1 <- read.csv(m_gd1, header = TRUE, row.names = 1)

mt_gd1

mt_gd1 <- mt_gd1 %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_gd1

mt_gd1_1 = filter(mt_gd1, Treatment == "CD1" | Treatment == "HD1") 
rownames(mt_gd1_1)
mt_gd1_1$SampleNames

counts<-all_data_gd1_1
colnames(counts)
nrow(counts) ##34427 genes in this dataset
colnames(counts)  

Heat <- mt_gd1_1$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gd1_1<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gd1_1)) >= 10
dds_gd1_1<- dds_gd1_1[keep,]
dds_gd1_1
#20102 genes remaining. 

##calculate DESEQ
dds_gd1_1 <- DESeq(dds_gd1_1)

## Check the size factors
sizeFactors(dds_gd1_1)
colSums(counts(dds_gd1_1))
colSums(counts(dds_gd1_1, normalized=T))
plotDispEsts(dds_gd1_1)
res_gd1_1 <- results(dds_gd1_1)
res_gd1_1

summary(res_gd1_1)
##1 downregulated genes at Day 1

data_d1 <- data.frame(res_gd1_1)
data_d1 <- rownames_to_column(data_d1, var = "rownames")

head(data_d1)

data_d1 <- data_d1 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_d1)

topp <- 1

top_genes_d1 <- bind_rows(
  data_d1%>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topp),
  data_d1 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topp)
)

save(top_genes_d1, file = "top_genes_d1_1.RData")

##Gach D1 Day3

file_name <- "Gach_D1counts.txt"  # Use the actual file name and extension
file_name <- "AllCounts_GachD1.tab" 

all_data_gdl_3 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_gdl_3
colnames(all_data_gdl_3)
columns_to_remove <- c("Gach.C1.2", "Gach.H1.7","Gach.H1.8", "Gach.H1.9", "Gach.H1.1", "Gach.H1.2", "Gach.H1.3",  "Gach.H1.4", "Gach.C1.1", 
                       "Gach.C1.3","Gach.C1.4", "Gach.C1.5","Gach.C1.6", "Gach.C1.7", "Gach.HX.1", "Gach.HX.2", "Gach.HX.3",
                       "Gach.HX.4", "Gach.HX.5", "Gach.CX.1", "Gach.CX.2","Gach.CX.3", "Gach.CX.4", "Gach.CX.5", "Gach.CX.6", 
                       "Gach.CX.7", "Gach.H1.5", "Gach.H1.6", "Gach.C3.2", "Gach.C3.3")

all_data_gdl_3 <- all_data_gdl_3 %>% dplyr::select(-one_of(columns_to_remove))
colnames(all_data_gdl_3)


# Use filter() to retain only the defined rows
m_gd1 <- "TraitData_gach.csv"
mt_gd1 <- read.csv(m_gd1, header = TRUE, row.names = 1)

mt_gd1

mt_gd1 <- mt_gd1 %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_gd1

mt_gdl_3 = filter(mt_gd1, Treatment == "CD3" | Treatment == "HD3") 
mt_gdl_3$SampleNames

counts<-all_data_gdl_3
nrow(counts)  ##34427 genes left. 
colnames(counts)

Heat <- mt_gdl_3$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gdl_3<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gdl_3)) >= 10
dds_gdl_3 <- dds_gdl_3[keep,]
dds_gdl_3
#18471 genes remaining. 

##calculate DESEQ
dds_gdl_3 <- DESeq(dds_gdl_3)

## Check the size factors
sizeFactors(dds_gdl_3)
colSums(counts(dds_gdl_3))
colSums(counts(dds_gdl_3, normalized=T))
plotDispEsts(dds_gdl_3)
res_gdl_3 <- results(dds_gdl_3)
res_gdl_3

summary(res_gdl_3)
##No up or downregulated genes. 

# Define the rows to retain (e.g., rows with IDs 2, 4, and 6)
file_name <- "AllCounts-GachD1.tab" 

all_data_gdl17 <- read.table(file_name, header = TRUE, row.names = 1)
all_data_gdl17
colnames(all_data_gdl17)
columns_to_remove <- c("Gach.C1.2", "Gach.H1.7","Gach.H1.8", "Gach.H1.9", "Gach.H1.1", "Gach.H1.2", "Gach.H1.3",  "Gach.H1.4", "Gach.C1.1", 
                       "Gach.C1.3","Gach.C1.4", "Gach.C1.5","Gach.C1.6", "Gach.C1.7", "Gach.H1.5", "Gach.H1.6", "Gach.C3.2", "Gach.C3.3",
                       "Gach.C3.7", "Gach.C3.1", "Gach.C3.4", "Gach.C3.5", "Gach.C3.6", "Gach.H3.1",  "Gach.H3.2",  "Gach.H3.3",
                       "Gach.H3.4", "Gach.H3.5", "Gach.H3.6", "Gach.H3.7", "Gach.HX.1")
all_data_gdl17 <- all_data_gdl17 %>% dplyr::select(-one_of(columns_to_remove))
all_data_gdl17
colnames(all_data_gdl17)

# Use filter() to retain only the defined rows
m_gd1 <- "TraitData_gach.csv"
mt_gd1 <- read.csv(m_p, header = TRUE, row.names = 1)

mt_gd1

mt_gd1 <- mt_gd1 %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

mt_gd1

mt_gd1_17 = filter(mt_gd1, Treatment == "CD17" | Treatment == "HD17") 
mt_gd1_17$SampleNames

counts<-all_data_gdl17
nrow(counts)  ##34427 genes in dataset.
colnames(counts)

Heat <- mt_gd1_17$Treatment
conditions=data.frame(cbind(Heat))
conditions$Heat<-as.factor(conditions$Heat)
head(conditions)
summary(conditions)

ncol(counts) == nrow(conditions) 

dds_gdl_17<-DESeqDataSetFromMatrix(countData=counts,colData=conditions,design = ~Heat)

keep <- rowSums(counts(dds_gdl_17)) >= 10
dds_gdl_17 <- dds_gdl_17[keep,]
dds_gdl_17
##19277 genes remaining. 

##calculate DESEQ
dds_gdl_17 <- DESeq(dds_gdl_17)

## Check the size factors
sizeFactors(dds_gdl_17)
colSums(counts(dds_gdl_17))
colSums(counts(dds_gdl_17, normalized=T))
plotDispEsts(dds_gdl_17)
res_gdl_17 <- results(dds_gdl_17)
res_gdl_17

summary(res_gdl_17)

sum(res_gdl_17$padj < 0.1, na.rm=TRUE)
###876 genes upregulated and 67 downregulated 

data_gdl_17 <- data.frame(res_gdl_17)
data_gdl_17 <- rownames_to_column(data_gdl_17, var = "rownames")

head(data_gdl_17)

data_gdl_17 <- data_gdl_17 %>%
  mutate(
    Expression = case_when(log2FoldChange >= log(1) & padj <= 0.1 ~ "Up-regulated",
                           log2FoldChange <= -log(1) & padj <= 0.1 ~ "Down-regulated",
                           TRUE ~ "Unchanged")
  )
head(data_gdl_17)

topp <- 943

top_genes_gdl_17 <- bind_rows(
  data_gdl_17%>%
    filter(Expression == 'Up-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topp),
  data_gdl_17 %>%
    filter(Expression == 'Down-regulated') %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    head(topp)
)

df_sorted <- top_genes_gdl_17[order(top_genes_pg17$rownames), ]

up_genes <- df_sorted[df_sorted$Expression == "Up-regulated", ]
down_genes <- df_sorted[df_sorted$Expression == "Down-regulated", ]

gdl_17_up <- up_genes$rownames
gdl_17_down <- down_genes$rownames


write.csv(gdl_17_up, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/D1/gach-D1-upreg.csv")
write.csv(gdl_17_down, file="C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/D1/gach-D1-dreg.csv")

inner_join(top_genes_gdl_17, top_genes_d1, by = "rownames")
##No shared gens between day 1 and 17

###heat map for C15 Plob d17
vst_d1_g17 <- vst(dds_gdl_17)
sig <- data_gdl_17 %>% filter(padj < 0.1)
mat <- assay(vst_d1_g17)[rownames(sig), ]
mt_gdl_17$Treatment_Thermal <- factor(mt_gdl_17$Treatment_Thermal, levels = c("Control", "Heat"))
mat_gdl_17 <- mat[, order(mt_gdl_17$Treatment_Thermal)]
con_gdl_17 <- mt_gdl_17[order(mt_gdl_17$Treatment_Thermal), ]


pheatmap(
  mat_gdl_17,
  color = rev(colorRampPalette(c("coral4", "coral3",  "white",  "darkslategray1", "darkslategray"))(100)),
  cluster_cols = FALSE,   # keeps your thermal order
  show_colnames = TRUE, 
  scale = "row",
  fontsize_row = 6,
  fontsize_col = 10
)
