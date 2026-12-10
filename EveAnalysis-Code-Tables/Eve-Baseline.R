library(ape)
library(ggplot2)
library(MASS)
library(dplyr)
library(DESeq2)
library(ape)
library(evemodel)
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

##Added all Gast samples to be removed. Take off Gast samples to return to total sample set.
columns_to_remove_b <- grep("H1|H3|HX|C1|C3",colnames(all_data), value = TRUE)

##for just control dataset
all_data_cx <- dplyr::select(all_data, -dplyr::any_of(columns_to_remove_b))

length(all_data_cx)
##32 total day 17 control samples
#all_data <- all_data %>% select(-one_of(columns_to_remove))

head(all_data_cx)
length(all_data_cx[,1]) # 7180 orthologs when using all_seq2ortho.tsv
names(all_data_cx)
##removed samples.

m <- "TraitData-batch1.csv"
meta <- read.csv(m, header = TRUE, row.names = 1)

meta
##Need to change the SamplesNames from Sp-D-Num to Sp.D.Num

meta <- meta %>%
  mutate(SampleNames = gsub("-", ".", SampleNames))

sort(meta$SampleNames)

##for control meta
meta$Day
mt_control = filter(meta, ThermalTreatment == "C")
mt_control_d17 = filter(mt_control, Day == "17")
#alternative method. Try not filtering and see what happens.

counts_cx_eve<-all_data_cx
nrow(counts_cx_eve)  ##7180 orthos.
colnames(counts_cx_eve)

##I know there are 2565 orthologs shared between the 6 ortholog files but four samples in this updated dataset got annotated to ortho2seq file that can have unique orthologs for one species and not the other. Should still capture the shared 2665 but have to remove instances where those four samples only have counts and everything else is zero'd

sample_count <- rowSums(counts_cx_eve > 0)
counts_cx_filtered <- counts_cx_eve[sample_count > 4, ]
nrow(counts_cx_filtered) ##Only 2564 orthos


##This is a part where you can make the conditional binary for each variable I want to introduce into the analysis. I think I'll skip for now

###DESeq design with Species + Day * Heat to control for species
#control/baseline dataset
conditions <- mt_control_d17
#control
conditions$Heat<- factor(mt_control_d17$ThermalTreatment, levels = c("C")) #baseline
#control
conditions$Day  <- factor(mt_control_d17$Day, levels = c("17"))
##for either treatment conditions
conditions$Species <- factor(mt_control_d17$Species, levels = c("Amil", "Gach", "Gast", "Gcol", "Maqe", "Plob"))

rownames(conditions) <- conditions$SampleNames

counts_cx_filtered <- counts_cx_filtered[, rownames(conditions)]

identical(rownames(conditions), colnames(counts_cx_filtered))

##for either baseline data structure
dds_allsp<-DESeqDataSetFromMatrix(countData=counts_cx_filtered,colData=conditions, design = ~ Species)

#keep <- rowSums(counts(dds_allsp)) >= 10
#dds_allsp <- dds_allsp[keep,]
#dds_allsp filtering does not change ortholog number

##using both terms for deseq and combat+deseq
dds_allsp <- DESeq(dds_allsp)

##Make real species tree
tree_full <- read.tree("RAxML_bipartitions.bootStrap.newick") #From Dixon Github and Dixon and Kenkel 2019
plot(tree_full)

##Its a multitreephylo

length(tree_full)

##89 trees there is only one usable one though
valid_idx <- which(sapply(tree_full, function(tr) {
  inherits(tr, "phylo") &&
    !any(is.na(tr$tip.label)) &&
    length(tr$tip.label) >= 6
}))

valid_idx


tree_use <- tree_full[[valid_idx]]

##Trimmed it to only usable tree and a single phylo or just phylo class data structure
class(tree_use)

keep <- c("Maequitube", "Amillepora", "Plobata", "Gcolumna", "Gacrhelia", "Gastreata")

##Reduced Tree
drop <- setdiff(tree_use$tip.label, keep)

tree_6 <- drop.tip(tree_use, drop)
plot(tree_6)

##Last thing is I need the genus species names to match my four letter codes downstream

name_map <- c(
  "Amillepora"   = "Amil",
  "Maequitube" = "Maqe",
  "Plobata"      = "Plob",
  "Gcolumna"   = "Gcol",
  "Gacrhelia"   = "Gach",
  "Gastreata"  = "Gast"
)

tree_6$tip.label <- name_map[ tree_6$tip.label ]

tree_6$tip.label
plot(tree_6)

##Getting results for All Species

vsd_all <- vst(dds_allsp, blind = FALSE)
expr_all <- assay(vsd_all)

head(rownames(expr_all))

library(dplyr)

colSpecies <- dds_allsp$Species
length(colSpecies) == ncol(expr_all)
unique(colSpecies)
colSpecies <- factor(colSpecies, levels = tree_6$tip.label)


##Have to identify individual betas
res_all_6_Control_d17 <- betaSharedTest(
  tree       = tree_6,
  gene.data  = expr_all,
  colSpecies = colSpecies
)


##load baseline eve
load(file = "res_all_6_controld17.Rdata")
res_all_6_Control_d17
##overall eve results
LRT_deg  <- res_all_6_Control_d17$LRT
pval_all_lrt5 <- pchisq(LRT_deg , df = 1, lower.tail = FALSE)
LRT_deg

pvals <- pchisq(LRT_deg, df = 1, lower.tail = FALSE)
sig_indices <- which(pvals < 0.05)
sig_LRT_deg <- LRT_deg[sig_indices]
length(sig_LRT_deg)
##147 shared orthologs are significant for heat eve

sig_pvals <- pchisq(sig_LRT_deg, df = 1, lower.tail = FALSE)
paj<- p.adjust(sig_pvals)
length(paj)

##combine eve table with deseq results able
##Day 17
eve_table_control17 <- data.frame(
  gene       = rownames(expr_all),
  beta       = res_all_6_Control_d17$indivBetaRes$par[, "beta"],
  LL_indiv   = res_all_6_Control_d17$indivBetaRes$ll,
  LL_shared  = res_all_6_Control_d17$sharedBetaRes$ll,
  LRT        = res_all_6_Control_d17$LRT,
  pvalue     = pchisq(res_all_6_Control_d17$LRT, df = 1, lower.tail = FALSE)
)


# Add divergence index (theta)
eve_table_control17$theta <- abs(eve_table_control17$LL_indiv - eve_table_control17$LL_shared)

# Classify genes by β regime
eve_table_control17$beta_regime <- ifelse(eve_table_control17$beta < 1, "Shared / Adaptive (βi < 1)",
                                "Plastic / Divergent (βi > 1)")

# classify significance
eve_table_control17$signif <- eve_table_control17$pvalue < 0.05


# β regime classification ONLY for significant genes
eve_table_control17$beta_regime <- ifelse(eve_table_control17$beta < 1,
                                "Shared / Adaptive (βi < 1)",
                                "Plastic / Divergent (βi > 1)")

theta_thresh <- median(eve_table_control17$theta)
###~0.578

##Subset by adaptive or plastic for gene ontology
eve_shared_control_17 <- subset(eve_table_control17, signif & beta < 1)

eve_plastic_control_17 <- subset(eve_table_control17, signif & beta > 1)


ggplot(eve_table_control17, aes(x = theta, y = beta)) +

  # 1. grey background for non-significant genes
  geom_point(data = subset(eve_table_control17, !signif),
             color = "grey42", alpha = 0.5, size = 1.5) +

  # 2. color significant genes by β regime
  geom_point(data = subset(eve_table_control17, signif),
             aes(color = beta_regime),
             alpha = 0.9, size = 2.5) +

  # 3. β = 1, separator line
  geom_hline(yintercept = 1, linetype = "dashed", color = "black") +

  # 4. θ separator line (even if only sig genes are high θ)
  geom_vline(xintercept = theta_thresh, linetype = "dashed", color = "black") +

  # 5. quadrant labels
 # annotate("text", x = theta_thresh * 0.5, y = 0.5,
  #         label = "Low θ\nShared / Adaptive",
   #        color = "grey30", size = 4) +
  #annotate("text", x = theta_thresh * 0.5, y = 2,
   #        label = "Low θ\nPlastic / Divergent",
    #       color = "grey30", size = 4) +
  #annotate("text", x = theta_thresh * 1.5, y = 0.5,
   #        label = "High θ\nShared / Adaptive",
    #       color = "grey30", size = 4) +
  #annotate("text", x = theta_thresh * 1.5, y = 2,
   #        label = "High θ\nPlastic / Divergent",
    #       color = "grey30", size = 4) +

  # 6. optional: highlight specific orthologs
 # geom_point(data = subset(eve_table, gene %in% highlight_genes),
  #           color = "black", size = 3.5) +
  #geom_text(data = subset(eve_table, gene %in% highlight_genes),
   #         aes(label = gene),
    #        vjust = -1, size = 3.5, color = "black") +

  # 7. log scaling
  scale_x_log10() +
  scale_y_log10() +

  # 8. color palette for β regimes
  scale_color_manual(values = c(
    "Shared / Adaptive (βi < 1)"   = "midnightblue",
    "Plastic / Divergent (βi > 1)" = "firebrick"
  )) +

  labs(title = "Significant EVE Orthologs by βi Regime with θ quadrant separation",
       x = expression(theta~"(divergence index, log10 scale)"),
       y = expression(beta~"(species-specific expression effect, log10 scale)"),
       color = "βi Regime") +
  theme_minimal(base_size = 14)


##evetables
write.csv(eve_table_control17, "C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/eve-allorthos-baselined17.csv")
write.csv(eve_shared_control_17, "C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/eve-shared-allorthos-baselined17.csv")
write.csv(eve_plastic_control_17, "C:/Users/danie/OneDrive/Documents/USC_CEE_Lab/Symbiosis_GE/BetweenSpeciesAnalysis/eve-plastic-allorthos-baselined17.csv")
