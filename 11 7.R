# Step 345 = Differential gene expression data preprocessing, Step 8 = Functional enrichment analysis data preprocessing
# 1. Install/Load R packages----

# Install BiocManager package
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", ask = F, update = F)
}

# Install limma package
if (!requireNamespace("limma", quietly = TRUE)) {
  install.packages("limma", ask = F, update = F)
}


if (!requireNamespace("DEGSeq2", quietly = TRUE)) {
  install.packages("DEGSeq2", ask = F, update = F)
}


if (!requireNamespace("edgeR", quietly = TRUE)) {
  install.packages("edgeR", ask = F, update = F)
}


if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
  install.packages("clusterProfiler", ask = F, update = F)
}


if (!requireNamespace("GEOquery", quietly = TRUE)) {
  install.packages("GEOquery", ask = F, update = F)
}


if (!requireNamespace("genefilter", quietly = TRUE)) {
  install.packages("genefilter", ask = F, update = F)
}


if (!requireNamespace("GEO2R", quietly = TRUE)) {
  install.packages("GEO2R", ask = F, update = F)
}

BiocManager::install("GEOquery", ask = F, update = F)
BiocManager::install("genefilter", ask = F, update = F)
BiocManager::install("DESeq2", ask = F, update = F)
BiocManager::install("venn", ask = F, update = F)
BiocManager::install("org.Hs.eg.db", ask = F, update = F)

# Load R packages
library(ggplot2)
library(BiocManager)
library(GEOquery)
library(tidyverse)
library(pheatmap)
library(limma)
library(genefilter)
library(dplyr)
library(DESeq2)
library(venn)
library(org.Hs.eg.db)
library(clusterProfiler)
library(org.Hs.eg.db)  # Human database, replace with org.Mm.eg.db for mouse
library(enrichplot)    # For advanced visualization
library(dplyr)
library(VennDiagram)



##### Set error messages to English for easier Google searching
Sys.setenv(LANGUAGE = "en")
##### Prevent character conversion to factor
options(stringsAsFactors = FALSE)
setwd("D:\\7 18 zhiwang tangniaobing\\shengxingfengxi fuxian\\2025 11 7")

getwd()
# 2. Data download----

# Input data information ()
GEO_id1 <- "GSE95849"
GPL_num1 <- "GPL22448"
SMname1 <- "GSE95849_series_matrix.txt.gz"
GEO_id2 <- "GSE80178"
GPL_num2 <- "GPL16686"
SMname2 <- "GSE80178_series_matrix.txt.gz"

options(timeout = 600)

# Microarray data download
chip_project1 <- getGEO(GEO = GEO_id1, destdir = '.', getGPL = F)
ann_info1 <- getGEO(GEO = GPL_num1, destdir = ".")

chip_project2 <- getGEO(GEO = GEO_id2, destdir = '.', getGPL = F)
ann_info2 <- getGEO(GEO = GPL_num2, destdir = ".")



# 3. Extract clinical information and expression matrix----
Input_sm1 <- getGEO(filename = SMname1, getGPL = F)# Extract microarray data information to Input_sm
pd_info1 <- pData(Input_sm1)      # Extract clinical information from Input_sm
expr1 <- exprs(Input_sm1)         # Extract expression matrix from Input_sm
Input_sm2 <- getGEO(filename = SMname2, getGPL = F)# Extract microarray data information to Input_sm
pd_info2 <- pData(Input_sm2)      # Extract clinical information from Input_sm
expr2 <- exprs(Input_sm2)

# Extract annotation information from platform file
Meta(ann_info1)$title
anno_geoquery1 <- Table(ann_info1)
Meta(ann_info2)$title
anno_geoquery2 <- Table(ann_info2)


# Data evaluation required before data mapping
library(RColorBrewer)                               # A package for R color schemes
# Select 1 color from Set2 palette (here selecting the first one, can change [1] to other indices like [2])
single_color <- brewer.pal(6, "Set2")[1]  
single_color2 <- brewer.pal(6, "Set2")[2]  

# Repeat this color, number of times equals number of boxplots (original code has 8, use 8 directly; or use length(expr1) to match automatically)
colors <- rep(single_color, length(expr1))
colors2 <- rep(single_color2, length(expr2))

# Draw boxplots (all boxplots are the same color at this time)
# 2. Adjust plot margins (key: increase bottom margin, set to 8 here, adjust as needed)
par(mar = c(8, 4, 2, 2))  # Order: bottom, left, top, right

# 3. Draw boxplots
boxplot(expr1, las = 2, outline = F, col = colors)
boxplot(expr2, las = 2, outline = F, col = colors)

expr1 <- log2(expr1 + 1)

# Whether data normalization is needed
library(limma)
expr1 <- normalizeBetweenArrays(expr1)
expr2 <- normalizeBetweenArrays(expr2)
boxplot(expr1, las = 2, outline = F, col = colors2)
boxplot(expr2, las = 2, outline = F, col = colors2)

# If data has errors, the final differential analysis results are also unreliable!!!!


# Extract annotation information from platform file in advance. Note!! The names of id and gene symbol are different in different places, must be changed!!!
probe2symbol1 <- anno_geoquery1[, c("ID", "Gene_symbol")] 
colnames(probe2symbol1) <- c("PROBE_ID", "SYMBOL_ID")
probe2symbol2 <- anno_geoquery2[, c("ID", "GB_ACC")] 
colnames(probe2symbol2) <- c("PROBE_ID", "SYMBOL_ID")

# Define a function for ID conversion

p2g <- function(expr, probe2symbol) { 
  library(dplyr)
  library(tibble)
  library(tidyr)
  expr <- as.data.frame(expr)
  p2g_expr <- expr %>% 
    rownames_to_column(var = "PROBE_ID") %>%                    # Merge probe information
    inner_join(probe2symbol, by = "PROBE_ID") %>%               # Remove redundant information
    dplyr::select(-PROBE_ID) %>%                                       # Rearrange
    dplyr::select(SYMBOL_ID, everything()) %>%                  # Calculate average (the dot here represents data from previous step)
    mutate(rowMean = rowMeans(.[grep("GSM", names(.))])) %>%    # Remove NA in symbol
    filter(!is.na(SYMBOL_ID))%>%                               # Sort expression average from large to small
    arrange(desc(rowMean)) %>%                                  # Keep first symbol
    distinct(SYMBOL_ID, .keep_all = T) %>%                      # Reverse selection to remove rowMean column
    dplyr::select(-rowMean) %>%                                 # Column names become row names
    column_to_rownames(var = "SYMBOL_ID")
  p2g_expr <- p2g_expr[-1, ]
  save(p2g_expr, file = "p2g_expr.Rdata")
  return(p2g_expr)
}

# 4. Microarray annotation---- 
expr_anno1 <- p2g(expr1, probe2symbol1)
expr_anno2 <- p2g(expr2, probe2symbol2)









# Install and load AnnotationDbi and annotation package
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("AnnotationDbi", "org.Hs.eg.db"))  # For mouse, change to org.Mm.eg.db
library(AnnotationDbi)
library(org.Hs.eg.db)

# 1. Process row names (remove version numbers)
ids <- rownames(expr_anno2)
ids_no_version <- gsub("\\..*", "", ids)

# 2. Convert RefSeq → Gene Symbol
symbol <- mapIds(
  org.Hs.eg.db,           # Annotation library (human)
  keys = ids_no_version,  # IDs to convert (version numbers removed)
  column = "SYMBOL",      # Target field (Gene Symbol)
  keytype = "REFSEQ",     # Input ID type (RefSeq mRNA)
  multiVals = "first"     # Take first result for multiple matches
)

# 3. Handle unmatched IDs (keep original RefSeq name)
symbol[is.na(symbol)] <- ids_no_version[is.na(symbol)]
# Add numeric suffixes to duplicate gene symbols
make_unique_names <- function(names) {
  counts <- table(names)
  duplicates <- names[duplicated(names)]
  
  for (dup in unique(duplicates)) {
    dup_indices <- which(names == dup)
    suffix <- paste0("_", 1:length(dup_indices))
    names[dup_indices] <- paste0(names[dup_indices], suffix)
  }
  
  return(names)
}

# Process duplicate gene symbols
unique_symbols <- make_unique_names(symbol)

# Replace row names
rownames(expr_anno2) <- unique_symbols

# View processing results
head(unique_symbols)









# Sample organization and grouping
group_info1 <- as.data.frame(cbind(pd_info1$geo_accession, pd_info1$characteristics_ch1)) # Get grouping information
group_info2 <- as.data.frame(cbind(pd_info2$geo_accession, pd_info2$title)) # Get grouping information

#### Go find grouping information in pd_info!!!!!
colnames(group_info1) <- c("Id", "group")  # Modify column names
group_info1 <- group_info1[order(group_info1[, 2]), ]
colnames(group_info2) <- c("Id", "group")  # Modify column names
group_info2 <- group_info2[order(group_info2[, 2]), ]

write.csv(group_info1, file = "Group_info1.csv")      
write.csv(group_info2, file = "Group_info2.csv")  

# Manually organize Group_info.csv and get sample1 and sample2 files
Diabetic_peripheral_neuropathy<- as.data.frame(read.table(file = "sample1.txt"))
diabetes_mellitus<- as.data.frame(read.table(file = "sample2.txt"))
Diabetic_Foot_Ulcer<- as.data.frame(read.table(file = "sample3.txt"))
Diabetic_Foot_Skin<- as.data.frame(read.table(file = "sample4.txt"))


colnames(Diabetic_peripheral_neuropathy) <- c("Diabetic_peripheral_neuropathy")
colnames(diabetes_mellitus) <- c("diabetes_mellitus")
colnames(Diabetic_Foot_Ulcer) <- c("Diabetic_Foot_Ulcer")
colnames(Diabetic_Foot_Skin) <- c("Diabetic_Foot_Skin")

Diabetic_peripheral_neuropathy_num <- length(Diabetic_peripheral_neuropathy$Diabetic_peripheral_neuropathy)
diabetes_mellitus_num <- length(diabetes_mellitus$diabetes_mellitus)
Diabetic_Foot_Ulcer_num <- length(Diabetic_Foot_Ulcer$Diabetic_Foot_Ulcer)
Diabetic_Foot_Skin_num <- length(Diabetic_Foot_Skin$Diabetic_Foot_Skin)

Total_info1 <- c(Diabetic_peripheral_neuropathy$Diabetic_peripheral_neuropathy, diabetes_mellitus$diabetes_mellitus)
Total_info2 <- c(Diabetic_Foot_Ulcer$Diabetic_Foot_Ulcer, Diabetic_Foot_Skin$Diabetic_Foot_Skin)

# 5. Expression matrix rearrangement----
# The value 20149 below is obtained by dim(expr_anno1)[1]
dim(expr_anno1)[1]
dim(expr_anno2)[1]
out_exp_counts1 <- as.data.frame(c(1:20149))
out_exp_counts2 <- as.data.frame(c(1:16346))

# for loop to reorder expression matrix
for (each in Total_info1) {
  out_exp_counts1 <- cbind(out_exp_counts1, subset(expr_anno1, select = c(each)))
}
for (each in Total_info2) {
  out_exp_counts2 <- cbind(out_exp_counts2, subset(expr_anno2, select = c(each)))
}
out_exp_counts1 <- out_exp_counts1[, -1]
out_exp_counts2 <- out_exp_counts2[, -1]
















# 6. Differential gene expression analysis (limma)----
# Input parameters
logFoldChange <- 0.5
adjustP <- 0.05
conNum1 <- diabetes_mellitus_num
treatNum1 <- Diabetic_peripheral_neuropathy_num
conNum2 <- Diabetic_Foot_Skin_num
treatNum2 <- Diabetic_Foot_Ulcer_num

modType1 <- factor(
  c(rep("Diabetic_peripheral_neuropathy", treatNum1), 
    rep("diabetes_mellitus", conNum1)),
  levels = c("Diabetic_peripheral_neuropathy", "diabetes_mellitus")  # Explicitly specify level order
)
design1 <- model.matrix(~0 + modType1)  # Directly use modType1 (with explicitly controlled levels)
colnames(design1) <- c("Diabetic_peripheral_neuropathy", "diabetes_mellitus")
cont.matrix1 <- makeContrasts(Diabetic_peripheral_neuropathy-diabetes_mellitus, levels = design1)

# Build contrast matrix for comparison: tumor vs normal
modType2 <- c(rep("Diabetic_Foot_Ulcer", treatNum2), rep("Diabetic_Foot_Skin", conNum2))
design2 <- model.matrix(~0 + factor(modType2))
colnames(design2) <- c("Diabetic_Foot_Ulcer", "Diabetic_Foot_Skin")
cont.matrix2 <- makeContrasts(Diabetic_Foot_Ulcer-Diabetic_Foot_Skin, levels = design2)

# Found out_exp_counts1 hasn't been log transformed, now perform log transformation
out_exp_counts_log2_1 <- out_exp_counts1

# Verify conversion result (ensure no negative numbers)
# Check if any negative numbers exist (should return FALSE)
any(out_exp_counts_log2_1[, -1] < 0, na.rm = TRUE)  # If there's gene ID column, exclude first column

# View converted data range (usually between 0~20)
summary(as.vector(as.matrix(out_exp_counts_log2_1[, -1])))  # Exclude gene ID column
summary(as.vector(as.matrix(out_exp_counts2[, -1])))  # Exclude gene ID column

# Model fitting
fit.1 <- lmFit(out_exp_counts_log2_1, design1)     # Linear model fitting
fit.2 <- lmFit(out_exp_counts2, design2)

fit2.1 <- contrasts.fit(fit.1, cont.matrix1)
fit2.2 <- contrasts.fit(fit.2, cont.matrix2)

fit2.1 <- eBayes(fit2.1)         # Bayesian model fitting
fit2.2 <- eBayes(fit2.2)    

# [All] differential genes (result output)
res_DEG1 <- topTable(fit2.1, adjust = 'fdr', number = Inf)
res_DEG2 <- topTable(fit2.2, adjust = 'fdr', number = Inf)

write.csv(res_DEG1, file = "res_DEG1.csv")
write.csv(res_DEG2, file = "res_DEG2.csv")

write.csv(out_exp_counts1, file = "out_exp_counts1.csv")

# [Significant] differentially expressed genes (result output)
res_DEG_sig1 <- res_DEG1[with(res_DEG1, (abs(logFC) > logFoldChange & adj.P.Val < adjustP )), ]
res_DEG_sig2 <- res_DEG2[with(res_DEG2, (abs(logFC) > logFoldChange & adj.P.Val < 0.05 )), ]
res_DEG_sig1.1 <- res_DEG1[with(res_DEG1, (abs(logFC) > 2 & adj.P.Val < adjustP )), ]
res_DEG_sig2.2 <- res_DEG2[with(res_DEG2, (abs(logFC) > 2 & adj.P.Val < adjustP )), ]

res_DEG_sig1 <- rbind(id = colnames(res_DEG_sig1), res_DEG_sig1)
res_DEG_sig2 <- rbind(id = colnames(res_DEG_sig2), res_DEG_sig2)

res_DEG_sig1 <- res_DEG_sig1[-1, ]
res_DEG_sig2 <- res_DEG_sig2[-1, ]

write.csv(res_DEG_sig1, file = "res_DEG_sig1.csv")
write.table(res_DEG_sig1, file = "res_DEG_sig1.txt", sep = "\t", quote = F, col.names = F)
write.csv(res_DEG_sig2, file = "res_DEG_sig2.csv")
write.table(res_DEG_sig2, file = "res_DEG_sig2.txt", sep = "\t", quote = F, col.names = F)





















gene_up2 <- subset(res_DEG_sig2, adj.P.Val < 0.05 & logFC > 0)
gene_down2 <- subset(res_DEG_sig2, adj.P.Val < 0.05 & logFC < 0)


# Up-regulated and down-regulated genes
gene_up1 <- subset(res_DEG_sig1, adj.P.Val < adjustP & logFC > 0)
gene_up2 <- subset(res_DEG_sig2, adj.P.Val < adjustP & logFC > 0)

gene_down1 <- subset(res_DEG_sig1, adj.P.Val < adjustP & logFC < 0)
gene_down2 <- subset(res_DEG_sig2, adj.P.Val < adjustP & logFC < 0)

write.table(gene_up1, file = "GSE95849_up.txt", sep = "\t", quote = F, col.names = F) 
write.table(gene_down1, file = "GSE95849_down.txt", sep = "\t", quote = F, col.names = F)
write.table(gene_up2, file = "GSE80178_up.txt", sep = "\t", quote = F, col.names = F) 
write.table(gene_down2, file = "GSE80178_down.txt", sep = "\t", quote = F, col.names = F)




gene_up_sig1 <- subset(res_DEG1, adj.P.Val < adjustP & logFC > logFoldChange)
gene_up_sig2 <- subset(res_DEG2, adj.P.Val < adjustP & logFC > logFoldChange)

gene_down_sig1 <- subset(res_DEG1, adj.P.Val < adjustP & logFC < (-logFoldChange))
gene_down_sig2 <- subset(res_DEG2, adj.P.Val < adjustP & logFC < (-logFoldChange))

write.table(gene_up_sig1, file = "GSE95849_sig_up.txt", sep = "\t", quote = F, col.names = F)
write.table(gene_down_sig1, file = "GSE95849_sig_down.txt", sep = "\t", quote = F, col.names = F)
write.table(gene_up_sig2, file = "GSE80178_sig_up.txt", sep = "\t", quote = F, col.names = F)
write.table(gene_down_sig2, file = "GSE80178_sig_down.txt", sep = "\t", quote = F, col.names = F)


# Draw volcano plot of differentially expressed genes
xMax1 <- max(abs(res_DEG1$logFC))
xMax2 <- max(abs(res_DEG2$logFC))

yMax1 <- max(-log10(res_DEG1$adj.P.Val))
yMax2 <- max(-log10(res_DEG2$adj.P.Val))

plot(res_DEG1$logFC, -log10(res_DEG1$adj.P.Val), xlab = expression(log[2]("Fold Change")), ylab = expression(-log[10]("Pvalue")),
     main = "GSE95849", ylim = c(0, yMax1), xlim = c(-xMax1-1, xMax1+1), yaxs = "i", pch = 20, cex = 0.8)

diffSub_up1 <- subset(res_DEG1, adj.P.Val < adjustP & logFC > logFoldChange)

points(diffSub_up1$logFC, -log10(diffSub_up1$adj.P.Val), pch = 20, col = "#D73027", cex= 0.8)

diffSub_down1 <- subset(res_DEG1, adj.P.Val < adjustP & logFC < (-logFoldChange))

points(diffSub_down1$logFC, -log10(diffSub_down1$adj.P.Val), pch = 20, col = "#4575B4", cex = 0.8)
abline(v = 0, lty = 2, lwd = 3)
abline(v = c(-logFoldChange, logFoldChange), lty = 2, col = "gray")
abline(h = -log10(adjustP), lty = 2, col = "gray")
# Add legend (font size increased from 0.8 to 1.0, point size magnified synchronously)
legend("topright", 
       legend = c("Down-regulated", "Up-regulated", "Non-significant"),
       col = c("#4575B4", "#D73027", "black"),
       pch = c(20, 20, 20),
       cex = 1.0,  # Font enlarged
       pt.cex = 2.0,  # Legend point size enlarged
       bty = "n",
       inset = c(-0.01, 0) )

# Second volcano plot
plot(res_DEG2$logFC, -log10(res_DEG2$adj.P.Val), xlab =  expression(log[2]("Fold Change")), ylab = expression(-log[10]("Pvalue")),
     main = "GSE80178", ylim = c(0, yMax2), xlim = c(-xMax2, xMax2), yaxs = "i", pch = 20, cex = 0.8)
diffSub_up2 <- subset(res_DEG2, adj.P.Val < adjustP & logFC > logFoldChange)
points(diffSub_up2$logFC, -log10(diffSub_up2$adj.P.Val), pch = 20, col = "#D73027", cex= 0.8)
diffSub_down2 <- subset(res_DEG2, adj.P.Val < adjustP & logFC < (-logFoldChange))
points(diffSub_down2$logFC, -log10(diffSub_down2$adj.P.Val), pch = 20, col = "#4575B4", cex = 0.8)
abline(v = 0, lty = 2, lwd = 3)
abline(v = c(-logFoldChange, logFoldChange), lty = 2, col = "gray")
abline(h = -log10(adjustP), lty = 2, col = "gray")
# Add legend (font size increased from 0.8 to 1.0, point size magnified synchronously)
legend("topright", 
       legend = c("Down-regulated", "Up-regulated", "Non-significant"),
       col = c("#4575B4", "#D73027", "black"),
       pch = c(20, 20, 20),
       cex = 1.0,  # Font enlarged
       pt.cex = 2.0,  # Legend point size enlarged
       bty = "n")



















# Assuming res_DEG_sig1.1 contains log2FoldChange column, sort by absolute value in descending order
# Draw heatmap of differentially expressed genes
class(res_DEG_sig1$logFC)  # Output might be "character" or "factor" (not "numeric")
res_DEG_sig1$logFC <- as.numeric(as.character(res_DEG_sig1$logFC))
res_DEG_sig1.1 <- res_DEG_sig1[order(-abs(res_DEG_sig1$logFC)), ]

# 2. Extract top 100 gene names (if less than 100, take all)
top100_genes <- head(rownames(res_DEG_sig1.1), 100)

hmExp1 <- out_exp_counts_log2_1[top100_genes, ]

Type1 <- c(rep("CONTROL", conNum1), rep("DPN", treatNum1))

names(Type1) <- colnames(out_exp_counts_log2_1)

Type1 <- as.data.frame(Type1)
# Draw heatmap
pheatmap(hmExp1, 
         annotation = Type1, 
         color = colorRampPalette(c("green", "black", "red"))(50),
         cluster_cols = F,
         show_colnames = F,
         scale = "row",
         fontsize = 12,
         fontsize_row = 3,
         fontsize_col = 10)

# Modify color parameters + optimize visualization details
library(pheatmap)

# Define colors (recommend using ggplot style blue-white-red)
color_heatmap <- colorRampPalette(c("#4575B4", "white", "#D73027"))(50)  # Dark blue to light red


# Try ggplot color scheme
pheatmap(
  hmExp1,
  annotation = Type1,
  color = color_heatmap, 
  cluster_cols = FALSE,
  show_colnames = FALSE,
  scale = "row",
  border_color = NA,          # Remove cell borders (cleaner)
  fontsize_row = 5 ,           # Row name font size (avoid overlap)
  fontsize_col = 10,
  cellwidth = 20,  # Fixed width per sample (key parameter)
  annotation_colors = list(   # Synchronously modify annotation colors (Type)
    Type = c("NOR" = "#619CFF", "tumor" = "#F8766D")  # ggplot default blue/red
  )
)




# Next draw second heatmap
class(res_DEG_sig2$logFC)  # Output might be "character" or "factor" (not "numeric")
res_DEG_sig2$logFC <- as.numeric(as.character(res_DEG_sig2$logFC))
res_DEG_sig2.1 <- res_DEG_sig2[order(-abs(res_DEG_sig2$logFC)), ]

# 2. Extract top 100 gene names (if less than 100, take all)
top100_genes <- head(rownames(res_DEG_sig2.1), 100)
hmExp2 <- out_exp_counts2[top100_genes, ]

Type2 <- c(rep("CONTROL", conNum2), rep("DCW", treatNum2))
names(Type2) <- colnames(out_exp_counts2)
Type2 <- as.data.frame(Type2)
pheatmap(hmExp2, 
         annotation = Type2, 
         color = colorRampPalette(c("green", "black", "red"))(50),
         cluster_cols = F,
         show_colnames = F,
         scale = "row",
         fontsize = 12,
         fontsize_row = 3,
         fontsize_col = 10)


pheatmap(
  hmExp2,
  annotation = Type2,
  color = color_heatmap, 
  cluster_cols = FALSE,
  show_colnames = FALSE,
  scale = "row",
  border_color = NA,          # Remove cell borders (cleaner)
  fontsize_row = 5,           # Row name font size (avoid overlap)
  fontsize_col = 10,
  cellwidth = 20,
  annotation_colors = list(   # Synchronously modify annotation colors (Type)
    Type = c("NOR" = "#619CFF", "tumor" = "#F8766D")  # ggplot default blue/red
  )
)
















# 7. Venn diagram/take intersection----
# Take intersection of significantly differentially expressed genes in all microarray expression datasets
# Read differential expression result files
GSE95849_up_sig <- as.data.frame(read.table("GSE95849_sig_up.txt", sep="\t"))

GSE80178_up_sig <- as.data.frame(read.table("GSE80178_sig_up.txt", sep="\t"))

GSE95849_down_sig <- as.data.frame(read.table("GSE95849_sig_down.txt", sep="\t"))

GSE80178_down_sig <- as.data.frame(read.table("GSE80178_sig_down.txt", sep="\t"))

# Get first column of gene id for each dataset
GSE95849_up_sig_id <- GSE95849_up_sig$V1
GSE80178_up_sig_id <- GSE80178_up_sig$V1

GSE95849_down_sig_id <- GSE95849_down_sig$V1
GSE80178_down_sig_id <- GSE80178_down_sig$V1

# Store gene id information contained in different datasets into a list
All_info_up <- list(GSE95849 = GSE95849_up_sig_id, 
                    GSE80178 = GSE80178_up_sig_id)

All_info_down <- list(GSE95849 = GSE95849_down_sig_id, 
                      GSE80178 = GSE80178_down_sig_id)


## Newly draw Venn diagram
# Install and load necessary packages
if (!require("VennDiagram")) install.packages("VennDiagram")
library(VennDiagram)

# Ensure gene IDs are character type (avoid matching errors due to numeric type)
GSE95849_up_sig_id <- as.character(GSE95849_up_sig_id)
GSE80178_up_sig_id <- as.character(GSE80178_up_sig_id)
GSE95849_down_sig_id <- as.character(GSE95849_down_sig_id)
GSE80178_down_sig_id <- as.character(GSE80178_down_sig_id)

# 1. Draw Venn diagram of up-regulated genes (2 groups comparison)
venn_up <- venn.diagram(
  x = list(
    "GSE95849_up" = GSE95849_up_sig_id,  # First group: GSE95849 up-regulated genes
    "GSE80178_up" = GSE80178_up_sig_id   # Second group: GSE80178 up-regulated genes
  ),
  filename = "up_genes_venn.tiff",  # Output file (supports tiff/png/pdf etc)
  col = "transparent",              # Circle border transparent
  fill = c("#0073C2FF", "#EFC000FF"),  # Fill colors (can customize)
  alpha = 0.5,                      # Transparency
  label.col = "black",              # Count label color
  cex = 1.2,                        # Count label size
  cat.col = c("#0073C2FF", "#EFC000FF"),  # Group name label color
  cat.cex = 1.0,                    # Group name label size
  cat.pos = c(-20, 20),             # Group name position (angle, 0=right, 90=top)
  main = "Up-regulated differential gene intersection",        # Plot title
  main.cex = 1.5                    # Title size
)

# 2. Draw Venn diagram of down-regulated genes (2 groups comparison)
venn_down <- venn.diagram(
  x = list(
    "GSE95849_down" = GSE95849_down_sig_id,  # First group: GSE95849 down-regulated genes
    "GSE80178_down" = GSE80178_down_sig_id   # Second group: GSE80178 down-regulated genes
  ),
  filename = "down_genes_venn.tiff",
  col = "transparent",
  fill = c("#CD534CFF", "#7AA6DCFF"),       # Different colors to distinguish down-regulated genes
  alpha = 0.5,
  label.col = "black",
  cex = 1.2,
  cat.col = c("#CD534CFF", "#7AA6DCFF"),
  cat.cex = 1.0,
  cat.pos = c(-20, 20),
  main = "Down-regulated differential gene intersection",
  main.cex = 1.5
)

# 3. Extract intersection genes (optional)
up_common <- intersect(GSE95849_up_sig_id, GSE80178_up_sig_id)
down_common <- intersect(GSE95849_down_sig_id, GSE80178_down_sig_id)

# Save intersection genes to file
write.table(up_common, "up_common_genes.txt", row.names = FALSE, col.names = FALSE, quote = FALSE)
write.table(down_common, "down_common_genes.txt", row.names = FALSE, col.names = FALSE, quote = FALSE)

# Overall Venn diagram, without distinguishing up and down
# 1. Merge up and down genes for each dataset (remove duplicates)
# GSE95849 total differential genes (up + down)
GSE95849_total <- unique(c(GSE95849_up_sig_id, GSE95849_down_sig_id))
# GSE80178 total differential genes (up + down)
GSE80178_total <- unique(c(GSE80178_up_sig_id, GSE80178_down_sig_id))

# 2. Ensure gene IDs are character type (avoid matching errors)
GSE95849_total <- as.character(GSE95849_total)
GSE80178_total <- as.character(GSE80178_total)

# 3. Draw Venn diagram of total differential genes
total_venn <- venn.diagram(
  x = list(
    "GSE95849" = GSE95849_total,  # First group: GSE95849 all differential genes
    "GSE80178" = GSE80178_total   # Second group: GSE80178 all differential genes
  ),
  filename = "total_deg_venn.tiff",  # Output file
  col = "transparent",              # Circle border transparent
  fill = c("#4DBBD5FF", "#E64B35FF"),  # Fill colors (blue and red)
  alpha = 0.5,                      # Transparency
  label.col = "black",              # Count label color
  cex = 1.5,                        # Count label size (enlarged for clarity)
  cat.col = c("#4DBBD5FF", "#E64B35FF"),  # Dataset name color
  cat.cex = 1.2,                    # Name font size
  cat.pos = c(0, 0),               
  cat.dist = c(0.05, 0.05) ,# Distance between name and circle
  scaled = FALSE  # Fixed circle size consistent (key parameter)
)

# 4. Extract total intersection genes (common part of all differential genes)
total_common <- intersect(GSE95849_total, GSE80178_total)

# Save total intersection genes to file
write.table(total_common, "total_common_genes.txt", 
            row.names = FALSE, col.names = FALSE, quote = FALSE)

# Output statistical results
cat("GSE95849 total differential gene count: ", length(GSE95849_total), "\n")
cat("GSE80178 total differential gene count: ", length(GSE80178_total), "\n")
cat("Common differential gene count between two datasets: ", length(total_common), "\n")























# 8. Id conversion----
# Enrichment analysis is used to determine gene sets significantly enriched in specific biological processes, functions or pathways
# Through enrichment analysis, we can understand the importance of these genes in specific biological processes
# and infer the roles they may play.


# Install load packages and data
load("genelist.Rdata")
inter_gene <- total_common


library(clusterProfiler)

# ENTREZID: Numbering system provided by NCBI to identify gene loci on chromosomes.

# clusterProfiler converts Id
library(org.Hs.eg.db)

id_info3 <- bitr(inter_gene,
                 fromType = "SYMBOL",
                 toType = c("ENTREZID", "GENENAME", "SYMBOL"),
                 OrgDb = org.Hs.eg.db)
# Automatically removes NA missing values, so some will fail to match

# Save id conversion data
save(id_info3, file = "enrich.Rdata")
write.csv(id_info3, file = "id_info3.csv")



# Functional enrichment analysis new
# Install necessary R packages (install when first used)

# Load required packages
library(clusterProfiler)
library(org.Hs.eg.db)  # Human gene annotation database, replace with org.Mm.eg.db for mouse
library(dplyr)

# 1. Read data
# Assume data file is CSV format, first column is gene symbol

# Extract first column gene symbols (remove NA values)
gene_symbols <- id_info3[, 1] %>% na.omit() %>% unique()
cat("Extracted", length(gene_symbols), "unique gene symbols\n")

# 2. Gene ID conversion (from SYMBOL to ENTREZID, required for some enrichment analysis)
gene_df <- bitr(
  geneID = gene_symbols,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db  # Corresponding species database
)

# Check conversion results
cat("Successfully converted gene count: ", nrow(gene_df), "\n")
if (nrow(gene_df) == 0) {
  stop("Gene ID conversion failed, please check if gene symbols are correct or change corresponding species database")
}

# 3. Perform GO enrichment analysis (divided into three categories)
# Set enrichment analysis parameters
pvalue_cutoff <- 1
qvalue_cutoff <- 1




######### Disease one significantly differentially expressed gene enrichment analysis
# Extract gene names (assuming gene name column is `Gene`, if column name is different please replace)
res_DEG_sig_gene_1 <- rownames(res_DEG_sig1)
res_DEG_sig_gene_2 <- rownames(res_DEG_sig2)
total_common
# Convert to ENTREZID (if conversion fails, will prompt missing genes)
res_DEG_sig_gene_ENTID_1 <- bitr(
  res_DEG_sig_gene_1, 
  fromType = "SYMBOL",   # Input is HGNC symbol
  toType = "ENTREZID",   # Convert to Entrez ID
  OrgDb = org.Hs.eg.db   # Human annotation library
)

res_DEG_sig_gene_ENTID_2 <- bitr(
  res_DEG_sig_gene_2, 
  fromType = "SYMBOL",   # Input is HGNC symbol
  toType = "ENTREZID",   # Convert to Entrez ID
  OrgDb = org.Hs.eg.db   # Human annotation library
)
res_DEG_sig_gene_ENTID_3 <- bitr(
  total_common, 
  fromType = "SYMBOL",   # Input is HGNC symbol
  toType = "ENTREZID",   # Convert to Entrez ID
  OrgDb = org.Hs.eg.db   # Human annotation library
)

go_bp_1 <- enrichGO(
  gene = res_DEG_sig_gene_ENTID_1$ENTREZID,    # Converted Entrez ID
  OrgDb = org.Hs.eg.db,        # Annotation database
  keyType = "ENTREZID",        # Input ID type
  ont = "BP",                  # Enrich BP branch
  pAdjustMethod = "fdr",        # Correction method
  pvalueCutoff = 1,         # P-value threshold (adjustable)
  qvalueCutoff = 1,          # Q-value threshold (adjustable, relax to increase results)
  readable = TRUE              # Display gene names as Symbol in results
)

go_cc1 <- enrichGO(
  gene = res_DEG_sig_gene_ENTID_1$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",  # Cellular component
  pAdjustMethod = "fdr",
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  readable = TRUE
)
go_mf1 <- enrichGO(
  gene = res_DEG_sig_gene_ENTID_1$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",  # Molecular function
  pAdjustMethod = "fdr",
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  readable = TRUE
)
kk1 <- enrichKEGG(gene = res_DEG_sig_gene_ENTID_1$ENTREZID, 
                  organism = "hsa", 
                  pvalueCutoff = 1, 
                  qvalueCutoff = 1)



go_bp_2 <- enrichGO(
  gene = res_DEG_sig_gene_ENTID_2$ENTREZID,    # Converted Entrez ID
  OrgDb = org.Hs.eg.db,        # Annotation database
  keyType = "ENTREZID",        # Input ID type
  ont = "BP",                  # Enrich BP branch
  pAdjustMethod = "fdr",        # Correction method
  pvalueCutoff = 1,         # P-value threshold (adjustable)
  qvalueCutoff = 1,          # Q-value threshold (adjustable, relax to increase results)
  readable = TRUE              # Display gene names as Symbol in results
)
go_cc2 <- enrichGO(
  gene = res_DEG_sig_gene_ENTID_2$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "CC",  # Cellular component
  pAdjustMethod = "fdr",
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  readable = TRUE
)
go_mf2 <- enrichGO(
  gene = res_DEG_sig_gene_ENTID_2$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "MF",  # Molecular function
  pAdjustMethod = "fdr",
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  readable = TRUE
)
kk2 <- enrichKEGG(gene = res_DEG_sig_gene_ENTID_2$ENTREZID, 
                  organism = "hsa", 
                  pvalueCutoff = 1, 
                  qvalueCutoff = 1)







go_bp_3 <- enrichGO(
  gene = res_DEG_sig_gene_ENTID_3$ENTREZID,    # Converted Entrez ID
  OrgDb = org.Hs.eg.db,        # Annotation database
  keyType = "ENTREZID",        # Input ID type
  ont = "BP",                  # Enrich BP branch
  pAdjustMethod = "fdr",        # Correction method
  pvalueCutoff = 1,         # P-value threshold (adjustable)
  qvalueCutoff = 1,          # Q-value threshold (adjustable, relax to increase results)
  readable = TRUE              # Display gene names as Symbol in results
)
GO_bp_Top30_3<- as.data.frame(go_bp_3) %>% head(30)

# enrichr package 
#1. BP enrichment
# Install (only needed first run)
if (!requireNamespace("enrichR", quietly = TRUE)) {
  install.packages("enrichR")
}
library(enrichR)
total_common_gene <- total_common

total_common_gene_bp_enrich <- enrichr(
  gene  = total_common_gene,
  databases  = "GO_Biological_Process_2021",
  
)
bp_results <- total_common_gene_bp_enrich[[1]]  # Take first database result (only one here)

# 2. CC enrichment
total_common_gene_cc_enrich <- enrichr(
  gene = total_common_gene,
  databases = "GO_Cellular_Component_2021",
  
)

# 3. MF enrichment
total_common_gene_mf_enrich <- enrichr(
  gene = total_common_gene,
  databases = "GO_Molecular_Function_2021",
  
)

# 4. KEGG enrichment
total_common_gene_kegg_enrich <- enrichr(
  gene = total_common_gene,
  databases = "KEGG_2021_Human",
  
)
# total visualization
total_common_gene_bp_enrich_Top10<- as.data.frame(total_common_gene_bp_enrich) %>% head(10)
total_common_gene_cc_enrich_Top10<- as.data.frame(total_common_gene_cc_enrich) %>% head(10)
total_common_gene_mf_enrich_Top10<- as.data.frame(total_common_gene_mf_enrich) %>% head(10)
total_common_gene_KEGG<- as.data.frame(total_common_gene_kegg_enrich) %>% head(10)



# Draw bar chart
library(tidyverse)
library(dplyr)
library(ggplot2)

total_common_gene_bp_enrich_Top10 <- total_common_gene_bp_enrich_Top10 %>%
  select(GO_Biological_Process_2021.Term,  GO_Biological_Process_2021.Combined.Score,GO_Biological_Process_2021.P.value) %>%  # Select "term description", "adjusted P value", "gene count"
  mutate(Category = "GO_BP",                        # Add grouping label
  )    
total_common_gene_bp_enrich_Top10 <- total_common_gene_bp_enrich_Top10 %>% 
  rename(Term = GO_Biological_Process_2021.Term,
         Combined.Score = GO_Biological_Process_2021.Combined.Score,
         p=GO_Biological_Process_2021.P.value)
total_common_gene_cc_enrich_Top10 <- total_common_gene_cc_enrich_Top10 %>%
  select(GO_Cellular_Component_2021.Term, GO_Cellular_Component_2021.Combined.Score, GO_Cellular_Component_2021.P.value) %>%
  mutate(Category = "GO_CC",
  )
total_common_gene_cc_enrich_Top10 <- total_common_gene_cc_enrich_Top10 %>% 
  rename(Term = GO_Cellular_Component_2021.Term,
         Combined.Score = GO_Cellular_Component_2021.Combined.Score,
         p = GO_Cellular_Component_2021.P.value)

total_common_gene_mf_enrich_Top10 <- total_common_gene_mf_enrich_Top10 %>%
  select(GO_Molecular_Function_2021.Term,  GO_Molecular_Function_2021.Combined.Score,GO_Molecular_Function_2021.P.value) %>%  # Select "term description", "adjusted P value", "gene count"
  mutate(Category = "GO_MF",                        # Add grouping label
  ) 
total_common_gene_mf_enrich_Top10 <- total_common_gene_mf_enrich_Top10 %>% 
  rename(Term = GO_Molecular_Function_2021.Term,
         Combined.Score = GO_Molecular_Function_2021.Combined.Score,
         p =GO_Molecular_Function_2021.P.value )

total_common_gene_KEGG <- total_common_gene_KEGG %>%
  select(KEGG_2021_Human.Term,KEGG_2021_Human.Combined.Score , KEGG_2021_Human.P.value) %>%  # Select "term description", "adjusted P value", "gene count"
  mutate(Category = "KEGG",                        # Add grouping label
  )
total_common_gene_KEGG <- total_common_gene_KEGG %>% 
  rename(Term = KEGG_2021_Human.Term,
         Combined.Score = KEGG_2021_Human.Combined.Score,
         p = KEGG_2021_Human.P.value)


total_common_gene_ALL <- bind_rows(total_common_gene_bp_enrich_Top10, total_common_gene_cc_enrich_Top10, total_common_gene_mf_enrich_Top10, total_common_gene_KEGG)
# Sort
total_common_gene_ALL <- total_common_gene_ALL %>%
  # 1. Group by Category, sort by Combined.Score descending within groups
  group_by(Category) %>%
  arrange(desc(p), .by_group = TRUE) %>%
  ungroup() %>%
  # 2. Convert Term to factor, levels as "group sorted" order (rev makes high score Term display at top)
  mutate(Term = factor(Term, levels = rev(Term)))
# Plot
ggplot(total_common_gene_ALL, 
       aes(x = Combined.Score, y = Term, fill = Category)) +
  geom_bar(stat = "identity", color = "black") +  # stat="identity": use data values as bar length; color="black": add border to bars, clearer
  # Custom fill colors (adjust according to your Category count and names)
  scale_fill_manual(values = c(
    "GO_BP" = "#DCE775",  # Red (replace with your category names and colors)
    "GO_CC" = "#FFCA28",  # Blue
    "GO_MF" = "#FF5722" ,  # Green (if more categories, continue adding)
    "KEGG" = "#C62828"
  )) +
  theme_minimal() +  # Clean theme style
  theme(
    axis.text.y = element_text(size = 9),  # Adjust y-axis (Term) text size
    legend.position = "top",  # Legend at top
    panel.grid.major.y = element_blank(),  # Hide y-axis major grid lines (avoid interfering with Term reading)
    panel.grid.minor = element_blank()     # Hide minor grid lines
  ) +
  labs(
    x = "Combined Score",  # x-axis label
    y = "Term",            # y-axis label
    fill = "Category",     # Legend title
    title = "Enrichment Terms by Combined Score and Category"  # Plot title (customizable)
  )







# 4. Result processing and saving
# Define function to save results
save_go_result <- function(go_result, category, output_prefix) {
  # Convert to data frame
  result_df <- as.data.frame(go_result)
  if (nrow(result_df) > 0) {
    # Save as CSV file
    output_file <- paste0(output_prefix, "_GO_", category, ".csv")
    write.csv(result_df, output_file, row.names = FALSE, quote = FALSE)
    cat(paste0("Saved", category, "enrichment results to ", output_file, "\n"))
    # Display top 10 results
    cat(paste0("\n", category, "enrichment analysis Top 10 results:\n"))
    print(head(result_df, 10))
  } else {
    cat(paste0(category, "enrichment analysis found no significant results (within p-value and q-value thresholds)\n"))
  }
}

# 2. Extract top 10 significant results
library(clusterProfiler)
library(org.Hs.eg.db)  # Human database, replace with org.Mm.eg.db for mouse
library(enrichplot)    # For advanced visualization
library(dplyr)
library(ggplot2)
#### Visualization
# 2. Bubble plot (PNG format)
GO_CC_Top10_1<- as.data.frame(go_cc1) %>% head(10)
GO_CC_Top10_2<- as.data.frame(go_cc2) %>% head(10)

png("GO_CC_Top10_BubblePlot2.png", 
    width = 2400,  # Pixel width
    height = 2800,  # Pixel height
    res = 300)     # Resolution
p_bubble <- dotplot(go_cc2,
                    showCategory = 10,
                    color = "pvalue",  # Color by adjusted p-value
                    size = "Count")      # Point size represents gene count
p_bubble + 
  ggtitle("GO Cellular Component (Top 10)") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 11)
  )
dev.off()
png("GO_CC_Top10_BubblePlot1.png", 
    width = 2400,  # Pixel width
    height = 2800,  # Pixel height
    res = 300)     # Resolution
p_bubble <- dotplot(go_cc1,
                    showCategory = 10,
                    color = "pvalue",  # Color by adjusted p-value
                    size = "Count")      # Point size represents gene count
p_bubble + 
  ggtitle("GO Cellular Component (Top 10)") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 11)
  )
dev.off()

GO_mf_top10_1 <- as.data.frame(go_mf1) %>% head(10)
GO_mf_top10_2 <- as.data.frame(go_mf2) %>% head(10)


# 2. Draw bubble plot (PNG format)
png("GO_MF_Top10_BubblePlot2.png", 
    width = 2400,  # Pixel width
    height = 2800,   # Pixel height
    res = 300)      # High resolution
p_bubble <- dotplot(go_mf2,
                    showCategory = 10,
                    color = "pvalue",  # Color by adjusted p-value
                    size = "Count")      # Point size reflects gene count
p_bubble + 
  ggtitle("GO Molecular Function (Top 10)") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.y = element_text(size = 10),  # y-axis entry name font
    axis.text.x = element_text(size = 10),  # x-axis label font
    legend.text = element_text(size = 9),   # Legend text
    legend.title = element_text(size = 11)  # Legend title
  )
dev.off()
cat("Generated GO-MF bubble plot: GO_MF_Top10_BubblePlot.png\n")
png("GO_MF_Top10_BubblePlot1.png", 
    width = 2400,  # Pixel width
    height = 2800,   # Pixel height
    res = 300)      # High resolution
p_bubble <- dotplot(go_mf1,
                    showCategory = 10,
                    color = "pvalue",  # Color by adjusted p-value
                    size = "Count")      # Point size reflects gene count
p_bubble + 
  ggtitle("GO Molecular Function (Top 10)") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.y = element_text(size = 10),  # y-axis entry name font
    axis.text.x = element_text(size = 10),  # x-axis label font
    legend.text = element_text(size = 9),   # Legend text
    legend.title = element_text(size = 11)  # Legend title
  )
dev.off()
cat("Generated GO-MF bubble plot: GO_MF_Top10_BubblePlot.png\n")


# Extract top 10 significant results
GO_bp_top10_1 <- as.data.frame(go_bp_1) %>% head(10)
GO_bp_top10_2 <- as.data.frame(go_bp_2) %>% head(10)

# 2. Draw bubble plot (PNG format)
png("GO_BP_Top10_BubblePlot2.png", 
    width = 2400,  # Pixel width
    height = 2800,  # Pixel height
    res = 300)     # High resolution
p_bubble <- dotplot(go_bp_2,
                    showCategory = 10,
                    color = "pvalue",  # Color by adjusted p-value
                    size = "Count")      # Point size reflects gene count
p_bubble + 
  ggtitle("GO Biological Process (Top 10)") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.y = element_text(size = 10),  # y-axis entry name font
    axis.text.x = element_text(size = 10),  # x-axis label font
    legend.text = element_text(size = 9),   # Legend text
    legend.title = element_text(size = 11)  # Legend title
  )
dev.off()
png("GO_BP_Top10_BubblePlot1.png", 
    width = 2400,  # Pixel width
    height = 2800,  # Pixel height
    res = 300)     # High resolution
p_bubble <- dotplot(go_bp_1,
                    showCategory = 10,
                    color = "pvalue",  # Color by adjusted p-value
                    size = "Count")      # Point size reflects gene count
p_bubble + 
  ggtitle("GO Biological Process (Top 10)") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.y = element_text(size = 10),  # y-axis entry name font
    axis.text.x = element_text(size = 10),  # x-axis label font
    legend.text = element_text(size = 9),   # Legend text
    legend.title = element_text(size = 11)  # Legend title
  )
dev.off()
cat("Generated GO-BP bubble plot: GO_BP_Top10_BubblePlot.png\n")




## KEGG visualization








kegg_top10_1 <- as.data.frame(kk1) %>% head(30)
kegg_top10_2 <- as.data.frame(kk2) %>% head(30)
png("KEGG_Top10_BubblePlot1.png", 
    width = 2400,  # Pixel width
    height = 2800,  # Pixel height
    res = 300)     # High resolution
p_bubble <- dotplot(kk1,
                    showCategory = 10,
                    color = "pvalue",  # Color by adjusted p-value
                    size = "Count")      # Point size reflects gene count
p_bubble + 
  ggtitle("KEGG Pathway Enrichment (Top 10)") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.y = element_text(size = 10),  # y-axis pathway name font
    axis.text.x = element_text(size = 10),  # x-axis label font
    legend.text = element_text(size = 9),   # Legend text
    legend.title = element_text(size = 11)  # Legend title
  )
dev.off()
cat("Generated KEGG bubble plot: KEGG_Top10_BubblePlot.png\n")

# 2. Draw bubble plot (PNG format)
png("KEGG_Top10_BubblePlot2.png", 
    width = 2400,  # Pixel width
    height = 2800,  # Pixel height
    res = 300)     # High resolution
p_bubble <- dotplot(kk2,
                    showCategory = 10,
                    color = "pvalue",  # Color by adjusted p-value
                    size = "Count")      # Point size reflects gene count
p_bubble + 
  ggtitle("KEGG Pathway Enrichment (Top 10)") +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.y = element_text(size = 10),  # y-axis pathway name font
    axis.text.x = element_text(size = 10),  # x-axis label font
    legend.text = element_text(size = 9),   # Legend text
    legend.title = element_text(size = 11)  # Legend title
  )
dev.off()
cat("Generated KEGG bubble plot: KEGG_Top10_BubblePlot.png\n")




# Install base packages (if not installed)
# Immune infiltration analysis
library(fgsea)       # Efficiently perform GSEA analysis
library(org.Hs.eg.db)# Human gene annotation library (use org.Mm.eg.db for mouse)
library(dplyr)       # Data cleaning and filtering
library(ggplot2)     # Result visualization
library(devtools)       # Calculate differential expression statistics (alternative to t.test, more suitable for multiple groups)
library(AnnotationDbi)
library(CIBERSORT)
library(RColorBrewer)    






#### Immune infiltration analysis requires raw data (non-log2 transformed)
# Assume out_expr_count_1 is already log2 transformed data frame
# Convert log2 transformed data back to raw data (calculate 2^power)
immune_infiltration1 <- 2^out_exp_counts1 - 1
# Delete first row (row index 1), keep all columns
immune_infiltration1 <- immune_infiltration1[-1, ]  
# Output converted raw data as txt file
# Parameter description:
# file: output file path and name
# sep: separator, using tab here
# row.names: whether to keep row names, FALSE means not keep
# col.names: whether to keep column names, TRUE means keep
# quote: whether to add quotes to character data, FALSE means not add
# Save data frame as CSV format
write.csv(immune_infiltration1, 
          file = "immune_infiltration1.csv",  # Output file path and name
          row.names = TRUE,    # Whether to keep row names, FALSE means not keep
          quote = TRUE)        # Whether to add quotes to characters, FALSE means not add
# Inverse transformation of matrix: 2^matrix value - 1 (inverse operation for log2(x+1))
immune_infiltration2 <- 2^out_exp_counts2 

# Export as txt file (matrix row and column name processing consistent with data frame)
write.csv(immune_infiltration2, 
          file = "immune_infiltration2.csv",  # Output file path and name
          row.names = TRUE,    # Whether to keep row names, FALSE means not keep
          quote = TRUE) 





# Expression matrix normalization R color scheme package
colors = rep(brewer.pal(6, "Set2")[1:2], each = 4)  # Select colors

library(tidyverse)
library(ggplot2)
# Read LM22 reference matrix (assume file name is LM22.txt)
LM22 <- read.delim("LM22.txt", row.names = 1, check.names = FALSE)

## Immune infiltration stacked bar chart
file_path <- "CIBERSORTx_Job10_Results.txt"
immune_data <- read.delim(file_path, sep = "\t", stringsAsFactors = FALSE)
immune_data1 <- immune_data[, 1:23]


file_path <- "CIBERSORTx_Job9_Results.txt"
immune_data <- read.delim(file_path, sep = "\t", stringsAsFactors = FALSE)
immune_data2 <- immune_data[, 1:23]
cell_cols <- colnames(immune_data1)[-1]  # Exclude first column, rest as cell type columns

# Convert data to long format, suitable for ggplot plotting
# Row names → column (column name set as "Sample")
immune_with_sample <- immune_data1.1 %>%
  rownames_to_column(var = "Sample")
# Wide to long: cell type columns → CellType + Proportion
plot_data1 <- immune_with_sample %>%
  pivot_longer(
    cols = -Sample,  # Exclude Sample column, remaining columns are "cell type columns"
    names_to = "CellType",  # Original column names stored in CellType
    values_to = "Proportion"  # Original values stored in Proportion
  )

immune_with_sample <- immune_data2.1 %>%
  rownames_to_column(var = "Sample")
plot_data2 <- immune_with_sample %>%
  pivot_longer(
    cols = -Sample,  # Exclude Sample column, remaining columns are "cell type columns"
    names_to = "CellType",  # Original column names stored in CellType
    values_to = "Proportion"  # Original values stored in Proportion
  )

# Draw stacked bar chart
# Define high contrast color combination (can increase/decrease according to cell type count)
# Using high saturation, large color difference colors here
high_contrast_colors <- c(
  "#f84f4f", "#f8514e", "#f8794f", "#f8a34f", 
  "#f8cd4f", "#f8f84f", "#cdf84f", "#a3f84f",
  "#79f84f", "#4ff84f",  "#4ff8a3",
  "#4fcdf8", "#4fa3f8",
  "#4f79f8", "#4f4ff8", "#794ff8", "#a34ff8",
  "#cd4ff8", "#f84ff8", "#f84fcd","#f84fa3","#f84f79"
)

# Ensure color count matches cell type count
cell_types_count <- length(unique(plot_data$CellType))
if (cell_types_count > length(high_contrast_colors)) {
  # If more cell types, use color extension function to generate more high contrast colors
  high_contrast_colors <- colorRampPalette(high_contrast_colors)(cell_types_count)
}

# Draw stacked bar chart (enhanced color contrast)
p <- ggplot(plot_data1, aes(x = Sample, y = Proportion, fill = CellType)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +  # Add black border to enhance distinction
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  # Use high contrast colors
  scale_fill_manual(values = high_contrast_colors) +
  labs(
    title = "Proportion of immune cell infiltration",
    fill = "type",
    x = "",  # Remove x-axis title
    y = "",  # Remove y-axis title
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    legend.position = "right"
  )

# Display graph
print(p)
high_contrast_colors <- c(
  "#f84f4f", "#f8514e", "#f8794f", "#f8a34f", 
  "#f8cd4f", "#f8f84f", "#cdf84f", "#a3f84f",
  "#79f84f", "#4ff84f", "#4ff879", "#4ff8a3",
  "#4ff8cd", "#4ff8f8", "#4fcdf8", "#4fa3f8",
  "#4f79f8", "#4f4ff8", "#794ff8", "#a34ff8",
  "#cd4ff8", "#f84ff8"
)

p <- ggplot(plot_data2, aes(x = Sample, y = Proportion, fill = CellType)) +
  geom_col(width = 0.7, color = "black", size = 0.1) +  # Add black border to enhance distinction
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  # Use high contrast colors
  scale_fill_manual(values = high_contrast_colors) +
  labs(
    title = "Proportion of immune cell infiltration",
    x = "",
    y = "",
    fill = "type"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    legend.title = element_text(size = 11, face = "bold"),
    legend.text = element_text(size = 10),
    legend.position = "right"
  )

# Display graph
print(p)



# Filter rows containing target genes (keep all columns)
total_common_deg <- res_DEG_sig1[rownames(res_DEG_sig1) %in% total_common, ]
# Output data frame as CSV file
write.csv(
  x = total_common_deg,        # Data frame to output
  file = "total_common_deg1.csv",  # Output file name (can include path)
  row.names = TRUE       # Don't keep row names (recommended, avoid useless row number column)
)






# Immune infiltration correlation analysis
# Data conversion
# 1. Directly convert to data frame
immune_infiltration2.1 <- as.data.frame(immune_infiltration2)
# 1. Assign first column values as row names
rownames(immune_data1) <- immune_data1$Mixture  
immune_data1 <- immune_data1[, -1]  
rownames(immune_data2) <- immune_data2$Mixture  
immune_data2 <- immune_data2[, -1]  
# Data conversion row names sample names column names gene names
immune_infiltration1.1 <- t(immune_infiltration1)
immune_infiltration2.1 <- t(immune_infiltration2.1)
identical(rownames(immune_data1),rownames(immune_infiltration1.1))
# Extract top 5 PPI genes
ppi_top5_genes <- c("BCL2", "CD68", "MAPK3", "RELB", "ANXA1")  # Multiple gene names
immune_infiltration_ppitop5.1 <- immune_infiltration1.1[, ppi_top5_genes]  # Return submatrix (samples×genes)
immune_infiltration_ppitop5.2 <- immune_infiltration2.1[, ppi_top5_genes]  # Return submatrix (samples×genes)

# Convert back to data frame format
immune_infiltration_ppitop5.1 <- as.data.frame(immune_infiltration_ppitop5.1)
immune_infiltration_ppitop5.2 <- as.data.frame(immune_infiltration_ppitop5.2)
# Only take patient expression
immune_infiltration_ppitop5.1 <- immune_infiltration_ppitop5.1[1:6,]
immune_infiltration_ppitop5.2 <- immune_infiltration_ppitop5.2[1:6,]
immune_data1.1 <- immune_data1[1:6,]
immune_data2.1 <- immune_data2[1:6,]

# Result:
immune_result1 <- cor(immune_infiltration_ppitop5.1 , immune_data1.1 , method = "spearman")
immune_result2 <- cor(immune_infiltration_ppitop5.2 , immune_data2.1 , method = "spearman")
# Draw heatmap
library(pheatmap)
if (!require("ggcorrplot")) install.packages("ggcorrplot")
library(ggcorrplot)
library(ggplot2)  # Dependency package, need to load simultaneously
# Delete all NA columns (all values in column are NA)
immune_result1 <- immune_result1[, colSums(is.na(immune_result1)) != nrow(immune_result1)]  
immune_result2 <- immune_result2[, colSums(is.na(immune_result2)) != nrow(immune_result2)]  
# Data after non-standardization
# Data after non-standardization

# Basic heatmap
mianyijinrunretu <- ggcorrplot(
  immune_result1,               # Correlation matrix
  method = "square",           # Heatmap shape: "square" or "circle"
  colors = c("#2166ac", "white" ,"#B2182B" ),
  type = "full",               # Display range: "full" (full matrix), "upper" (upper triangle), "lower" (lower triangle)
  title = "",  # Title
  show.legend = TRUE,          # Display color legend
  show.diag = TRUE,            # Display diagonal (self-correlation, usually 1)
  lab = TRUE,                  # Display correlation coefficient values
  lab_size = 3,                # Coefficient font size
  tl.cex = 10,                 # Axis label font size
  tl.srt = 45                  # Column label rotation angle (avoid overlap)
)

print(mianyijinrunretu)  # Display graph

mianyijinrunretu <- ggcorrplot(
  immune_result2,               # Correlation matrix
  method = "square",           # Heatmap shape: "square" or "circle"
  colors = c("#2166ac", "white" ,"#B2182B" ),
  type = "full",               # Display range: "full" (full matrix), "upper" (upper triangle), "lower" (lower triangle)
  title = "",  # Title
  show.legend = TRUE,          # Display color legend
  show.diag = TRUE,            # Display diagonal (self-correlation, usually 1)
  lab = TRUE,                  # Display correlation coefficient values
  lab_size = 3,                # Coefficient font size
  tl.cex = 10,                 # Axis label font size
  tl.srt = 45                  # Column label rotation angle (avoid overlap)
)

print(mianyijinrunretu)  # Display graph

























### ROC curve
library(pROC)
library(ggplot2)


# Example data (replace with your data)
set.seed(123)
# Re-extract core genes, explicitly keep row names
ROC_expr1 <- out_exp_counts1[rownames(out_exp_counts1) %in% ppi_top5_genes, , drop = FALSE]

# Check filtered row names
ROC_expr2 <- out_exp_counts2[rownames(out_exp_counts2) %in% ppi_top5_genes, , drop = FALSE]
group_ROC1 <-group1.1
group_ROC2 <-group2.1

# Align group_df with expression matrix sample order
group_ROC1 <- group_ROC1[match(colnames(out_exp_counts1), group_ROC1$sample), ]
group_ROC1$group <- ifelse(1:nrow(group_ROC1) <= 6, 1, 0)

group_ROC2 <- group_ROC2[match(colnames(out_exp_counts2), group_ROC2$sample), ]
group_ROC2$group <- ifelse(1:nrow(group_ROC2) <= 6, 1, 0)


group_ROC1 = as.matrix(group_ROC1)
ROC_expr1 = as.matrix(ROC_expr1)
ROC_expr1 <- t(ROC_expr1)  # Original hub_gene1 is genes×samples, transposed to samples×genes
group_ROC1 <- as.data.frame(group_ROC1)
group_ROC1 <- group_ROC1[order(group_ROC1$group), ]


group_ROC2 = as.matrix(group_ROC2)
ROC_expr2 = as.matrix(ROC_expr2)
ROC_expr2 <- t(ROC_expr2)  # Original hub_gene1 is genes×samples, transposed to samples×genes
group_ROC2 <- as.data.frame(group_ROC2)
group_ROC2 <- group_ROC2[order(group_ROC2$group), ]

# Extract group1 Id column as sorting basis (assuming Id column values correspond to hub_gene1 row names)
sort_order <- group_ROC1$sample
sort_order2 <- group_ROC2$sample

# Reorder hub_gene1 rows according to sort_order
# Only keep rows in hub_gene1 that exist in sort_order (automatically ignore non-matching rows)
ROC_expr1 <- ROC_expr1[sort_order[sort_order %in% rownames(ROC_expr1)], ]
group_ROC1 = as.matrix(group_ROC1)


ROC_expr2 <- ROC_expr2[sort_order2[sort_order2 %in% rownames(ROC_expr2)], ]
group_ROC2 = as.matrix(group_ROC2)

y <- as.numeric(group_ROC1[, "group"])  # Ensure y is numeric vector (0=disease, 1=healthy)
y <- as.factor(y)

y2 <- as.numeric(group_ROC2[, "group"])  # Ensure y is numeric vector (0=disease, 1=healthy)
y2 <- as.factor(y2)


# Calculate AUC for each gene
auc_values <- sapply(colnames(ROC_expr1), function(gene) {
  roc_obj <- roc(y, ROC_expr1[, gene])
  auc(roc_obj)
})

auc_values2 <- sapply(colnames(ROC_expr2), function(gene) {
  roc_obj <- roc(y2, ROC_expr2[, gene])
  auc(roc_obj)
})
# Sort and view
auc_values <- sort(auc_values, decreasing = TRUE)
print(auc_values)
auc_values2 <- sort(auc_values2, decreasing = TRUE)
print(auc_values2)
# Draw ROC curve for gene with highest AUC
best_gene <- names(auc_values)[5]
roc_obj <- roc(y, ROC_expr1[, best_gene])
plot(roc_obj, main = paste("ROC Curve for", best_gene))
best_gene <- names(auc_values2)[3]
roc_obj <- roc(y2, ROC_expr2[, best_gene])
plot(roc_obj, main = paste("ROC Curve for", best_gene))

# Draw expression distribution of this gene
library(ggplot2)
df <- data.frame(Expression = x[, best_gene], Group = y)
ggplot(df, aes(x = Group, y = Expression, fill = Group)) +
  geom_boxplot() +
  labs(title = paste("Expression of", best_gene))




# Draw ROC curve for gene with highest AUC
best_gene <- names(auc_values2)[5]
roc_obj <- roc(y2, ROC_expr2[, best_gene])

# Extract AUC value and format display text (keep 3 decimal places)
auc_value <- auc(roc_obj)
legend_text <- paste("AUC =", round(auc_value, 3))

# Draw ROC curve (set color, line width)
plot(roc_obj, 
     main = paste("ROC Curve for", best_gene), 
     col = "#f8514e",  # Blue curve (can replace with other color codes like "red")
     lwd = 2)  # Thicken curve

# Add reference line (diagonal, represents random guessing)
abline(0, 1, col = "gray50", lty = 2)  # Gray dashed line

# Add legend (include AUC value)
legend("bottomright",  # Legend position (bottom right, avoid blocking curve)
       legend = legend_text, 
       col = "#f8514e",  # Consistent with curve color
       lwd = 2,  # Consistent with curve line width
       bty = "n")  # Remove legend border
































### PPI three screening Venn diagram
# Read txt file and convert to data frame# Load package
library(VennDiagram)
ppibc <- read.table(
  file = "bc.txt",  # txt file path (relative or absolute path)
  header = FALSE,
  skip = 3,# Whether contains header (first row is column names), default FALSE
  sep = "",                     # Separator, default space (multiple spaces treated as one separator)
  stringsAsFactors = FALSE      # Whether characters automatically convert to factors, recommend FALSE to keep character type
)
ppicc <- read.table(
  file = "cc.txt",  # txt file path (relative or absolute path)
  header = FALSE,
  skip = 3,# Whether contains header (first row is column names), default FALSE
  sep = "",                     # Separator, default space (multiple spaces treated as one separator)
  stringsAsFactors = FALSE      # Whether characters automatically convert to factors, recommend FALSE to keep character type
)
ppidc <- read.table(
  file = "dc.txt",  # txt file path (relative or absolute path)
  header = FALSE,
  skip = 3,# Whether contains header (first row is column names), default FALSE
  sep = "",                     # Separator, default space (multiple spaces treated as one separator)
  stringsAsFactors = FALSE      # Whether characters automatically convert to factors, recommend FALSE to keep character type
)
ppibc_top10 <- head(ppibc, n = 10)
ppicc_top10 <- head(ppicc, n = 10)
ppidc_top10 <- head(ppidc, n = 10)
# Extract second column of three data frames, and remove duplicates (key step)
ppibc_top10 <- unique(ppibc_top10[, 2])  # Extract df1 second column and remove duplicates
ppicc_top10 <- unique(ppicc_top10[, 2])  # Extract df2 second column and remove duplicates
ppidc_top10 <- unique(ppidc_top10[, 2])  # Extract df3 second column and remove duplicates
# Plot
# Draw Venn diagram and save as PNG (can also save as PDF etc)
venn.diagram(
  x = list(
    "Set 1" = ppibc_top10,  # First set (corresponds to bc second column)
    "Set 2" = ppicc_top10,  # Second set (corresponds to cc second column)
    "Set 3" = ppidc_top10   # Third set (corresponds to dc second column)
  ),
  filename = "ppivenn_diagram.png",  # Output file name
  col = "black",                  # Circle border color
  fill = c("#B2182B", "green", "#2166ac"),  # Three circle fill colors
  alpha = 0.5,                    # Fill color transparency (0-1)
  cat.col = c("#B2182B", "green", "#2166ac"),  # Set name color
  cat.cex = 1,                    # Set name font size
  cex = 1.2,                      # Intersection number font size
  main = "Venn diagram of three data frame second columns"  # Chart title
)
# First calculate intersection of first two sets, then intersect with third set
cor_hub_gene <- intersect(intersect(ppibc_top10, ppicc_top10), ppidc_top10)
print(cor_hub_gene)
ppibdccdc <- read.table(
  file = "ppibdccdc.txt",  # txt file path (relative or absolute path)
  header = FALSE,
  skip = 3,# Whether contains header (first row is column names), default FALSE
  sep = "",                     # Separator, default space (multiple spaces treated as one separator)
  stringsAsFactors = FALSE      # Whether characters automatically convert to factors, recommend FALSE to keep character type
)
ppibdccdctop5<- head(ppibdccdc, n = 5)
ppibdccdctop5 <- ppibdccdctop5[, 2] # Extract df2 second column and remove duplicates
cor_hub_gene<-ppibdccdctop5