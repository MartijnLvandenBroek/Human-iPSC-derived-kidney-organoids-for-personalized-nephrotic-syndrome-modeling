library(DESeq2)
library(data.table)
library(ggplot2)
library(edgeR)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(dplyr)
library(SummarizedExperiment)
library(biomaRt)
library(dorothea)
library(progeny)
library(clusterProfiler)
library(pathview)
library(org.Hs.eg.db)

# Setting paths to write to and to get the count files
basedir <- file.path("E:/Jitske --Organoid paper/Bulk RNA")

# Setting the reference annotation to be able to change the gene id's to gene names/symbols
ref_annot <- as.data.table(read.table(paste0(basedir, "/Homo_sapiens.GRCh38.95_nodupes_genid.txt"), header = TRUE))
setkey(ref_annot, Gene_id)

#Loading dataset containing bulk RNA seq data from: iPS15, iPS15 EB, iPS19, iPS134, glomerular podocytes and ciPODs
Alldata <- read.csv(paste0(basedir, "/Alldata_dataset.csv"), header = TRUE)
rownames(Alldata) <- Alldata$X
Alldata$X <- NULL

#Opening iPS19 and iPS134 seq data
counts <- read.delim2(paste0(basedir, "/counts/RMC-JJ-b003_H3LCHBGXH_S1_R2.ReadCounts.tsv"))
counts_2 <- as.data.frame(counts)
counts_2$GENEID <- as.character(counts_2$GENEID)
#Repeat for every chromosome the following line:
counts_2$GENEID <- gsub(c("__chr1"), "", counts_2$GENEID)
counts_2 <- counts_2[!duplicated(counts_2$GENEID),]
counts_2 <- na.omit(counts_2)
rownames(counts_2) <- counts_2$GENEID
counts_2$GENEID <- NULL
write.csv(counts_2, paste0(basedir, "/iPS19 and iPS134 original_dataset.csv"))

#Making DESeq2 object Alldata and loading design
metadat <- read.csv(paste0(basedir, "/metadata_figureS5.csv"), sep = ",")
ddsHTSeq <- DESeqDataSetFromMatrix(counts_2, colData = metadat, design = ~ condition)
keep <- rowSums(counts(ddsHTSeq)) >=10
ddsHTSeq <- ddsHTSeq[keep,]
design <- read.table(paste0(basedir, "/design_figureS5.txt"), sep = "\t")

# Reading in metadata, which file is part of which group
metadat_f3 <- read.csv(paste0(basedir, "/metadata_figure3.csv"), sep = ",")
metadat_f4 <- read.csv(paste0(basedir, "/metadata_figure4.csv"), sep = ",")

#Making DESeq2 object Figure3 and loading design
Alldata <- as.data.frame(Alldata)
Alldata_f3 <- data.frame(Alldata$X, Alldata$RNA_15.01, Alldata$RNA_15.02, Alldata$RNA_15.03, Alldata$RNA_15.01_EB, Alldata$RNA_15.02_EB, Alldata$Glomerulus1,
                         Alldata$Glomerulus2, Alldata$Glomerulus3, Alldata$ciPOD1, Alldata$ciPOD2, Alldata$ciPOD3)
colnames(Alldata_f3) <- c("X", "RNA_15.01", "RNA_15.02", "RNA_15.03", "RNA_15.01_EB", "RNA_15.02_EB", "Glomerulus1", "Glomerulus2", "Glomerulus3", "ciPOD1", "ciPOD2", "ciPOD3")
rownames(Alldata_f3) <- Alldata_f3$X
Alldata_f3$X <- NULL
ddsHTSeq_f3 <- DESeqDataSetFromMatrix(Alldata_f3, colData = metadat_f3, design = ~ condition)
keep <- rowSums(counts(ddsHTSeq_f3)) >=10
ddsHTSeq_f3 <- ddsHTSeq_f3[keep,]
design_f3 <-read.table(paste0(basedir, "/design_figure3.txt"), sep = "\t")

#Making DESeq2 object Figure4 and loading design
Alldata <- as.data.frame(Alldata)
Alldata_f4 <- data.frame(Alldata$X, Alldata$RNA_19.01, Alldata$RNA_19.02, Alldata$RNA_19.03, Alldata$RNA_134_01, Alldata$RNA_134.02, Alldata$RNA_134.03, Alldata$Glomerulus1,
                         Alldata$Glomerulus2, Alldata$Glomerulus3, Alldata$ciPOD1, Alldata$ciPOD2, Alldata$ciPOD3)
colnames(Alldata_f4) <- c("X","RNA_19.01", "RNA_19.02", "RNA_19.03", "RNA_134.01", "RNA_134.02", "RNA_134.03", "Glomerulus1", "Glomerulus2", "Glomerulus3", "ciPOD1", "ciPOD2", "ciPOD3")
rownames(Alldata_f4) <- Alldata_f4$X
Alldata_f4$X <- NULL
ddsHTSeq_f4 <- DESeqDataSetFromMatrix(Alldata_f4, colData = metadat_f4, design = ~ condition)
keep <- rowSums(counts(ddsHTSeq_f4)) >=10
ddsHTSeq_f4 <- ddsHTSeq_f4[keep,]
design_f4 <-read.table(paste0(basedir, "/design_figure4.txt"), sep = "\t")

#Making DESeq2 object Figure3 and loading design
Alldata <- as.data.frame(Alldata)
metadat <- read.csv(paste0(basedir, "/metadata.csv"))
ddsHTSeq <- DESeqDataSetFromMatrix(Alldata, colData = metadat, design = ~ condition)
keep <- rowSums(counts(ddsHTSeq)) >=10
ddsHTSeq <- ddsHTSeq[keep,]
design <-read.table(paste0(basedir, "/design.txt"), sep = "\t")


##Heatmap
# I only want to use the counts to I extract them
heatmapcounts <- counts(ddsHTSeq_f3)
heatmapcounts <- counts(ddsHTSeq_f4)
heatmapcounts <- counts(ddsHTSeq)

# Log transform them if it is specified
heatmapcounts <- log10(heatmapcounts)
heatmapcounts[which(!is.finite(heatmapcounts))] <- 0

# Annotate the rownames and select the genes needed in the heatmap
#Podocyte genes
l <- c("WT1", "MAFB", "NPHS2", "PODXL", "SYNPO", "EMP2", "PTPRO", "NPHS1", "TCF21", "PLCE1",
       "SLC9A3R2", "PLA2R1")
#Downregulated genes in iPS19 vs iPS134
# Set the groupings for the row annotation in the heatmap
gc <- as.data.frame(subset(heatmapcounts, rownames(heatmapcounts) %in% l))
groups <- as.data.frame(metadat$condition)
rownames(groups) <- metadat$id
colnames(groups)[1] <- "condition"

# Ordering the rows in a specific way
or <- c(7, 8, 9, 10, 11, 1, 2, 3, 4, 5, 6)
gc <- as.data.frame(t(gc))
gc$or <- or
gc <- gc[order(gc$or),]
gc$or <- NULL
gc <- as.data.frame(t(gc))


# Creating the heatmap
pheatmap(gc, annotation_col = groups, cluster_cols = FALSE, cluster_rows = FALSE, filename = paste0(basedir, "/Heatmap15vsglomvscipod.tiff"))

# PROGENY
ddsHTSeq = estimateSizeFactors(ddsHTSeq)
ddsHTSeq = estimateDispersions(ddsHTSeq)
gene_expr = getVarianceStabilizedData(ddsHTSeq)

#Annotating matrix with HGNC symbols instead of ENSEMBL symbols
pathways <- progeny(gene_expr,scale = TRUE, organism = "Human", top = 100,
                    perm = 1, verbose = FALSE)
myColor = colorRampPalette(c("Darkblue", "white", "red"))(100)
pheatmap(pathways,fontsize=13, show_rownames = TRUE, cluster_rows = FALSE,
         color=myColor, main = "PROGENy", angle_col = 45, treeheight_col = 0,  
         border_color = NA)

dorothea_regulon_human <- get(data("dorothea_hs", package = "dorothea"))
regulon <- dorothea_regulon_human %>%
  dplyr::filter(confidence %in% c("A","B","C"))
TF_activity2 <- run_viper(gene_expr, dorothea_regulon_human,
                      options = list(method = "scale", minsize = 4, 
                                     eset.filter = FALSE, cores = 1, 
                                     verbose = FALSE))

## We select the 20 most variable TFs. (20*9 populations = 180)
TF_activity <- as.data.frame(TF_activity2)
TF_19 <- TF_activity[c("RNA_19.01", "RNA_19.02", "RNA_19.03")]
TF_134 <- TF_activity[c("RNA_134_01", "RNA_134.02", "RNA_134.03")]

TF_19$max <- apply(TF_19, 1, max)
TF_19$min <- apply(TF_19, 1, min)
TF_19$var <- TF_19$max - TF_19$min
TF_19$calc <- TF_19$max - TF_19$var
TF_19$avg <- apply(TF_19, 1, mean)
Top_20_calc <- top_n(TF_19, 20, calc)
Top_20_max <- top_n(TF_19, 20, max)

TF_134$max <- apply(TF_134, 1, max)
TF_134$min <- apply(TF_134, 1, min)
TF_134$var <- TF_134$max - TF_134$min
TF_134$calc <- TF_134$max - TF_134$var
TF_134$avg <- apply(TF_134, 1, mean)
Top_20_calc_134 <- top_n(TF_134, 20, calc)
Top_20_max_134 <- top_n(TF_134, 20, max)

avg19 <- TF_19$avg
avg134 <- TF_134$avg
name <- rownames(TF_19)
TF <- data.frame(name, avg19, avg134)
TF$diff <- TF$avg19 - TF$avg134
Top_20_up <- top_n(TF, 20, diff)
Top_20_down <- top_n(TF, -20, diff)

names <- rownames(Top_20_down)
names <- Top_20_up$name

calc_19 <- subset(TF_activity, rownames(TF_activity) %in% names)
calc_134 <- subset(TF_activity, rownames(TF_activity) %in% names)
max_19 <- subset(TF_activity, rownames(TF_activity) %in% names)
max_134 <- subset(TF_activity, rownames(TF_activity) %in% names)
diff_up <- subset(TF_activity, rownames(TF_activity) %in% names)
diff_down <- subset(TF_activity, rownames(TF_activity) %in% names)

myColor = colorRampPalette(c("Darkblue", "white", "red"))(100)
pheatmap(diff_up, fontsize=12, show_rownames = TRUE, cluster_rows = TRUE, cluster_cols = FALSE,
         color=myColor, main = "Dorothea_diff iPS19vsiPS134", angle_col = 45, treeheight_col = 0,  
         border_color = NA, filename = paste0(basedir, "/Dorothea_diff iPS19vsiPS134.pdf"), height = 35, width = 30)

basedir <- "E:/Jitske --Organoid paper/Bulk RNA/19vs134"

# Starting differential gene expression analysis and looping through the design file to make sure all comparisons are made
for (row in 1:nrow(design)){
  cond1 <- as.character(design[row, "V1"])
  cond2 <- as.character(design[row, "V2"])
  print(paste0(cond1, ", ",cond2))
  
  # Set the first condition/group at reference
  ddsHTSeq$condition <- relevel(ddsHTSeq$condition, ref = cond1)
  print(cond1)
  # Perform the differential gene expression analysis
  dds <- DESeq(ddsHTSeq)
  print(resultsNames(dds))
  # Select only one comparison, in this case the one that is compared to condition 2
  res <- results(dds, name=paste0("condition_", cond2,"_vs_",cond1))
  # Annotate rownames
  res$geneName <- ref_annot[rownames(res)]$Gene_name
  resOrdered <- res[order(res$padj),]
  head(subset(resOrdered, log2FoldChange >= 0 & padj <= 0.05))
  head(subset(resOrdered, log2FoldChange <= 0 & padj <= 0.05))
  num <- subset(resOrdered, padj <= 0.05)
  print(length(num$geneName))
  
  # Write the results to files
  write.csv(subset(resOrdered, log2FoldChange >= 0 & padj <= 0.05), file = paste0(basedir,"/deseq2_up_", cond1, "_vs_", cond2, ".csv"))
  write.csv(subset(resOrdered, log2FoldChange <= 0 & padj <= 0.05), file = paste0(basedir,"/deseq2_down_", cond1, "_vs_", cond2, ".csv"))
  #write.csv(resOrdered, file = paste0(basedir,"/deseq2_", cond1, "_vs_" , cond2, ".csv"))
  
  # Transform the data for figures
  ntd <- normTransform(dds)
  plotdds <- ntd[ , ntd$condition %in% c(cond1, cond2)]
  plota <- ntd
  
  # Make PCA plot for only the samples that belong to condition 1 and condition 2
  cairo_pdf(paste0(basedir, "/pca_deseq2_labels_", cond1, "_vs_", cond2, ".pdf"))
  pca <- plotPCA(plotdds, intgroup=c("condition"))
  nudge <- position_nudge(y = 1.5)
  print(pca + ggtitle(paste0("PCA plot of reference ", cond1, " vs ", cond2))+ geom_text(aes(label = name), position = nudge) +
          theme_classic())
  dev.off()
  
  # Make PCA for all samples
  cairo_pdf(paste0(basedir, "/pca_deseq2_labels_all.pdf"))
  pca <- plotPCA(plota, intgroup=c("condition"), returnData=TRUE)
  percentVar <- round(100 * attr(pca, "percentVar"))
  p <- ggplot(pca, aes(x=PC1, y=PC2, color=condition))
  p <- p + ggtitle("PCA plot of all samples")
  p <- p + geom_point(size=3) + xlab(paste0("PC1: ",percentVar[1],"% variance")) +
    ylab(paste0("PC2: ",percentVar[2],"% variance"))
  nudge <- position_nudge(y = 1.5)
  print(p + geom_text(aes(label = name), position = nudge))
  dev.off()
  
  # Make volcano plot
  cairo_pdf(paste0(basedir,"/volcano_plot_", cond1, "_vs_", cond2, ".pdf"))
  resOrdered$Significant <- ifelse(resOrdered$padj <0.05, "padj < 0.05", ifelse(abs(resOrdered$log2FoldChange) > 1, "LFC > 1", "None"))
  resOrdered <- as.data.frame(resOrdered)
  p <- ggplot(resOrdered, aes(x = log2FoldChange, y = -log10(pvalue))) +
    geom_point(aes(color = Significant), size=2) +
    scale_color_manual(values = c("#CC6666", "#000000", "#FF0000")) +
    theme_classic(base_size = 12) + theme(legend.position = "none") +
    geom_text_repel(
      data = subset(resOrdered, abs(log2FoldChange) > 1 | padj < 0.05)[1:20,],
      aes(label = geneName),
      size = 4,
      box.padding = unit(0.35, "lines"),
      point.padding = unit(0.3, "lines")
    ) +
    geom_vline(xintercept = c(-1, 1),col="#333333",lty=2) +
    geom_hline(yintercept = c(-log10(0.05)), col="#CC3333", lty=2)
  p <- p + ggtitle(paste0("Volcano plot of results of reference ", cond1, " vs ", cond2))
  print(p)
  dev.off()
  
  # Make heatmap of sample vs sample
  cairo_pdf(paste0(basedir, "/heatmap_normtransform.pdf"))
  sampleDists <- dist(t(assay(plota)))
  sampleDistMatrix <- as.matrix(sampleDists)
  rownames(sampleDistMatrix) <- paste(plota$condition, plota$type)
  colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)
  pheatmap(sampleDistMatrix, clustering_distance_rows = sampleDists, 
           clustering_distance_cols = sampleDists, col = colors)
  dev.off()
  
}

#ClusterProfiler 
library(clusterProfiler)
library(AnnotationDbi)
library(org.Hs.eg.db)

Up_genes_19 <- read.csv(paste0(basedir, "/deseq2_up_iPS19_vs_iPS134.csv"))
Down_genes_19 <- read.csv(paste0(basedir, "/deseq2_down_iPS19_vs_iPS134.csv"))

gmtfile <- "E:/Jitske --Organoid paper/GO_KEGG_HALLMARKH/h.all.v7.4.entrez.gmt"
gmtfile <- "E:/Jitske --Organoid paper/GO_KEGG_HALLMARKH/c2.all.v7.4.entrez.gmt"
gmtfile <- "E:/Jitske --Organoid paper/GO_KEGG_HALLMARKH/c5.all.v7.4.entrez.gmt"
H <- read.gmt(gmtfile)
C2 <- read.gmt(gmtfile)
C5 <- read.gmt(gmtfile)

Up_genes_19$X <- mapIds(org.Hs.eg.db, keys=Up_genes_19$X, column="ENTREZID", keytype="SYMBOL", multiVals="first")
Down_genes_19$X <- mapIds(org.Hs.eg.db, keys = Down_genes_19$X, column="ENTREZID", keytype="SYMBOL", multiVals="first")
Up_gene <- Up_genes_19$X
Down_gene <- Down_genes_19$X
Up_gene <- na.omit(Up_gene)
Down_gene <- na.omit(Down_gene)

#GO enrichment analysis
ggo_up <- groupGO(Up_gene, OrgDb = org.Hs.eg.db, readable = TRUE)
ggo_down <- groupGO(Down_gene, OrgDb = org.Hs.eg.db, readable = TRUE)
head(ggo_up)
head(ggo_down)

ego_up <- enrichGO(Up_gene, OrgDb = org.Hs.eg.db, readable = TRUE)
ego_down <- enrichGO(Down_gene, OrgDb = org.Hs.eg.db, readable = TRUE)
head(ego_up)
head(ego_down)
dotplot(ego_up, showCategory = 20)
dotplot(ego_down, showCategory = 20)
goplot(ego_up)
goplot(ego_down)

#KEGG enrichment analysis
kgo_up <- enrichKEGG(Up_gene, organism = "hsa")
kgo_down <- enrichKEGG(Down_gene, organism = "hsa")
head(kgo_up)
head(kgo_down)
dotplot(kgo_up, showCategory = 20)
dotplot(kgo_down, showCategory = 20)

kmgo_up <- enrichMKEGG(Up_gene, organism = "hsa")
kmgo_down <- enrichMKEGG(Down_gene, organism = "hsa")
head(kmgo_up)
head(kmgo_down)
dotplot(kmgo_up, showCategory = 20)
dotplot(kmgo_down, showCategory = 20)

#create genelist for over-representation analysis
geneList = Up_genes_19[,3]
names(geneList) = as.character(Up_genes_19[,1])
geneList = sort(geneList, decreasing = TRUE)
gseGO(geneList, OrgDb = org.Hs.eg.db, minGSSize = 100, maxGSSize = 500)
gseKEGG(geneList, organism = "hsa", minGSSize = 120)
gseMKEGG(geneList, organism = "hsa")
gseWP(geneList, organism = "Homo sapiens")

geneList = Down_genes_19[,3]
names(geneList) = as.character(Down_genes_19[,1])
geneList = sort(geneList, decreasing = TRUE)
gseGO(geneList, OrgDb = org.Hs.eg.db, minGSSize = 100, maxGSSize = 500)
gseKEGG(geneList, organism = "hsa", minGSSize = 120)
gseMKEGG(geneList, organism = "hsa")
gseWP(geneList, organism = "Homo sapiens")

#Pathview analysis
pathview(geneList, pathway.id = "hsa04512", species = "hsa")
pathview(geneList, pathway.id = "hsa04151", species = "hsa")
pathview(geneList, pathway.id = "hsa04130", species = "hsa")
pathview(geneList, pathway.id = "hsa04070", species = "hsa")
pathview(geneList, pathway.id = "hsa04510", species = "hsa")
pathview(geneList, pathway.id = "hsa04520", species = "hsa")
pathview(geneList, pathway.id = "hsa04530", species = "hsa")
pathview(geneList, pathway.id = "hsa04540", species = "hsa")
pathview(geneList, pathway.id = "hsa04810", species = "hsa")
pathview(geneList, pathway.id = "hsa04070", species = "hsa")
pathview(geneList, pathway.id = "hsa04514", species = "hsa")

#Hallmark
Hallmark_up <- enricher(Up_gene, TERM2GENE = H)
head(Hallmark_up)
dotplot(Hallmark_up, showCategory = 30)

Hallmark_down <- enricher(Down_gene, TERM2GENE = H)
head(Hallmark_down)
dotplot(Hallmark_down, showCategory = 30)

#WikiPathways
get_wp_organisms()
WP <- enrichWP(gene = Down_gene, organism = "Homo sapiens")
WP <- enrichPathway(gene = Down_gene, readable = TRUE)
head(WP)
dotplot(WP)
