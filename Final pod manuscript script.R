basedir <- "E:/Jitske --Organoid paper/"
EB <- readRDS(file = paste0(basedir, "/Finalizing pod paper/EB_annotated.rds"))
EB <- readRDS(file = paste0(basedir, "/Finalizing pod paper/EB_annotated with sub clusters.rds"))

saveRDS(EB, file = paste0(basedir, "/Finalizing pod paper/EB_annotated.rds"))
saveRDS(All_pods, file = paste0(basedir, "/Finalizing pod paper/Allpods_integrated progeny dorothea.rds"))

library(Seurat)
library(dplyr)
library(harmony)
library(progeny)
library(tidyr)
library(tibble)
library(pheatmap)
library(dorothea)
library(biomaRt)
library(org.Hs.eg.db)
library(clusterProfiler)
library(CrossTalkeR)

##Start script by opening 10x data ad creating Seurat object
CK97.data <- Read10X(data.dir = paste0(basedir, "Raw data/filtered_feature_bc_matrix"))
EB <- CreateSeuratObject(counts = CK97.data, project = "EB", min.cells = 3, min.features = 200)

#Perform QC
EB[["percent.mt"]] <- PercentageFeatureSet(EB, pattern = "^MT-")
EB[["percent.rb"]] <- PercentageFeatureSet(EB, pattern = "^RP[SL]")
VlnPlot(EB, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb"))
EB <- subset(EB, subset = nFeature_RNA > 200 & nFeature_RNA < 3000 & percent.mt < 20)

#Seurat workflow
EB <- NormalizeData(EB, normalization.method = "LogNormalize", scale.factor = 10000)
EB <- FindVariableFeatures(EB, selection.method = "vst", nfeatures = 2000)
EB <- ScaleData(EB)
EB <- RunPCA(EB)

#Visualize PCs in heatmap of first 200 cells, identify significant PCs
DimHeatmap(object = EB, dims = 1:20, reduction = "pca", cells = 200, balanced = TRUE)
ElbowPlot(EB, ndims = 50)

#Find neighbors and clusters and than run UMAP or TSNE
EB <- FindNeighbors(EB, reduction = "pca", dims = 1:20)
EB <- FindClusters(EB, resolution = 0.7)
EB <- RunUMAP(EB, reduction = "pca", dims = 1:20)
DimPlot(EB, reduction = "umap", label = TRUE)

#Find markers of the cluster
Cluster.markers.EB <- FindAllMarkers(EB)

#Name the clusters according to the genes
DimPlot(EB, label = TRUE)
EB <- RenameIdents(
  EB, `0` = "PT/LH/DT", `1` = "Stroma_1", `2` = "Stroma_2", `3` = "Podocyte", `4` = "Stroma_3", 
  `5` = "Stroma_4", `6` = "Stroma/Neural progenitor", `7` = "Stroma_5", `8` = "Stroma/Neuron", `9` = "Loop progenitor", `10` = "Neuron/Glial",
  `11` = "DT/CD", `12` = "Podocyte precursor")

openxlsx::write.xlsx(Cluster.markers.EB, asTable = TRUE, row.names = TRUE, file = "Cluster markers EB.xls")

#Cell cycle scoring and projecting on the UMAP
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes
EB <- CellCycleScoring(EB, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
DimPlot(EB)

#Determine top 5 cluster markers per group and plot in a heatmap
EB_top5 <- Cluster_markers_all %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
or <- c("6", "6", "6", "6", "6", "5", "5", "5", "5", "5", "3", "3", "3", "3", "3", "4", "4", "4", "4", "4",
        "14", "14", "14", "14", "14", "10", "10", "10", "10", "10", "16", "16", "16", "16", "16", "1", "1", "1", "1", "1",
        "7", "7", "7", "7", "7", "2", "2", "2", "2", "2", "9", "9", "9", "9", "9", "17", "17", "17", "17", "17",
        "8", "8", "8", "8", "8", "13", "13", "13", "13", "13", "11", "11", "11", "11", "11", "15", "15", "15", "15", "15",
        "12", "12", "12", "12", "12")
EB_top5$order <- or
EB_top5 <- EB_top5[order(EB_top5$order),]
EB_top5$order <- NULL

Idents(EB) <- "sub_cluster"
DoHeatmap(subset(EB, downsample = 100), features = EB_top5$gene, angle = 90, size = 3)
#Set order of clusters by checking the levels and than changing the levels
EB@active.ident <- factor(x = EB@active.ident, levels = c("Podocyte precursor", "Podocyte Cluster 1",
                                                          "Podocyte Cluster 2", "Podocyte Cluster 3", "Mesangial", "EC", "DT/CD", "PT/LH/DT", "Loop progenitor", 
                                                          "Stroma_1", "Stroma_2", "Stroma_3", "Stroma_4", "Stroma_5", "Stroma/Neuron",
                                                          "Stroma/Neural progenitor", "Neuron/Glial"))

##Subsetting based on Features, EC and mesangial
FeaturePlot(EB, features = c("PLVAP", "ICAM1", "PECAM1", "CD34", "CDH5", "CES1", "EMCN", "ERG"))
FeaturePlot(EB, features = c("PDGFRA", "PDGFRB", "GATA3", "CDH1"))
EB_mesangial <- subset(EB, subset = GATA3 > 0 & CDH1 <= 0)
EB_EC <- subset(EB, subset = PLVAP > 0 | ICAM1 > 0 | PECAM1 > 0 | CD34 > 0 | CDH5 > 0)        
EB_EC <- subset(EB, subset = PLVAP > 0 | ICAM1 > 0 | PECAM1 > 0 | CD34 > 0 | CDH5 > 0 | CES1 > 0 | EMCN > 0)        
FeaturePlot(EB_EC, features = c("PLVAP", "ICAM1", "PECAM1", "CD34", "CDH5"))
#Subset podocytes and subclustering
EB_pods <- subset(EB, idents = "Podocyte")
ElbowPlot(EB_pods)
EB_pods <- FindNeighbors(EB_pods, dims = 1:12)
EB_pods <- FindClusters(EB_pods, resolution = 0.5)
EB_pods <- RunUMAP(EB_pods, dims = 1:12)
DimPlot(EB_pods, cols = c("green", "blue", "red"), label = TRUE)
DotPlot(EB_pods, features = c("NPHS1", "NPHS2", "SYNPO", "WT1", "PODXL", "MAFB", "SOST", "COL4A1", "COL4A2", "COL4A3", "COL4A4", "COL4A5"), scale.by = "size", dot.scale = 9, col.min = 0) + RotatedAxis()

#Generate a new column called sub_cluster in the metadata
EB$sub_cluster <- as.character(Idents(EB))
EB_pods <- RenameIdents(EB_pods, `0` = "Cluster 1", `1` = "Cluster 2", `2` = "Cluster 3")

#Change the information of cells containing sub-cluster information
EB$sub_cluster[Cells(EB_EC)] <- paste("EC")
EB$sub_cluster[Cells(EB_mesangial)] <- paste("Mesangial")
EB$sub_cluster[Cells(EB_pods)] <- paste("Podocyte", Idents(EB_pods))
DimPlot(EB, group.by = "sub_cluster")
Idents(EB) <- "sub_cluster"
DimPlot(EB, reduction = "umap", group.by = "sub_cluster", cols = c('#CD9600', 'Black', '#F8766D', 'Green', '#7CAE00', '#0CB702',
                                                                  'Blue', 'Red', '#00BFC4', '#00B8E7', '#00A9FF', '#00BE67',
                                                                  'Purple', '#C77CFF', '#ED68ED', '#FF61CC', '#FF68A1'))

#Show VEGFA expression in the organoid clusters
DotPlot(EB, features = "VEGFA", group.by = "sub_cluster")

#Merging pods with adult and fetal
Idents(object = Alldata) <- "sub_cluster"
EB_pod <- subset(EB, idents = c("Podocyte Cluster 1", "Podocyte Cluster 2", "Podocyte Cluster 3"))
Adult_pod <- readRDS(paste0(basedir, "Human adult kidney/Results/Adult kidney_podocytes dataset seurat"))
Fetal_pod <- readRDS(paste0(basedir, "Fetal kidney 17w/Podocyte subcluster"))

All_pods <- merge(EB_pod, c(Adult_pod, Fetal_pod), add.cell.ids = c("Organoid", "Adult", "Fetal"))
DotPlot(All_pods, features = c("NPHS1", "NPHS2", "SYNPO", "WT1", "PODXL", "SOST", "MAFB", "COL4A1", "COL4A2", "COL4A3", "COL4A4", "COL4A5"), scale.min = 0, scale.by = "size", dot.scale = 7) +RotatedAxis()
All_pods <- RenameIdents(All_pods, `9` = "Adult podocytes", `12` = "Fetal podocytes")
All_pods <- RenameIdents(All_pods, "Podocyte Cluster 1" = "Cluster 1", "Podocyte Cluster 2" = "Cluster 2", "Podocyte Cluster 3" = "Cluster 3")
DotPlot(All_pods, features = c("VEGFA"), scale.min = 0, scale.by = "size", dot.scale = 7) +RotatedAxis()

All_pods$new <- as.character(Idents(All_pods))
All_pods$new[Cells(EB_pod)] <- paste("EB")
All_pods$new[Cells(Adult_pod)] <- paste("Adult")
All_pods$new[Cells(Fetal_pod)] <- paste("Fetal")

#Progeny
CellsCluster <- data.frame(Cell = names(All_pods@active.ident), 
                           CellType = as.character(All_pods@active.ident), 
                           stringsAsFactors = FALSE)

#Progeny on pod clusters
All_pods <- progeny(All_pods, scale=FALSE, organism="Human", top=500, perm=1, 
                    return_assay = TRUE)
All_pods <- Seurat::ScaleData(All_pods, assay = "progeny")
progeny_scores_df_EB <- 
  as.data.frame(t(GetAssayData(All_pods, slot = "scale.data", 
                               assay = "progeny"))) %>%
  rownames_to_column("Cell") %>%
  gather(Pathway, Activity, -Cell) 

progeny_scores_df_EB <- inner_join(progeny_scores_df_EB, CellsCluster)

summarized_progeny_scores_EB <- progeny_scores_df_EB %>% 
  group_by(Pathway, CellType) %>%
  summarise(avg = mean(Activity), std = sd(Activity))

summarized_progeny_scores_df_EB <- summarized_progeny_scores_EB %>%
  dplyr::select(-std) %>%   
  spread(Pathway, avg) %>%
  data.frame(row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)

openxlsx::write.xlsx(summarized_progeny_scores_df_EB, asTable = TRUE, row.names = TRUE, file = "Progeny scores EB.xls")

#Set order of heatmap
or <- c("1", "2", "5", "3", "4")
summarized_progeny_scores_df_EB$order <- or
summarized_progeny_scores_df_EB <- summarized_progeny_scores_df_EB[order(summarized_progeny_scores_df_EB$order),]
summarized_progeny_scores_df_EB$order <- NULL

paletteLength = 100
myColor = colorRampPalette(c("Darkblue", "white","red"))(paletteLength)

progenyBreaks_EB = c(seq(min(summarized_progeny_scores_df_EB), 0, 
                         length.out=ceiling(paletteLength/2) + 1),
                     seq(max(summarized_progeny_scores_df_EB)/paletteLength, 
                         max(summarized_progeny_scores_df_EB), 
                         length.out=floor(paletteLength/2)))
progeny_hmap_EB <- pheatmap(t(summarized_progeny_scores_df_EB[,-1]),fontsize=14, 
                            fontsize_row = 10, 
                            color=myColor, breaks = progenyBreaks_EB, 
                            main = "PROGENy podocytes", angle_col = 45,
                            treeheight_col = 0,  border_color = NA, cluster_cols = FALSE)


#Integrate with harmony
All_pods <- NormalizeData(All_pods, normalization.method = "LogNormalize", scale.factor = 10000)
All_pods <- FindVariableFeatures(All_pods, selection.method = "vst", nfeatures = 2000)
All_pods <- ScaleData(All_pods)
All_pods <- RunPCA(All_pods)
All_pods <- RunHarmony(All_pods, "new", plot_convergence = TRUE)
DimPlot(All_pods, reduction = "harmony")
DotPlot(All_pods, features = c("NPHS1", "NPHS2", "WT1", "SYNPO", "PODXL", "MAFB", "SOST", "COL4A1", "COL4A2", "COL4A3", "COL4A4", "COL4A5"))


All_pods <- FindNeighbors(All_pods, reduction = "harmony", dims = 1:25)
All_pods <- FindClusters(All_pods, reduction = "harmony", resolution = 0.7)
All_pods <- RunUMAP(All_pods, reduction = "harmony", dims = 1:25)
DimPlot(All_pods, reduction = "harmony")

CellsCluster <- data.frame(Cell = names(All_pods@active.ident), 
                           CellType = as.character(All_pods@active.ident), 
                           stringsAsFactors = FALSE)

#Progeny on pod clusters
All_pods <- progeny(All_pods, scale=FALSE, organism="Human", top=500, perm=1, 
                    return_assay = TRUE)
All_pods <- Seurat::ScaleData(All_pods, assay = "progeny")
progeny_scores_df_EB <- 
  as.data.frame(t(GetAssayData(All_pods, slot = "scale.data", 
                               assay = "progeny"))) %>%
  rownames_to_column("Cell") %>%
  gather(Pathway, Activity, -Cell) 

progeny_scores_df_EB <- inner_join(progeny_scores_df_EB, CellsCluster)

summarized_progeny_scores_EB <- progeny_scores_df_EB %>% 
  group_by(Pathway, CellType) %>%
  summarise(avg = mean(Activity), std = sd(Activity))

summarized_progeny_scores_df_EB <- summarized_progeny_scores_EB %>%
  dplyr::select(-std) %>%   
  spread(Pathway, avg) %>%
  data.frame(row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)

#Set order of heatmap
or <- c("4", "1", "2", "3", "5")
summarized_progeny_scores_df_EB$order <- or
summarized_progeny_scores_df_EB <- summarized_progeny_scores_df_EB[order(summarized_progeny_scores_df_EB$order),]
summarized_progeny_scores_df_EB$order <- NULL

paletteLength = 100
myColor = colorRampPalette(c("Darkblue", "white","red"))(paletteLength)

progenyBreaks_EB = c(seq(min(summarized_progeny_scores_df_EB), 0, 
                         length.out=ceiling(paletteLength/2) + 1),
                     seq(max(summarized_progeny_scores_df_EB)/paletteLength, 
                         max(summarized_progeny_scores_df_EB), 
                         length.out=floor(paletteLength/2)))
progeny_hmap_EB <- pheatmap(t(summarized_progeny_scores_df_EB[,-1]),fontsize=14, 
                            fontsize_row = 10, 
                            color=myColor, breaks = progenyBreaks_EB, 
                            main = "PROGENy podocytes", angle_col = 45,
                            treeheight_col = 0,  border_color = NA, cluster_cols = FALSE)

##Perform TF analysis using Dorothea
## We read Dorothea Regulons for Human:
dorothea_regulon_human <- get(data("dorothea_hs", package = "dorothea"))

## We obtain the regulons based on interactions with confidence level A, B and C
regulon <- dorothea_regulon_human %>%
  dplyr::filter(confidence %in% c("A","B","C"))

## We compute Viper Scores 
All_pods <- run_viper(All_pods, dorothea_regulon_human,
                     options = list(method = "scale", minsize = 4, 
                                    eset.filter = FALSE, cores = 1, 
                                    verbose = FALSE))
AddMetaData()
## We compute the Nearest Neighbours to perform cluster
DefaultAssay(object = All_pods) <- "dorothea"
All_pods <- ScaleData(All_pods)
All_pods <- RunPCA(All_pods, features = rownames(All_pods), verbose = FALSE)
Idents(object=All_pods) <- "new"
Dorothea_markers_pods <- FindAllMarkers(All_pods, only.pos = FALSE, min.pct = 0.25, 
                                      logfc.threshold = 0.25, verbose = FALSE)

## We transform Viper scores, scaled by seurat, into a data frame to better 
## handling the results
viper_scores_df <- GetAssayData(All_pods, slot = "scale.data", 
                                assay = "dorothea") %>%
  data.frame(check.names = F) %>%
  t()
## We create a data frame containing the cells and their clusters
CellsClusters <- data.frame(cell = names(Idents(All_pods)), 
                            cell_type = as.character(Alldata$new),
                            check.names = F)
## We create a data frame with the Viper score per cell and its clusters
viper_scores_clusters <- viper_scores_df  %>%
  data.frame() %>% 
  rownames_to_column("cell") %>%
  gather(tf, activity, -cell) %>%
  inner_join(CellsClusters)
## We summarize the Viper scores by cellpopulation
summarized_viper_scores <- viper_scores_clusters %>% 
  group_by(tf, cell_type) %>%
  summarise(avg = mean(activity),
            std = sd(activity))

## We select the 20 most variable TFs. (20*9 populations = 180)
highly_variable_tfs <- summarized_viper_scores %>%
  group_by(tf) %>%
  mutate(var = var(avg))  %>%
  ungroup() %>%
  top_n(200, var) %>%
  distinct(tf)

## We select the 20 highest expressed TFs. (20*9 populations = 180)
highly_variable_tfs <- summarized_viper_scores %>%
  group_by(tf) %>%
  ungroup() %>%
  top_n(10, avg) %>%
  distinct(tf)


## We prepare the data for the plot
summarized_viper_scores_df <- summarized_viper_scores %>%
  semi_join(highly_variable_tfs, by = "tf") %>%
  dplyr::select(-std) %>%   
  spread(tf, avg) %>%
  data.frame(row.names = 1, check.names = FALSE) 

#Set order of heatmap
or <- c("4", "1", "2", "3", "5")
summarized_viper_scores_df$order <- or
summarized_viper_scores_df <- summarized_viper_scores_df[order(summarized_viper_scores_df$order),]
summarized_viper_scores_df$order <- NULL


palette_length = 100
my_color = colorRampPalette(c("Darkblue", "white","red"))(palette_length)
my_breaks <- c(seq(min(summarized_viper_scores_df), 0, 
                   length.out=ceiling(palette_length/2) + 1),
               seq(max(summarized_viper_scores_df)/palette_length, 
                   max(summarized_viper_scores_df), 
                   length.out=floor(palette_length/2)))
viper_hmap <- pheatmap(t(summarized_viper_scores_df),fontsize=14, 
                       fontsize_row = 10, 
                       color=my_color, breaks = my_breaks, 
                       main = "Highest expressed TFs podocyte clusters", angle_col = 45,
                       treeheight_col = 0,  border_color = NA, cluster_cols = FALSE) 

#Optional: Get cluster markers for all clusters & podocyte clusters vs adult and fetal
Idents(EB) <- "sub_cluster"
Cluster_markers_all <- FindAllMarkers(EB, only.pos = FALSE, min.pct = 0.25, 
                                      logfc.threshold = 0.25, verbose = FALSE)
openxlsx::write.xlsx(Cluster_markers_all, asTable = TRUE, row.names = TRUE, file = "Cluster markers EB+subclusters.xls")

Idents(All_pods) <- "new"
DefaultAssay(object = All_pods) <- "RNA"
Cluster_markers <- FindAllMarkers(All_pods, only.pos = FALSE)
openxlsx::write.xlsx(Cluster_markers, asTable = TRUE, row.names = TRUE, file = "Cluster markers podcl_vs_adult_vs_fetal.xls")

#Optional: Filter clusters for the once you want to ananlyze with CellphoneDB 
EB_woneuron <- subset(EB, idents = c("Stroma_3", "Stroma_4", "Stroma_1", "PT/LH/DT", "Stroma_2", 
                                               "Podocyte Cluster 1", "Stroma/Neural progenitor", "Stroma/Neuron", "Loop progenitor",
                                               "DT/CD", "Podocyte Cluster 2", "Podocyte Cluster 3", "Stroma_5", "Podocyte precursor", "Mesangial", "EC"))

EB_woneuron <- subset(EB, idents = c("Stroma_3", "Stroma_4", "Stroma_1", "PT/LH/DT", "Stroma_2", 
                                     "Podocyte Cluster 1", "Loop progenitor",
                                     "DT/CD", "Podocyte Cluster 2", "Podocyte Cluster 3", "Stroma_5", "Podocyte precursor", "Mesangial", "EC"))

EB_woneuron <- EB

DimPlot(EB_woneuron, label = TRUE)

############CellphoneDB
counts <- as.data.frame(
  as.matrix(
    EB_woneuron$RNA@data)
)
ensembl = useMart("ensembl",dataset="hsapiens_gene_ensembl")
genes  <-  getBM(filters='hgnc_symbol',
                 attributes = c('ensembl_gene_id','hgnc_symbol'),
                 values = rownames(counts),
                 mart = ensembl)

counts <- counts[rownames(counts) %in% genes$hgnc_symbol,]

counts <- tibble::rownames_to_column(
  as.data.frame(counts), var = 'hgnc_symbol')

counts <- plyr::join(counts, genes)

counts$hgnc_symbol <- NULL

counts <- cbind(counts[,which(colnames(counts) == 'ensembl_gene_id')], counts)

colnames(counts)[1] <- 'Gene'
counts$ensembl_gene_id <- NULL

metadata <- data.frame(Cell = rownames(EB_woneuron@meta.data),
                       cell_type = EB_woneuron@meta.data$sub_cluster
)

write.table(counts,
            file = paste0(basedir, 'Finalizing pod paper/LR interactions/EBcounts.txt'),
            quote = F,
            col.names = T,
            row.names = F,
            sep = '\t')

write.table(metadata,
            file = paste0(basedir, 'Finalizing pod paper/LR interactions/EBmeta.txt'),
            quote = F,
            col.names = T,
            row.names = F,
            sep = '\t')

###KEGG/HalmarkH and GO
gmtfile <- "E:/Jitske --Organoid paper/GO_KEGG_HALLMARKH/h.all.v7.2.entrez.xls"
H <- read.gmt(gmtfile)
gmtfileall <- "E:/Jitske --Organoid paper/GO_KEGG_HALLMARKH/msigdb.v7.2.entrez.xls"
MSig <- read.gmt(gmtfileall)

#Create dataframe that contains, clusterID/gene/adj.p.value and fold change
df_clustermarkers <- data.frame("Gene" = Cluster_markers_all$gene, "Log2FC" = Cluster_markers_all$avg_log2FC, "p value adjusted" = Cluster_markers_all$p_val_adj, "Cluster" = Cluster_markers_all$cluster)
#Replace gene symbols with ENTREZIDs
df_clustermarkers$Gene <- mapIds(org.Hs.eg.db, keys=df_clustermarkers$Gene, column="ENTREZID", keytype="SYMBOL", multiVals="first")
df_clustermarkers$group[df_clustermarkers$Log2FC < 0] <- "downregulated"
df_clustermarkers$group[df_clustermarkers$Log2FC > 0] <- "upregulated"
df_clustermarkers_up <- df_clustermarkers %>% filter(group == "upregulated")
df_clustermarkers_down <- df_clustermarkers %>% filter(group == "downregulated")
df_clustermarkers_up <- df_clustermarkers_up %>% filter(p.value.adjusted <= 0.05)
df_clustermarkers_down <- df_clustermarkers_down %>% filter(p.value.adjusted <= 0.05)
df_clustermarkers_up <- na.omit(df_clustermarkers_up)
df_clustermarkers_down <- na.omit(df_clustermarkers_down)

Stroma1 <- df_clustermarkers_up %>% filter(Cluster == "Stroma_1")
Stroma2 <- df_clustermarkers_up %>% filter(Cluster == "Stroma_2")
Stroma3 <- df_clustermarkers_up %>% filter(Cluster == "Stroma_3")
Stroma4 <- df_clustermarkers_up %>% filter(Cluster == "Stroma_4")
Stroma5 <- df_clustermarkers_up %>% filter(Cluster == "Stroma_5")
Stroma_Neuron <- df_clustermarkers_up %>% filter(Cluster == "Stroma/Neuron")
Stroma_Neural <- df_clustermarkers_up %>% filter(Cluster == "Stroma/Neural progenitor")
PTLHDT <- df_clustermarkers_up %>% filter(Cluster == "PT/LH/DT")
Podpre <- df_clustermarkers_up %>% filter(Cluster == "Podocyte precursor")
Podcl1 <- df_clustermarkers_up %>% filter(Cluster == "Podocyte Cluster 1")
Podcl2 <- df_clustermarkers_up %>% filter(Cluster == "Podocyte Cluster 2")
Podcl3 <- df_clustermarkers_up %>% filter(Cluster == "Podocyte Cluster 3")
Mes <- df_clustermarkers_up %>% filter(Cluster == "Mesangial")
Lp <- df_clustermarkers_up %>% filter(Cluster == "Loop progenitor")
EC <- df_clustermarkers_up %>% filter(Cluster == "EC")
DTCD <- df_clustermarkers_up %>% filter(Cluster == "DT/CD")

Stroma1 <- Stroma1$Gene
Stroma1 <- as.integer(Stroma1)
Stroma2 <- Stroma2$Gene
Stroma2 <- as.integer(Stroma2)
Stroma3 <- Stroma3$Gene
Stroma3 <- as.integer(Stroma3)
Stroma4 <- Stroma4$Gene
Stroma4 <- as.integer(Stroma4)
Stroma5 <- Stroma5$Gene
Stroma5 <- as.integer(Stroma5)
Stroma_Neuron <- Stroma_Neuron$Gene
Stroma_Neuron <- as.integer(Stroma_Neuron)
Stroma_Neural <- Stroma_Neural$Gene
Stroma_Neural <- as.integer(Stroma_Neural)
PTLHDT <- PTLHDT$Gene
PTLHDT <- as.integer(PTLHDT)
Podpre <- Podpre$Gene
Podpre <- as.integer(Podpre)
Podcl1 <- Podcl1$Gene
Podcl1 <- as.integer(Podcl1)
Podcl2 <- Podcl2$Gene
Podcl2 <- as.integer(Podcl2)
Podcl3 <- Podcl3$Gene
Podcl3 <- as.integer(Podcl3)
Mes <- Mes$Gene
Mes <- as.integer(Mes)
Lp <- Lp$Gene
Lp <- as.integer(Lp)
EC <- EC$Gene
EC <- as.integer(EC)
DTCD <- DTCD$Gene
DTCD <- as.integer(DTCD)

Clusters_compared <- list("Stroma 1" = Stroma1, "Stroma 2" = Stroma2, "Stroma 3" = Stroma3, "Stroma 4" = Stroma4, "Stroma 5" = Stroma5,
                          "Stroma/Neuron" = Stroma_Neuron, "Stroma/Neural progenitor" = Stroma_Neural,
                          "PT/LH/DT" = PTLHDT, "Podocyte precursor" = Podpre, 
                          "Podocyte Cluster 1" = Podcl1, "Podocyte Cluster 2" = Podcl2, "Podocyte Cluster 3" = Podcl3,
                          "Mesangial" = Mes, "Loop progenitor" = Lp, "EC" = EC, "DT/CD" = DTCD)

formula_res1 <- compareCluster(Clusters_compared, OrgDb = 'org.Hs.eg.db', fun="enrichGO")
dotplot(formula_res1, title = "GO term enrichment")
formula_res1 <- compareCluster(Clusters_compared, fun="enrichKEGG")
dotplot(formula_res1)
formula_res1 <- compareCluster(Clusters_compared, fun="enricher", TERM2GENE = H)
dotplot(formula_res1)

#GO/KEGG/Hallmark for podocyte cluster vs adult and fetal
df_clustermarkers <- data.frame("Gene" = Cluster_markers$gene, "Log2FC" = Cluster_markers$avg_log2FC, "p value adjusted" = Cluster_markers$p_val_adj, "Cluster" = Cluster_markers$cluster)
#Replace gene symbols with ENTREZIDs
df_clustermarkers$Gene <- mapIds(org.Hs.eg.db, keys=df_clustermarkers$Gene, column="ENTREZID", keytype="SYMBOL", multiVals="first")
df_clustermarkers$group[df_clustermarkers$Log2FC < 0] <- "downregulated"
df_clustermarkers$group[df_clustermarkers$Log2FC > 0] <- "upregulated"
df_clustermarkers_up <- df_clustermarkers %>% filter(group == "upregulated")
df_clustermarkers_down <- df_clustermarkers %>% filter(group == "downregulated")
df_clustermarkers_up <- df_clustermarkers_up %>% filter(p.value.adjusted <= 0.05)
df_clustermarkers_down <- df_clustermarkers_down %>% filter(p.value.adjusted <= 0.05)
df_clustermarkers_up <- na.omit(df_clustermarkers_up)
df_clustermarkers_down <- na.omit(df_clustermarkers_down)

formula_res1 <- compareCluster(Gene~Cluster, data=df_clustermarkers_up, OrgDb = 'org.Hs.eg.db', fun="enrichGO")
formula_res1 <- compareCluster(Gene~Cluster, data=df_clustermarkers_up, fun="enrichKEGG")
formula_res1 <- compareCluster(Gene~Cluster, data=df_clustermarkers_up, fun="enricher", TERM2GENE = H)
dotplot(formula_res1)

###LR interactions using CrossTalkeR

#CrossTalkeR can't work with '_', so we change all 'Stroma_x' names to 'Stroma x':
EB_significant_means <- read.csv(paste0(basedir, "Finalizing pod paper/LR interactions/Output_EB/EB_filtered_corrected.csv"))
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_1', 'Stroma 1', 
                                              EB_significant_means$Ligand.Cluster)
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_2', 'Stroma 2', 
                                              EB_significant_means$Ligand.Cluster)
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_3', 'Stroma 3', 
                                              EB_significant_means$Ligand.Cluster)
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_4', 'Stroma 4', 
                                              EB_significant_means$Ligand.Cluster)
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_5', 'Stroma 5', 
                                              EB_significant_means$Ligand.Cluster)

EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_1', 'Stroma 1', 
                                                EB_significant_means$Receptor.Cluster)
EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_2', 'Stroma 2', 
                                                EB_significant_means$Receptor.Cluster)
EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_3', 'Stroma 3', 
                                                EB_significant_means$Receptor.Cluster)
EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_4', 'Stroma 4', 
                                                EB_significant_means$Receptor.Cluster)
EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_5', 'Stroma 5', 
                                                EB_significant_means$Receptor.Cluster)
write.csv(EB_significant_means, file = paste0(basedir, "Finalizing pod paper/LR interactions/Output_EB/EB_filtered_corrected_wounderscore.csv"))

#Second dataset
EB_significant_means <- read.csv(paste0(basedir, "Finalizing pod paper/LR interactions/Output_EBwoneuron/EBwoneuron_filtered_corrected.csv"))
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_1', 'Stroma 1', 
                                              EB_significant_means$Ligand.Cluster)
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_2', 'Stroma 2', 
                                              EB_significant_means$Ligand.Cluster)
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_3', 'Stroma 3', 
                                              EB_significant_means$Ligand.Cluster)
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_4', 'Stroma 4', 
                                              EB_significant_means$Ligand.Cluster)
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_5', 'Stroma 5', 
                                              EB_significant_means$Ligand.Cluster)

EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_1', 'Stroma 1', 
                                                EB_significant_means$Receptor.Cluster)
EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_2', 'Stroma 2', 
                                                EB_significant_means$Receptor.Cluster)
EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_3', 'Stroma 3', 
                                                EB_significant_means$Receptor.Cluster)
EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_4', 'Stroma 4', 
                                                EB_significant_means$Receptor.Cluster)
EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_5', 'Stroma 5', 
                                                EB_significant_means$Receptor.Cluster)
write.csv(EB_significant_means, file = paste0(basedir, "Finalizing pod paper/LR interactions/Output_EBwoneuron/EBwoneuron_filtered_corrected_wounderscore.csv"))

#Third dataset
EB_significant_means <- read.csv(paste0(basedir, "Finalizing pod paper/LR interactions/Output_EBwoallneuron/EBwoallneuron_filtered_corrected.csv"))
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_1', 'Stroma 1', 
                                              EB_significant_means$Ligand.Cluster)
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_2', 'Stroma 2', 
                                              EB_significant_means$Ligand.Cluster)
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_3', 'Stroma 3', 
                                              EB_significant_means$Ligand.Cluster)
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_4', 'Stroma 4', 
                                              EB_significant_means$Ligand.Cluster)
EB_significant_means$Ligand.Cluster <- ifelse(EB_significant_means$Ligand.Cluster == 'Stroma_5', 'Stroma 5', 
                                              EB_significant_means$Ligand.Cluster)

EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_1', 'Stroma 1', 
                                                EB_significant_means$Receptor.Cluster)
EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_2', 'Stroma 2', 
                                                EB_significant_means$Receptor.Cluster)
EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_3', 'Stroma 3', 
                                                EB_significant_means$Receptor.Cluster)
EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_4', 'Stroma 4', 
                                                EB_significant_means$Receptor.Cluster)
EB_significant_means$Receptor.Cluster <- ifelse(EB_significant_means$Receptor.Cluster == 'Stroma_5', 'Stroma 5', 
                                                EB_significant_means$Receptor.Cluster)
write.csv(EB_significant_means, file = paste0(basedir, "Finalizing pod paper/LR interactions/Output_EBwoallneuron/EBwoallneuron_filtered_corrected_wounderscore.csv"))

paths <- c('EB' = paste0(basedir, "Finalizing pod paper/LR interactions/Output_EBwoallneuron/EBwoallneuron_filtered_corrected_wounderscore.csv"))
data_EB <- generate_report(lrpaths = paths, out_path = paste0(basedir, "Finalizing pod paper/LR interactions/CrossTalkeR/EBwoallneuron/"))

paths <- c('EB' = paste0(basedir, "Finalizing pod paper/LR interactions/Output_EBwoneuron/EBwoneuron_filtered_corrected_wounderscore.csv"))
data_EBwoneuron <- generate_report(lrpaths = paths, out_path = paste0(basedir, "Finalizing pod paper/LR interactions/CrossTalkeR/EBwoneuron/"))

paths <- c('EB' = paste0(basedir, "Finalizing pod paper/LR interactions/Output_EB/EB_filtered_corrected_wounderscore.csv"))
data_EBwoallneuron <- generate_report(lrpaths = paths, out_path = paste0(basedir, "Finalizing pod paper/LR interactions/CrossTalkeR/EB/"))

plot_cci(graph = data_EB@graphs$EB, colors = data_EB@colors, plt_name = "CCI EB", coords = data_EB@coords)
plot_cci(graph = data_EBwoneuron@graphs$EB, colors = data_EBwoneuron@colors, plt_name = "CCI EB", coords = data_EBwoneuron@coords)
plot_cci(graph = data_EBwoallneuron@graphs$EB, colors = data_EBwoallneuron@colors, plt_name = "CCI EB", coords = data_EBwoallneuron@coords)

plot_sankey(lrobj_tbl = data_EB@tables$EB, ligand_cluster = "Podocyte Cluster 3|Podocyte Cluster 2|Podocyte Cluster 1", plt_name = "EB")
plot_sankey(lrobj_tbl = data_EBwoneuron@tables$EB, ligand_cluster = "Podocyte Cluster 3|Podocyte Cluster 2|Podocyte Cluster 1", plt_name = "EB")
plot_sankey(lrobj_tbl = data_EBwoallneuron@tables$EB, ligand_cluster = "Podocyte Cluster 3|Podocyte Cluster 2|Podocyte Cluster 1", plt_name = "EB")


