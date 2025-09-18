# load packages 
library(Seurat) 
library(ggplot2) 
library(tidyr)
library(tidyverse) 
library(gridExtra) 
library(SoupX) 
library(devtools) 
library(DropletUtils) 
library(DoubletFinder) 
library(knitr)
library(remotes) 
library(BiocManager) 
library(STACAS) 
library(glmGamPoi) 
library(future)
library(scDblFinder)
library(openai)
library(GPTCelltype)
library(patchwork)
library(forcats) 
library(openxlsx)
library(writexl)
library(scales)
library(svglite)
library(viridis)
source("/data/Warner_Lab/Rachel/HUSI/sc/hUSI.R")

plan("multisession", workers = 16)
options(future.globals.maxSize = 4000 * 1024^2) 

# Saliva data
saliva <- data.frame(
  FlowType = c("WUSF", "WSSF"),
  Pre = c(0.0, 1.1685),
  Post = c(3.6084, 3.27675)
)

saliva_long <- pivot_longer(saliva, cols = c("Pre", "Post"), names_to = "Timepoint", values_to = "Value")

# Set factor levels for custom ordering
saliva_long$Timepoint <- factor(saliva_long$Timepoint, levels = c("Pre", "Post"))

# Visualize (fig 1C)
ggplot(saliva_long, aes(x = Timepoint, y = Value, group = FlowType, color = FlowType)) +
  geom_line(size = 1) +
  geom_point(size = 3) +
  
  # CTCAE threshold lines
  geom_hline(yintercept = 3, linetype = "dashed", color = "black") +
  geom_hline(yintercept = 1.5, linetype = "dashed", color = "black") +
  
  # Annotations under the lines
  annotate("text", x = 1.5, y = 2.9, label = "CTCAE Grade 2", vjust = 1.5, size = 4.5) +
  annotate("text", x = 1.5, y = 1.4, label = "CTCAE Grade 3", vjust = 1.5, size = 4.5) +
  
  scale_color_manual(values = c("steelblue", "darkorchid")) +
  scale_y_continuous(
    limits = c(-0.1, NA),
    expand = expansion(mult = c(0, 0.1)),
    breaks = scales::pretty_breaks(n = 5)
  ) +
  
  labs(
    x = NULL,
    y = "Flow (mL/15 min)",
    title = "Marked Increase in Saliva Flow After Treatment"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    axis.text.x = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 12),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    legend.title = element_blank(),
    legend.text = element_text(size = 12),
    legend.position = "top"
  )

# save plots
ggsave("saliva_flow_plot.tiff", dpi = 300, width = 8, height = 3, units = "in", device = "tiff")
ggsave("saliva_flow_plot.svg", dpi = 300, width = 8, height = 3, units = "in", device = "svg")

# load scRNAseq data
samples <-c("HV_3717","HV_3735","HV_3743","HV_MSG25","HV_MSG26","HV_MSG31", "ICI_3741", "ICI_37412")

# removal of ambient RNA with SoupX and doublet discrimination -----
for (element in samples) {
  ## Load table of droplets
  tod <- Read10X_h5(filename = paste0("/home/kulcharrj/ICI/raw/",element,"_raw.h5"))
  
  ## Load table of counts
  toc <- Read10X_h5(filename = paste0("/home/kulcharrj/ICI/filtered/",element,".h5"))
  
  sc = SoupChannel(tod, toc)
  srat = CreateSeuratObject(sc$toc)
  
  #remove data that not using
  rm(tod)
  rm(toc)
  gc()
  
  srat <- NormalizeData(srat)
  srat <- FindVariableFeatures(srat, nfeatures = 4000)
  
  
  s.genes <- cc.genes.updated.2019$s.genes
  g2m.genes <- cc.genes.updated.2019$g2m.genes
  srat <- CellCycleScoring(srat, s.features = s.genes, g2m.features = g2m.genes,
                           set.ident = TRUE)
  rm(s.genes)
  rm(g2m.genes)
  rm(firstup)
  gc()
  
  srat <- ScaleData(srat, vars.to.regress = c("S.Score", "G2M.Score"), verbose = TRUE)  ##Change accordingly if cell cycle estimation was not performed.
  srat <- RunPCA(srat, npcs = 50, verbose = TRUE)
  srat <- FindNeighbors(srat, reduction = "pca", dims = 1:50)
  srat <- FindClusters(srat, resolution = 1)
  sc <- setClusters(sc,srat@active.ident)
  sc <- autoEstCont(sc, soupQuantile = 0.9, forceAccept = TRUE)
  sample.deSouped <- adjustCounts(sc)
  sample <- CreateSeuratObject(sample.deSouped, project = "sample")
  rm(srat)
  rm(sc)
  rm(sample.deSouped)
  gc()
  
  
  # doublet id and removal
  set.seed(432)
  sample_sce <- as.SingleCellExperiment(sample)
  sample_sce <- scDblFinder(sample_sce)
  sample_Dbl <- as.Seurat(sample_sce, counts = "counts", data = NULL)
  Idents(sample_Dbl) <- "scDblFinder.class"
  sample_clean <- subset(sample_Dbl, idents = "singlet")
  saveRDS(sample_clean, file = paste0(element,"_ready.RDS"))
  rm(sample,sample_sce,sample_Dbl, sample_clean)
  gc()
}


# QC on each dataset ------
##Load all samples and add sample metadata

HV_3717 <- readRDS("/home/kulcharrj/ICI/HV_3717_ready.RDS")
View(HV_3717@meta.data)
HV_3717$sample <- rep("3717",length(HV_3717$orig.ident))
HV_3717$genotype <- rep("HV",length(HV_3717$orig.ident))
HV_3717[["percent.mt"]] <- PercentageFeatureSet(HV_3717, pattern = "^MT-")
HV_3717[["percent.rib"]] <- PercentageFeatureSet(HV_3717, pattern = "^RP[SL]")
VlnPlot(HV_3717, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rib"), ncol = 4)+
  scale_y_continuous(n.breaks = 15)
HV_3717 <- subset(HV_3717, subset = nFeature_RNA >= 200 & percent.mt <= 15 & percent.rib <= 30)

HV_3735 <- readRDS("/home/kulcharrj/ICI/HV_3735_ready.RDS")
HV_3735$sample <- rep("3735",length(HV_3735$orig.ident))
HV_3735$genotype <- rep("HV",length(HV_3735$orig.ident))
HV_3735[["percent.mt"]] <- PercentageFeatureSet(HV_3735, pattern = "^MT-")
HV_3735[["percent.rib"]] <- PercentageFeatureSet(HV_3735, pattern = "^RP[SL]")
VlnPlot(HV_3735, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rib"), ncol = 4)+
  scale_y_continuous(n.breaks = 20)
HV_3735 <- subset(HV_3735, subset = nFeature_RNA >= 200 & percent.mt <= 15 & percent.rib <= 30)

HV_3743 <- readRDS("/home/kulcharrj/ICI/HV_3743_ready.RDS")
HV_3743$sample <- rep("3743",length(HV_3743$orig.ident))
HV_3743$genotype <- rep("HV",length(HV_3743$orig.ident))
HV_3743[["percent.mt"]] <- PercentageFeatureSet(HV_3743, pattern = "^MT-")
HV_3743[["percent.rib"]] <- PercentageFeatureSet(HV_3743, pattern = "^RP[SL]")
VlnPlot(HV_3743, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rib"), ncol = 4)+
  scale_y_continuous(n.breaks = 20)
HV_3743 <- subset(HV_3743, subset = nFeature_RNA >= 200 & percent.mt <= 15 & percent.rib <= 30)

HV_MSG25 <- readRDS("/home/kulcharrj/ICI/HV_MSG25_ready.RDS")
HV_MSG25$sample <- rep("25",length(HV_MSG25))
HV_MSG25$genotype <- rep("HV",length(HV_MSG25$orig.ident))
HV_MSG25[["percent.mt"]] <- PercentageFeatureSet(HV_MSG25, pattern = "^MT-")
HV_MSG25[["percent.rib"]] <- PercentageFeatureSet(HV_MSG25, pattern = "^RP[SL]")
VlnPlot(HV_MSG25, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rib"), ncol = 4)+
  scale_y_continuous(n.breaks = 20)
HV_MSG25 <- subset(HV_MSG25, subset = nFeature_RNA >= 200 & percent.mt <= 15 & percent.rib <= 30)

HV_MSG26 <- readRDS("/home/kulcharrj/ICI/HV_MSG26_ready.RDS")
HV_MSG26$sample <- rep("26",length(HV_MSG26))
HV_MSG26$genotype <- rep("HV",length(HV_MSG26$orig.ident))
HV_MSG26[["percent.mt"]] <- PercentageFeatureSet(HV_MSG26, pattern = "^MT-")
HV_MSG26[["percent.rib"]] <- PercentageFeatureSet(HV_MSG26, pattern = "^RP[SL]")
VlnPlot(HV_MSG26, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rib"), ncol = 4)+
  scale_y_continuous(n.breaks = 20)
HV_MSG26 <- subset(HV_MSG26, subset = nFeature_RNA >= 200 & percent.mt <= 10 & percent.rib <= 30)

HV_MSG31 <- readRDS("/home/kulcharrj/ICI/HV_MSG31_ready.RDS")
HV_MSG31$sample <- rep("31",length(HV_MSG31))
HV_MSG31$genotype <- rep("HV",length(HV_MSG31$orig.ident))
HV_MSG31[["percent.mt"]] <- PercentageFeatureSet(HV_MSG31, pattern = "^MT-")
HV_MSG31[["percent.rib"]] <- PercentageFeatureSet(HV_MSG31, pattern = "^RP[SL]")
VlnPlot(HV_MSG31, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rib"), ncol = 4)+
  scale_y_continuous(n.breaks = 20)
HV_MSG31 <- subset(HV_MSG31, subset = nFeature_RNA >= 200 & percent.mt <= 10 & percent.rib <= 30)

ICI_3741 <- readRDS("/home/kulcharrj/ICI/ICI_3741_ready.RDS")
ICI_3741$sample <- rep("3741",length(ICI_3741))
ICI_3741$genotype <- rep("ICI",length(ICI_3741$orig.ident))
ICI_3741[["percent.mt"]] <- PercentageFeatureSet(ICI_3741, pattern = "^MT-")
ICI_3741[["percent.rib"]] <- PercentageFeatureSet(ICI_3741, pattern = "^RP[SL]")
VlnPlot(ICI_3741, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rib"), ncol = 4)+
  scale_y_continuous(n.breaks = 20)
ICI_3741 <- subset(ICI_3741, subset = nFeature_RNA >= 200 & percent.mt <= 15 & percent.rib <= 30)

ICI_37412 <- readRDS("/home/kulcharrj/ICI/ICI_37412_ready.RDS")
ICI_37412$sample <- rep("37412",length(ICI_37412))
ICI_37412$genotype <- rep("ICI",length(ICI_37412$orig.ident))
ICI_37412[["percent.mt"]] <- PercentageFeatureSet(ICI_37412, pattern = "^MT-")
ICI_37412[["percent.rib"]] <- PercentageFeatureSet(ICI_37412, pattern = "^RP[SL]")
VlnPlot(ICI_37412, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rib"), ncol = 4)+
  scale_y_continuous(n.breaks = 20)
ICI_37412 <- subset(ICI_37412, subset = nFeature_RNA >= 200 & percent.mt <= 10 & percent.rib <= 30)

# Merge filtered datasets ----- 
merged_seurat_filtered <- merge(HV_3717, y = c(HV_3735, HV_3743, HV_MSG25, HV_MSG26, HV_MSG31,
                                               ICI_3741, ICI_37412), 
                                add.cell.ids = c("HV_3717", "HV_3735", "HV_3743", "HV_MSG25", "HV_MSG26", "HV_MSG31",
                                                 "ICI_3741", "ICI_37412"), 
                                project = 'ICI')
# Normalize data ---------- 
merged_seurat_filtered <- NormalizeData(merged_seurat_filtered, normalization.method = "LogNormalize",  
                                        scale.factor = 10000) 

# Identify highly variable features -------------- 
merged_seurat_filtered <- FindVariableFeatures(object = merged_seurat_filtered,  
                                               selection.method = "vst", nfeatures = 2000) 

# Scaling ------------- 
all.genes <- rownames(merged_seurat_filtered) 
merged_seurat_filtered <- ScaleData(object = merged_seurat_filtered, features = all.genes) 

# PCA 
merged_seurat_filtered <- RunPCA(merged_seurat_filtered)

# determine dimensionality of the data
ElbowPlot(merged_seurat_filtered)
# PC 20 starts plateauing 

# Clustering ------------
merged_seurat_filtered <- FindNeighbors(object = merged_seurat_filtered, dims = 1:20)
merged_seurat_filtered_0.2 <- FindClusters(merged_seurat_filtered, resolution = 0.2)

# Integrate with STACAS
# Find integration anchors between datasets/batches 
nfeatures <- 1000 
ndim <- 20 

obj.list.STACAS_0.3 <- SplitObject(merged_seurat_filtered_0.3, split.by = "sample") 

stacas_anchors_0.3 <- FindAnchors.STACAS(obj.list.STACAS_0.3,  
                                         anchor.features = nfeatures, 
                                         dims = 1:ndim) 
# Guide tree for integration order 
st1_0.3 <- SampleTree.STACAS( 
  anchorset = stacas_anchors_0.3, 
  obj.names = names(obj.list.STACAS_0.3) 
) 

# Dataset integration  
object_integrated_STACAS_0.3 <- IntegrateData.STACAS(stacas_anchors_0.3, 
                                                     sample.tree = st1_0.3, 
                                                     dims=1:ndim) 

# Calculate low-dimensional embeddings and visualize integration results in UMAP 
object_integrated_STACAS_0.3 <- object_integrated_STACAS_0.3 %>% ScaleData() %>% 
  RunPCA(npcs=ndim) %>% RunUMAP(dims=1:ndim) 

# Annotate clusters
# Define your cluster annotations
cluster_annotations <- c(
  "0" = "Mucous Acinar Cells",
  "1" = "Seromucous Acinar Cells",
  "2" = "Fibroblasts",
  "3.0" = "CD4 T Cells",
  "3.1" = "CD8 T Cells",
  "3.2" = "CD8 T Cells",
  "3.3" = "Proliferating T Cells",
  "4" = "B Cells/Plasma Cells",
  "5" = "Seromucous Acinar Cells",
  "6" = "Endothelial Cells",
  "7.0" = "M1 Macrophages",
  "7.1" = "M1 Macrophages",
  "7.2" = "Monocytes",
  "7.3" = "M2 Macrophages",
  "7.4" = "Proliferating T Cells",
  "8" = "Seromucous Acinar Cells",
  "9" = "Renamed Manually to Acinar Cells",
  # 9.tip = Mucous Acinar cells 
  # 9.bottom = Seromucous Acinar cells
  "10" = "Pericytes",
  "11" = "Seromucous Acinar Cells",
  "12.0" = "Ductal Cells",
  "12.1" = "Ductal Cells",
  "12.2" = "Ductal Cells",
  "12.3" = "Ductal Cells",
  "13" = "Myoepithelial Cells"
)
# Extract the current cluster IDs from the Seurat object's metadata
final_annotation <- object_integrated_STACAS
current_cluster_ids <- Idents(final_annotation)

final_annotation@meta.data$Subclusters <- cluster_annotations[final_annotation@meta.data$Subclusters]
final_annotation@meta.data$Subclusters[rownames(final_annotation@meta.data) %in% selected.cells_4] <- 'Mucous Acinar Cells'
final_annotation@meta.data$Subclusters[rownames(final_annotation@meta.data) %in% selected.cells_5] <- 'Seromucous Acinar Cells'

# colors and legend order
desired_order <- c(
  "B Cells/Plasma Cells", "CD4+ T Cells", "CD8+ T Cells", "Proliferating Progenitor T Cells",
  "M1 Macrophages", "M2 Macrophages", "Monocytes", "Mucous Acinar Cells", "Seromucous Acinar Cells",
  "Ductal Cells", "Endothelial Cells", "Fibroblasts",
  "Myoepithelial Cells", "Pericytes"
)

final_annotation@meta.data$Subclusters <- factor(
  final_annotation@meta.data$Subclusters,
  levels = desired_order
)

distinct_colors <- c(
  "B Cells/Plasma Cells" = "#FFA500",     # Orange
  "CD4+ T Cells" = "#CC0000",              # Deep red
  "CD8+ T Cells" = "#FF0000",               # Bright red
  "Proliferating Progenitor T Cells" = "#FF6347",  # Tomato
  "M1 Macrophages" = "#FFFF00",             # Yellow 
  "M2 Macrophages" = "#FFD700",             #gold
  "Monocytes" = "#cdad00",                  # Darker yellow
  "Seromucous Acinar Cells" = "#436eee",  # Blue
  "Mucous Acinar Cells" = "#00f5ff",
  "Ductal Cells" = "#4CBB17",             # Green
  "Endothelial Cells" = "#cdc9c9",          # Light gray
  "Fibroblasts" = "#aa6e28",              # Brown
  "Myoepithelial Cells" = "#f032e6",      # Fuchsia
  "Pericytes" = "#FFC0CB"                 # Pink
)

# plot
DimPlot(
  final_annotation,
  group.by = "Subclusters",
  cols = distinct_colors
) + 
  theme(
    legend.position = "right",
    axis.title = element_text(size = 18),     
    axis.text = element_text(size = 16),      
    axis.ticks = element_line(size = 1.2),    
    plot.title = element_blank()              
  )
ggsave("sc_umap_boutros.tiff", height=12, width = 18, dpi = 300)
ggsave("sc_umap_boutros.svg", height=12, width = 18, dpi = 300)

# Visualize top DEGs
# top DEGs
Idents(final_annotation) <- final_annotation$Subclusters
all_markers_final_annotation <- FindAllMarkers(final_annotation, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

top_markers_per_cluster_3 <- all_markers_final_annotation %>%
  group_by(cluster) %>%
  top_n(n = 3, wt = avg_log2FC) 
write.csv(top_markers_per_cluster_3, file = "top_markers_per_cluster_3.csv", row.names = FALSE)

top_genes_sc <- unique(top_markers_per_cluster_3$gene)
DotPlot(final_annotation, features = top_genes_sc)+
  RotatedAxis()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),  
        axis.text.y = element_text(size = 10)) +  
  ggtitle("Top 3 Differentially Expressed Genes per Cluster") +
  xlab("Genes") +
  ylab("Cluster")+
  theme_minimal()+
  RotatedAxis() 

# make stacked bar plots
metadata_df <- as.data.frame(final_annotation@meta.data) %>%
  group_by(sample, genotype, Subclusters) %>%
  summarise(CellCount = n(), .groups = "drop")

unique(final_annotation$Subclusters)

metadata_df <- metadata_df %>%
  filter(sample %in% c("3741", "37412") | genotype == "HV") %>%
  mutate(genotype = case_when(
    sample == "3741" ~ "Pre-treatment",
    sample == "37412" ~ "Post-treatment",
    TRUE ~ as.character(genotype) 
  ))

metadata_df$genotype <- as.character(metadata_df$genotype)

# Calculate the total cells per genotype
total_cells_per_genotype <- metadata_df %>%
  group_by(genotype) %>%
  summarise(TotalCells = sum(CellCount), .groups = "drop")

# Join the total cells back to the original data and calculate percentages for each Subcluster within each genotype
metadata_df <- metadata_df %>%
  left_join(total_cells_per_genotype, by = "genotype") %>%
  mutate(Percentage = (CellCount / TotalCells) * 100)
metadata_df$sample <- as.character(metadata_df$sample)

# Aggregate CellCount by genotype and Subclusters
aggregated_data <- metadata_df %>%
  group_by(genotype, Subclusters) %>%
  summarise(SummedCellCount = sum(CellCount), .groups = "drop")

# Calculate TotalCells for each cohort
total_cells_per_genotype <- metadata_df %>%
  group_by(genotype) %>%
  summarise(TotalCells = unique(TotalCells), .groups = "drop")

# Join TotalCells with the aggregated data and calculate the percentage
final_data <- aggregated_data %>%
  left_join(total_cells_per_genotype, by = "genotype") %>%
  mutate(Percentage = (SummedCellCount / TotalCells) * 100)

# change order of coloring 
final_data$Subclusters <- factor(final_data$Subclusters, levels = c(
  "B Cells/Plasma Cells", "CD4+ T Cells", "CD8+ T Cells", "Proliferating Progenitor T Cells",
  "M1 Macrophages", "M2 Macrophages", "Monocytes", "Mucous Acinar Cells", "Seromucous Acinar Cells",
  "Ductal Cells", "Endothelial Cells", "Fibroblasts",
  "Myoepithelial Cells", "Pericytes"
))
final_data$genotype <- factor(final_data$genotype, levels = c("Pre-treatment", "Post-treatment", "HV"))

# make color list
distinct_colors_sc_barplot <- c("#FFA500",  # Orange
                                "#CC0000",  # Deep red
                                "#FF0000",  # Bright red
                                "#FF6347",  # Tomato
                                "#FFFF00",  # Yellow
                                "#FFD700",  # Gold
                                "#cdad00",  # Dark yellow
                                "#00f5ff",  # Cyan
                                "#436eee",  # Blue
                                "#4CBB17",  # Green
                                "#cdc9c9",  # Light gray
                                "#aa6e28",  # Brown
                                "#f032e6",  # Fuchsia
                                "#FFC0CB")  # Pink


# Create the plot
final_data <- final_data %>%
  mutate(genotype = factor(genotype, levels = c("HV", "Pre-treatment", "Post-treatment")))

final_data <- final_data %>%
  mutate(Subclusters = case_when(
    Subclusters == "Mucous-APC Cells" ~ "IE Mucous Acinar Cells",
    Subclusters == "Seromucous-APC Cells" ~ "IE Seromucous Acinar Cells",
    TRUE ~ Subclusters
  ))

ggplot(final_data, aes(x = genotype, y = Percentage, fill = Subclusters)) +
  geom_bar(stat = "identity", position = "fill", width = 0.6) +
  labs(x = "Study Cohort", y = "Percentage of Cells Corresponding to each Cell Type", fill = "Cell Type") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = distinct_colors_sc_barplot)

# Took top DEGs for each cohort for the Subclusters and ran through IPA. Saved outputs and analyzed data below:
# Identify conserved pathways
conserved_pathways <- Reduce(intersect, list(
  MM_compare$`Canonical Pathways`,
  Ductal_compare$`Canonical Pathways`,
  Tcell_compare$`Canonical Pathways`,
  MACs_compare$`Canonical Pathways`,
  acinar_combined$`Canonical Pathways`
))

# Filter and select the conserved pathways from each cell type
MM_filtered <- MM_compare %>% filter(`Canonical Pathways` %in% conserved_pathways) %>% select(`Canonical Pathways`, everything())
Ductal_filtered <- Ductal_compare %>% filter(`Canonical Pathways` %in% conserved_pathways) %>% select(`Canonical Pathways`, everything())
Tcell_filtered <- Tcell_compare %>% filter(`Canonical Pathways` %in% conserved_pathways) %>% select(`Canonical Pathways`, everything())
MACs_filtered <- MACs_compare %>% filter(`Canonical Pathways` %in% conserved_pathways) %>% select(`Canonical Pathways`, everything())
Acinar_filtered <- acinar_combined %>% filter(`Canonical Pathways` %in% conserved_pathways) %>% select(`Canonical Pathways`, everything())

# Combine all the filtered data frames into one
combined_data <- Reduce(function(x, y) left_join(x, y, by = "Canonical Pathways"),
                        list(MM_filtered, Ductal_filtered, Tcell_filtered, MACs_filtered, Acinar_filtered))

# Pivot the data to a long format for heatmap plotting
combined_data_long <- pivot_longer(
  combined_data, 
  cols = -`Canonical Pathways`, 
  names_to = "Comparison", 
  values_to = "z-score"
)

# Set ordered levels for Comparison
comparison_levels_ordered <- c(
  "Tcells_HV_ICIpre", "Tcells_HV_ICIpost", "Tcells_ICIpre_ICIpost",
  "Mac/Mono_HV_ICIpre", "Mac/Mono_HV_ICIpost", "Mac/Mono_ICIpre_ICIpost",
  "Acinar_HV_ICIpre", "Acinar_HV_ICIpost", "Acinar_ICIpre_ICIpost",
  "Mucous_HV_ICIpre", "Mucous_HV_ICIpost", "Mucous_ICIpre_ICIpost",
  "Ductal_HV_ICIpre", "Ductal_HV_ICIpost", "Ductal_ICIpre_ICIpost"
)

# Set the factor levels for Comparison
combined_data_long$Comparison <- factor(combined_data_long$Comparison, levels = comparison_levels_ordered)

# Plot the heatmap
ggplot(combined_data_long, aes(x = Comparison, y = reorder(`Canonical Pathways`, `z-score`), fill = `z-score`)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2d6920", high = "#94175a", mid = "white", midpoint = 0) +
  labs(x = 'Comparison', y = 'Canonical Pathways', title = 'Conserved Canonical Pathways Z-Score Heatmap') +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
    axis.text.y = element_text(angle = 0, hjust = 1)
  )

# Invert z-scores for specific comparisons
combined_data_long <- combined_data_long %>%
  mutate(`z-score` = if_else(grepl("HV_ICIpre|HV_ICIpost", Comparison), `z-score` * -1, `z-score`))

# Remove pathways with too many zeros
pathway_zero_counts <- combined_data_long %>%
  group_by(`Canonical Pathways`) %>%
  summarise(ZeroCount = sum(`z-score` == 0, na.rm = TRUE))

pathways_to_keep <- pathway_zero_counts %>%
  filter(ZeroCount < 5) %>%
  pull(`Canonical Pathways`)

filtered_data_long <- combined_data_long %>%
  filter(`Canonical Pathways` %in% pathways_to_keep)

# Keep only selected comparisons
selected_comparisons <- c(
  "Tcells_HV_ICIpre", "Tcells_ICIpre_ICIpost",
  "Mac/Mono_HV_ICIpre", "Mac/Mono_ICIpre_ICIpost",
  "Acinar_HV_ICIpre", "Acinar_ICIpre_ICIpost",
  "Ductal_HV_ICIpre", "Ductal_ICIpre_ICIpost"
)

filtered_data_long_subset <- filtered_data_long %>%
  filter(Comparison %in% selected_comparisons)

# Plot the filtered heatmap
ggplot(filtered_data_long_subset, aes(x = Comparison, y = reorder(`Canonical Pathways`, `z-score`), fill = `z-score`)) +
  geom_tile(color = "black") +
  scale_fill_gradient2(low = "#2d6920", high = "#94175a", mid = "white", midpoint = 0) +
  labs(x = 'Comparison', y = 'Canonical Pathways', title = 'Canonical Pathways Z-Score Heatmap (Selected Comparisons Only)') +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.text.y = element_text(angle = 0, hjust = 1)
  )

# hUSI score
# run cal_hUSI
exp_all <- GetAssayData(final_annotation, assay = "RNA", slot = "counts")
hUSI_values = cal_hUSI(exp_all)
summary(hUSI_values)
final_annotation$hUSI <- hUSI_values
summary(final_annotation$hUSI)

# Create genotype.2 column from sample IDs
final_annotation <- final_annotation@meta.data %>%
  mutate(
    genotype.2 = case_when(
      sample == "3741" ~ "ICI-pre",
      sample == "37412" ~ "ICI-post",
      TRUE ~ "HV"
    ),
    genotype.2 = factor(genotype.2, levels = c("HV", "ICI-pre", "ICI-post"))
  )

final_annotation$Subclusters.clean <- ifelse(
  final_annotation$Subclusters %in% c(
    "Seromucous Acinar Cells",
    "Ductal Cells",
    "Myoepithelial Cells",
    "Mucous Acinar Cells",
  ),
  "Epithelial Cells",
  final_annotation$Subclusters
)

# Subset just epithelial cells
# --- Subset to only Epithelial Cells ---
epi <- final_annotation %>%
  filter(Subclusters %in% c("Acinar Cells",
                            "Ductal Cells",
                            "Myoepithelial Cells",
                            "Mucous-APC Cells",
                            "Seromucous-APC Cells"))

# --- Compute medians per group ---
medians <- epi %>%
  group_by(genotype.2) %>%
  summarize(median_hUSI = median(hUSI, na.rm = TRUE))

# --- Boxplot with medians ---
p <- ggplot(epi, aes(x = genotype.2, y = hUSI, fill = genotype.2)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.6) +
  scale_fill_manual(values = c("HV" = "lightgreen",
                               "ICI-pre" = "hotpink",
                               "ICI-post" = "lightblue")) +
  geom_text(data = medians,
            aes(x = genotype.2, y = median_hUSI, label = round(median_hUSI, 2)),
            color = "black", vjust = -0.5, fontface = "bold") +
  labs(x = "Study Cohort", y = "hUSI Score (Epithelial Cells)") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    axis.title.x = element_text(size = 14),
    axis.title.y = element_text(size = 14)
  )

# Add stats (Wilcoxon tests)
p + stat_compare_means(comparisons = list(c("HV", "ICI-pre"),
                                          c("HV", "ICI-post"),
                                          c("ICI-pre", "ICI-post")),
                       method = "wilcox.test")
# Save plot
ggsave("hUSI_boxplot_epithelial.svg", p, width = 6, height = 5, dpi = 300)

# Cellchat L-R
# Subset for genotype HV
final_annotation_HV <- subset(final_annotation, subset = genotype.2 == "HV")
# Convert to CellChat object
cellchat_HV <- createCellChat(object = final_annotation_HV, group.by = "Subclusters")
cellchat_HV@DB <- CellChatDB.human

# Subset for genotype ICI-pre
final_annotation_ICI_pre <- subset(final_annotation, subset = genotype.2 == "ICI-pre")
# Convert to CellChat object
cellchat_ICI_pre <- createCellChat(object = final_annotation_ICI_pre, group.by = "Subclusters")
cellchat_ICI_pre@DB <- CellChatDB.human

# Subset for genotype ICI-post
final_annotation_ICI_post <- subset(final_annotation, subset = genotype.2 == "ICI-post")
# Convert to CellChat object
cellchat_ICI_post <- createCellChat(object = final_annotation_ICI_post, group.by = "Subclusters")
cellchat_ICI_post@DB <- CellChatDB.human

# HV
cellchat_HV <- subsetData(cellchat_HV)
cellchat_HV <- identifyOverExpressedGenes(cellchat_HV)
cellchat_HV <- identifyOverExpressedInteractions(cellchat_HV)
cellchat_HV <- computeCommunProb(cellchat_HV)
cellchat_HV <- filterCommunication(cellchat_HV, min.cells = 10)
cellchat_HV <- computeCommunProbPathway(cellchat_HV)
cellchat_HV <- aggregateNet(cellchat_HV)
ctrlgroupSize_HV <- as.numeric(table(cellchat_HV@idents))
cellchatctrl_HV <- cellchat_HV

# ICI_post
cellchat_ICI_post <- subsetData(cellchat_ICI_post)
cellchat_ICI_post <- identifyOverExpressedGenes(cellchat_ICI_post)
cellchat_ICI_post <- identifyOverExpressedInteractions(cellchat_ICI_post)
cellchat_ICI_post <- computeCommunProb(cellchat_ICI_post)
cellchat_ICI_post <- filterCommunication(cellchat_ICI_post, min.cells = 10)
cellchat_ICI_post <- computeCommunProbPathway(cellchat_ICI_post)
cellchat_ICI_post <- aggregateNet(cellchat_ICI_post)
ctrlgroupSize_ICI_post <- as.numeric(table(cellchat_ICI_post@idents))
cellchatctrl_ICI_post <- cellchat_ICI_post

# ICI_pre
cellchat_ICI_pre <- subsetData(cellchat_ICI_pre)
cellchat_ICI_pre <- identifyOverExpressedGenes(cellchat_ICI_pre)
cellchat_ICI_pre <- identifyOverExpressedInteractions(cellchat_ICI_pre)
cellchat_ICI_pre <- computeCommunProb(cellchat_ICI_pre)
cellchat_ICI_pre <- filterCommunication(cellchat_ICI_pre, min.cells = 10)
cellchat_ICI_pre <- computeCommunProbPathway(cellchat_ICI_pre)
cellchat_ICI_pre <- aggregateNet(cellchat_ICI_pre)
ctrlgroupSize_ICI_pre <- as.numeric(table(cellchat_ICI_pre@idents))
cellchatctrl_ICI_pre <- cellchat_ICI_pre

# visualize
distinct_colors_sc <- c(
  "#FFA500", 
  "#FF0000",
  "#CC0000", 
  "#4CBB17",
  "snow3",
  "#aa6e28",
  "#FFEA00", 
  "#FFD700", 
  "#cdad00",
  "#00f5ff",
  "#f032e6", 
  "#FFC0CB", 
  "#FF6347",
  "#436eee"
)
netVisual_aggregate(cellchat_HV, signaling = "MHC-I", color.use = distinct_colors_sc, point.size = 3, vertex.label.cex = 0.0001)
netVisual_aggregate(cellchat_ICI_pre, signaling = "MHC-I", color.use = distinct_colors_sc, point.size = 3, vertex.label.cex = 0.0001)
netVisual_aggregate(cellchat_ICI_post, signaling = "MHC-I", color.use = distinct_colors_sc, point.size = 3, vertex.label.cex = 0.0001)

netVisual_aggregate(cellchat_HV, signaling = "NOTCH", color.use = distinct_colors_sc, point.size = 3, vertex.label.cex = 0.0001)
netVisual_aggregate(cellchat_ICI_pre, signaling = "NOTCH", color.use = distinct_colors_sc, point.size = 3, vertex.label.cex = 0.0001)
netVisual_aggregate(cellchat_ICI_post, signaling = "NOTCH", color.use = distinct_colors_sc, point.size = 3, vertex.label.cex = 0.0001)

# Load Xenium
path_35931 <- "/home/kulcharrj/ICI/Xenium.integration/output-XETG00058__0003593__Region_1__20230413__153948"
ICI_35931 <- LoadXenium(path_35931, fov = "fov")

path_35932 <- "/home/kulcharrj/ICI/Xenium.integration/output-XETG00058__0003593__Region_2__20230413__153948"
HV_35932 <- LoadXenium(path_35932, fov = "fov")

path_33741 <- "/home/kulcharrj/ICI/Xenium.integration/output-XETG00058__0003374__Region_1__20230413__153948"
ICI_33741 <- LoadXenium(path_33741, fov = "fov")

path_33742 <- "/home/kulcharrj/ICI/Xenium.integration/output-XETG00058__0003374__Region_2__20230413__153948"
HV_33742 <- LoadXenium(path_33742, fov = "fov")

# add cell_id column 
metadata_replaceici35 <- ICI_35931@meta.data
metadata_replaceici35 <- metadata_replaceici35 %>% 
  mutate(cell_id = row_number())
ICI_35931@meta.data <- metadata_replaceici35

metadata_replacehv35 <- HV_35932@meta.data
metadata_replacehv35 <- metadata_replacehv35 %>% 
  mutate(cell_id = row_number())

metadata_replaceici37 <- ICI_33741@meta.data
metadata_replaceici37 <- metadata_replaceici37 %>% 
  mutate(cell_id = row_number())

metadata_replacehv37 <- HV_33742@meta.data
metadata_replacehv37 <- metadata_replacehv37 %>% 
  mutate(cell_id = row_number())

# remove cells with less than 20 counts /10 genes
ICI_35931 <- subset(ICI_35931, subset = nFeature_Xenium >= 10)
ICI_35931 <- subset(ICI_35931, subset = nCount_Xenium >= 20)
HV_35932 <- subset(HV_35932, subset = nCount_Xenium >= 20)
HV_35932 <- subset(HV_35932, subset = nFeature_Xenium >=10)
ICI_33741 <- subset(ICI_33741, subset = nCount_Xenium >= 20)
ICI_33741 <- subset(ICI_33741, subset = nFeature_Xenium >= 10)
HV_33742 <- subset(HV_33742, subset = nCount_Xenium >= 20)
HV_33742 <- subset(HV_33742, subset = nFeature_Xenium >= 10)

# Transfer annotations from scRNA seq to Xenium -----
Xenium.query <- NormalizeData(merged_Xenium_filtered)

# Get gene lists from both Seurat objects
genes_final_annotation <- rownames(final_annotation[["RNA"]])
genes_Xenium_query <- rownames(Xenium.query[["Xenium"]])

# Check for the presence of specific genes in both datasets
specific_genes <- c("MUC7", "MUC5B", "ACTA2", "CD4", "CD8A", "AQP3")
common_genes_final <- specific_genes %in% genes_final_annotation
common_genes_Xenium <- specific_genes %in% genes_Xenium_query

# Combine the results
common_genes <- data.frame(
  Gene = specific_genes,
  In_final_annotation = common_genes_final,
  In_Xenium_query = common_genes_Xenium
)

# finding conserved features from sc and Xenium 
common_features <- intersect(rownames(final_annotation[["RNA"]]), rownames(Xenium.query[["Xenium"]]))
common_features
number_of_common_features <- length(common_features)
number_of_common_features

# Find transfer anchors using the common features
print(length(final_annotation[["pca"]]@cell.embeddings[1,]))

Xenium.anchors <- FindTransferAnchors(
  reference = final_annotation,
  query = Xenium.query,
  features = common_features,
  dims = 1:20,
  reference.reduction = "pca"
)

# Transfer annotations from scRNA-seq to Xenium dataset
predictions <- TransferData(anchorset = Xenium.anchors, refdata = final_annotation$Subclusters, dims = 1:20)
# Add transferred annotations to the Xenium dataset
Xenium.query <- AddMetaData(Xenium.query, metadata = predictions)
View(Xenium.query@meta.data)

# Repeat for individual datasets -----
# ICI_3593 (POST)
Xenium.query_35931 <- NormalizeData(ICI_35931)

Xenium.anchors_35931 <- FindTransferAnchors(
  reference = final_annotation,
  query = Xenium.query_35931,
  features = common_features,
  dims = 1:20,
  reference.reduction = "pca"
)

# Transfer annotations from scRNA-seq to Xenium dataset
predictions_35931 <- TransferData(anchorset = Xenium.anchors_35931, refdata = final_annotation$Subclusters, dims = 1:20)
# Add transferred annotations to the Xenium dataset
Xenium.query_35931 <- AddMetaData(Xenium.query_35931, metadata = predictions_35931)

# HV_35932
Xenium.query_35932 <- NormalizeData(HV_35932)
View(Xenium.query_35932@meta.data)

Xenium.anchors_35932 <- FindTransferAnchors(
  reference = final_annotation,
  query = Xenium.query_35932,
  features = common_features,
  dims = 1:20,
  reference.reduction = "pca"
)

# Transfer annotations from scRNA-seq to Xenium dataset
predictions_35932 <- TransferData(anchorset = Xenium.anchors_35932, refdata = final_annotation$Subclusters, dims = 1:20)
# Add transferred annotations to the Xenium dataset
Xenium.query_35932 <- AddMetaData(Xenium.query_35932, metadata = predictions_35932)

# ICI_33741 (PRE)
Xenium.query_33741 <- NormalizeData(ICI_33741)
View(Xenium.query_33741@meta.data)

Xenium.anchors_33741 <- FindTransferAnchors(
  reference = final_annotation,
  query = Xenium.query_33741,
  features = common_features,
  dims = 1:20,
  reference.reduction = "pca"
)

# Transfer annotations from scRNA-seq to Xenium dataset
predictions_33741 <- TransferData(anchorset = Xenium.anchors_33741, refdata = final_annotation$Subclusters, dims = 1:20)
# Add transferred annotations to the Xenium dataset
Xenium.query_33741 <- AddMetaData(Xenium.query_33741, metadata = predictions_33741)

# HV_33742
Xenium.query_33742 <- NormalizeData(HV_33742)

Xenium.anchors_33742 <- FindTransferAnchors(
  reference = final_annotation,
  query = Xenium.query_33742,
  features = common_features,
  dims = 1:20,
  reference.reduction = "pca"
)

# Transfer annotations from scRNA-seq to Xenium dataset
predictions_33742 <- TransferData(anchorset = Xenium.anchors_33742, refdata = final_annotation$Subclusters, dims = 1:20)
# Add transferred annotations to the Xenium dataset
Xenium.query_33742 <- AddMetaData(Xenium.query_33742, metadata = predictions_33742)

# Find Variable, Scale, PCA, and UMAP with merged Xenium dataset----
Xenium <- readRDS("/home/kulcharrj/ICI/Xenium.integration/Xenium.RDS")
unique(Xenium$predicted.id)
Xenium <- Xenium.query
Xenium <- FindVariableFeatures(Xenium)
# Identify the 10 most highly variable genes 
top10 <- head(VariableFeatures(Xenium), 10) 
top10 
Xenium <- ScaleData(Xenium)
Xenium <- RunPCA(Xenium, features = VariableFeatures(object = Xenium))
ElbowPlot(Xenium) # understanding dimensions
Xenium <- RunUMAP(Xenium, dims = 1:20)

# Visualize Xenium UMAPs-----
Xenium_UMAP_graph <- DimPlot(Xenium, reduction = "umap", group.by = "Subclusters", raster = FALSE, cols = distinct_colors) +
  ggtitle("Cluster by Cell Type")
