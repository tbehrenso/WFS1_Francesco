library(dplyr)
library(Seurat)
library(patchwork)
library(hdf5r)
library(ggplot2)

# ---------------------------------------------------------------
# Mouse Retina -- Karademir et al 2022 
# ---------------------------------------------------------------

wolfh5 <- Read10X_h5(filename = "/Users/tbehr/Desktop/SanRaffaele/Projects/Wolframin_Niccolo/GSE183206_aggr_filtered_counts_matrix.h5")

wolf_seurat <- CreateSeuratObject(wolfh5, min.cells = 3, min.features = 200)

wolf_seurat$sample <- sapply(strsplit(colnames(wolf_seurat), "-"), function(x) tail(x, 1))

wolf_split <- SplitObject(wolf_seurat, split.by = "sample")

wolf_merged <- merge(wolf_split[[1]], y=c(wolf_split[[2]],wolf_split[[3]],wolf_split[[4]])) 

# Remove high levels of mitochondrial DNA
wolf_merged[["percent.mt"]] <- PercentageFeatureSet(wolf_merged, pattern = "^mt-")
wolf_merged[["percent.ribo"]] <- PercentageFeatureSet(wolf_merged, "^Rp[sl]")

wolf_merged <- subset(wolf_merged, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & nCount_RNA > 1000 & nCount_RNA < 20000)

# Analyze conditions separately with standard workflow
wolf_merged <- NormalizeData(wolf_merged)
wolf_merged <- FindVariableFeatures(wolf_merged)
wolf_merged <- ScaleData(wolf_merged, features = rownames(wolf_merged))



wolf_merged <- RunPCA(wolf_merged)


wolf_merged <- FindNeighbors(wolf_merged, reduction = "pca", dims = 1:50)
wolf_merged <- FindClusters(wolf_merged, resolution = 2)

wolf_merged <- RunUMAP(wolf_merged, dims= 1:50, reduction = 'pca')


DimPlot(wolf_merged, reduction = 'umap', group.by = c('seurat_clusters'), label = T)

DotPlot(wolf_merged, features = c('Vim','Glul','S100b','Aldh1l1','Sox9','Apoe','Slc1a3','Slc1a2','Slc16a1', 'Wfs1')) +   RotatedAxis() + ggtitle('Astrocytes')
#DotPlot(wolf_merged, features = c('Mbp','Olig2','Foxo4','Sox10','Cnp','Pdgfra','Cspg4','Cd9', 'Wfs1')) +   RotatedAxis() + ggtitle('Oligodendrocytes')
DotPlot(wolf_merged, features = c('Rbp1', 'Gfap','Glul','Rlbp1', 'Wfs1')) +   RotatedAxis() + ggtitle('Muller Glial')
DotPlot(wolf_merged, features = c('Rbpms','Pou4f1','Isl1','Isl2','Sncg','Rbfox3','Pax6','Map2','Tubb3','Wfs1')) +   RotatedAxis() + ggtitle('Retinal Ganglion Cells')

VlnPlot(wolf_merged, features = "Wfs1", group.by = "seurat_clusters")

FeaturePlot(wolf_merged, features='Wfs1', pt.size = 1, order=T)


# ---------------------------------------------------------------
# Human Retina -- Lukowski et al 2019 
# ---------------------------------------------------------------

ae_exp_proc_all <- read.csv('/Users/tbehr/Desktop/SanRaffaele/Projects/Wolframin_Niccolo/ae_exp_proc_all.tsv' ,sep='\t')

ae_seurat <- CreateSeuratObject(ae_exp_proc_all, min.cells = 3, min.features = 200)

ae_seurat$sample <- sapply(strsplit(colnames(ae_seurat), "\\."), function(x) tail(x, 1))

ae_split <- SplitObject(ae_seurat, split.by = "sample")

ae_merged <- merge(ae_split[[1]], y=c(ae_split[[2]],ae_split[[3]],ae_split[[4]],ae_split[[5]])) 

# Remove high levels of mitochondrial DNA
ae_merged[["percent.mt"]] <- PercentageFeatureSet(ae_merged, pattern = "^mt-")
ae_merged[["percent.ribo"]] <- PercentageFeatureSet(ae_merged, "^Rp[sl]")

ae_merged <- subset(ae_merged, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 10)

# Analyze conditions separately with standard workflow
ae_merged <- NormalizeData(ae_merged)
ae_merged <- FindVariableFeatures(ae_merged)
ae_merged <- ScaleData(ae_merged, features = rownames(ae_merged))

ae_merged <- RunPCA(ae_merged)


ae_merged <- FindNeighbors(ae_merged, reduction = "pca", dims = 1:50)
ae_merged <- FindClusters(ae_merged, resolution = 0.6)

ae_merged <- RunUMAP(ae_merged, dims= 1:20, reduction = 'pca')


DimPlot(ae_merged, reduction = 'umap', group.by = c('seurat_clusters'), label = T)

DotPlot(ae_merged, features = c('VIM','GLUL','S100B','ALDH1L1','SOX9','APOE','SLC1A3','SLC1A2','SLC16A1', 'WFS1')) +   RotatedAxis() + ggtitle('Astrocytes')
DotPlot(ae_merged, features = c('RBP1', 'GFAP','GLUL','RLBP1', 'WFS1')) +   RotatedAxis() + ggtitle('Muller Glial')
DotPlot(ae_merged, features = c('RBPMS','POU4F1','ISL1','ISL2','SNCG','RBFOX3','PAX6','MAP2','TUBB3','WFS1')) +   RotatedAxis() + ggtitle('Retinal Ganglion Cells')

VlnPlot(ae_merged, features = "WFS1", group.by = "seurat_clusters")

FeaturePlot(ae_merged, features='WFS1', pt.size=0.9, order=T)


FindMarkers(ae_merged, ident.1 = "5", features = "WFS1")


# ---------------------------------------------------------------
# Human Optic Nerve -- Yuan et al 2023 
# ---------------------------------------------------------------


yuan_csv <- read.csv('/Users/tbehr/Desktop/SanRaffaele/Projects/Wolframin_Niccolo/GSE185052_raw_UMI_counts_matrix.txt' ,sep='\t')

yuan_csv_AG <- select(yuan_csv, -1)
yuan_csv_AG <- select(yuan_csv, contains('AG'))
rownames(yuan_csv_AG) <- yuan_csv$gene.symbol

yuan_AG_samples <- sapply(strsplit(colnames(yuan_csv_AG), "_"), function(x) x[4])


yuan_seurat <- CreateSeuratObject(yuan_csv_AG, min.cells = 3, min.features = 200)

# Remove high levels of mitochondrial DNA
yuan_seurat[["percent.mt"]] <- PercentageFeatureSet(yuan_seurat, pattern = "^mt-")
yuan_seurat[["percent.ribo"]] <- PercentageFeatureSet(yuan_seurat, "^Rp[sl]")

yuan_seurat <- subset(yuan_seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 10)

# Analyze conditions separately with standard workflow
yuan_seurat <- NormalizeData(yuan_seurat)
yuan_seurat <- FindVariableFeatures(yuan_seurat)
yuan_seurat <- ScaleData(yuan_seurat, features = rownames(yuan_seurat))

yuan_seurat <- RunPCA(yuan_seurat)


yuan_seurat <- FindNeighbors(yuan_seurat, reduction = "pca", dims = 1:50)
yuan_seurat <- FindClusters(yuan_seurat, resolution = 1.5)

yuan_seurat <- RunUMAP(yuan_seurat, dims= 1:20, reduction = 'pca')


DimPlot(yuan_seurat, reduction = 'umap', group.by = c('seurat_clusters'), label = T)


DotPlot(yuan_seurat, features = c('VIM','GLUL','S100B','ALDH1L1','SOX9','APOE','SLC1A3','SLC1A2','SLC16A1', 'WFS1')) +   RotatedAxis() + ggtitle('Astrocytes')
DotPlot(yuan_seurat, features = c('RBP1', 'GFAP','GLUL','RLBP1', 'WFS1')) +   RotatedAxis() + ggtitle('Muller Glial')
DotPlot(yuan_seurat, features = c('RBPMS','POU4F1','ISL1','ISL2','SNCG','RBFOX3','PAX6','MAP2','TUBB3','WFS1')) +   RotatedAxis() + ggtitle('Retinal Ganglion Cells')

VlnPlot(yuan_seurat, features = "WFS1", group.by = "seurat_clusters")

FeaturePlot(yuan_seurat, features='WFS1', pt.size=0.9, order=T)


FindMarkers(yuan_seurat, ident.1 = "1", features = "WFS1")
















