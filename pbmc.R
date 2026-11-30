library(Seurat)
library(patchwork)
library(tidyverse)
library(ggplot2)
library(dplyr)

###__Loading Data__________________________________________________________________________________

pbmc.data <- Read10X(
  data.dir = "Grad School/portfolio/pbmc3k_filtered_gene_bc_matrices/filtered_gene_bc_matrices/hg19"
  )

pbmc <- CreateSeuratObject(
  counts = pbmc.data,
  project = "PBMC3K",
  min.cells = 3,
  min.features = 200
  )
# pbmc: seurat object; 13714 features across 2700 samples in 1 assay


###__QC metrics____________________________________________________________________________________

#nFeature_RNA: number of genes with nonzero counts
#nCount_RNA: total counts of rna across genes
#percent.mito: percent of reads that are mitochondrial

pbmc[["percent.mito"]] <- PercentageFeatureSet(
  pbmc,
  pattern = "^MT-"
  )

VlnPlot(
  pbmc,
  features = c(
    "nFeature_RNA",
    "nCount_RNA",
    "percent.mito"
  ),
  ncol = 3
  )

#most cells appear to have ~900 genes, 2500 RNA reads, and <5% mitochondrial RNA reads
#A few possible outliers are present with high mitochondrial reads. These cells may 
#have been damaged will be removed below.

summary(pbmc$percent.mito)          #median=2.031, 3rdQ=2.643, max 22.596


###__Filtering and Normalizing Data________________________________________________________________

sd.mito=sd(pbmc$percent.mito)       #standard deviation= 1.166708
mean.mito=mean(pbmc$percent.mito)   #mean=2.216642
mito.cutoff= mean.mito + 3*sd.mito  #cutoff=5.716766

pbmc.f1 <- subset(
  pbmc,
  subset =
    nFeature_RNA > 200 &        #remove cells with too few genes
    nFeature_RNA < 2000 &       #remove possible doublets
    percent.mito < mito.cutoff  #remove mitochondrial outliers due to possible cell damage
  )

VlnPlot(
  pbmc.f1,
  features = c(
    "nFeature_RNA",
    "nCount_RNA",
    "percent.mito"
  ),
  ncol = 3
  )

pbmc <- NormalizeData(pbmc.f1)


###__Finding Variable Genes_______________________________________________________________________

#variant stabilizing transformation
pbmc <- FindVariableFeatures(
  pbmc,
  selection.method = "vst",
  nfeatures = 2000
)

top10.variable.genes <- head(VariableFeatures(pbmc), 10)
  #"PPBP"   "LYZ"    "S100A9" "IGLL5"  "GNLY"   "FTL"    "PF4"    "FTH1"   "S100A8" "FCER1A"


###__Principal Component Analysis_________________________________________________________________

pbmc <- ScaleData(pbmc)
pbmc <- RunPCA(pbmc)


#PCA coordinates by cell
pca.coords <- Embeddings(pbmc, reduction = "pca")

#Basic plot to visualize 
pca.df <- as.data.frame(pca.coords)
ggplot(data=pca.df,aes(x=PC_1,y=PC_2))+
  geom_point(size = 0.5, alpha = 0.5)+ 
  ggtitle("PCA")


#PC1&2 top contributing genes
print(pbmc[["pca"]], dims = 1:2, nfeatures = 10)
  #PC_ 1 
    #Positive:  CST3, TYROBP, LST1, AIF1, FTL, FCN1, LYZ, FTH1, S100A9, TYMP 
    #Negative:  MALAT1, LTB, IL32, IL7R, CD2, B2M, ACAP1, STK17A, CTSW, GZMM 

    #genes with a positive association are common in Monocytes while those with a negative 
    #association are common of Lymphocytes.

  #PC_ 2 
    #Positive:  CD79A, MS4A1, TCL1A, HLA-DQA1, HLA-DQB1, HLA-DRA, LINC00926, CD79B, CD74, HLA-DRB1 
    #Negative:  NKG7, PRF1, CST7, GZMA, GZMB, FGFBP2, CTSW, GNLY, B2M, SPON2 

    #genes with a positive association are common in B-cells while those with a negative 
    #association are common of NK cells.

###__Using PCA to highlight Cell Types____________________________________________________________
FeaturePlot(
  pbmc,
  features = "MS4A1",
  reduction = "pca"
  )+
  labs(
    title = "MS4A1 Expression as a B-Cell Marker",
    x = "PC1",
    y = "PC2"
  )
  #Cells with a PC2 score of ~ 5-10 and a negative PC1 score tend to be enriched with MS4A1,
  #a B-cell marker.


FeaturePlot(
  pbmc,
  features = "CD3D",
  reduction = "pca"
  )+
  labs(
    title = "CD3D Expression as a T-Cell Marker",
    x = "PC1",
    y = "PC2"
  )

FeaturePlot(
  pbmc,
  features = "LYZ",
  reduction = "pca"
  )+
  labs(
    title = "LYZ Expression as a Monocyte Marker",
    x = "PC1",
    y = "PC2"
  )

FeaturePlot(
  pbmc,
  features = "NKG7",
  reduction = "pca"
  )+
  labs(
    title = "NKG7 Expression as an NK cell Marker",
    x = "PC1",
    y = "PC2"
  )

#Combined
FeaturePlot(
  pbmc,
  features = c("CD3D","MS4A1","NKG7","LYZ")
  )


###__Neighbors & Clustering_______________________________________________________________________
ElbowPlot(pbmc) #elbow around 8
nb = FindNeighbors(pbmc, dims = 1:8)

pbmc <- FindClusters(nb)

pbmc <- RunUMAP(
  pbmc,
  dims = 1:8
  )

DimPlot(
  pbmc,
  reduction = "umap",
  group.by = "seurat_clusters"
  )

###__Finding Markers/Identifying Clusters_________________________________________________________________

for (num in levels(markers$cluster)) {
  
  cat("\nCluster", num, "\n")
  
  top_genes <- markers %>%
    filter(cluster == num) %>%    #frequency
    filter(pct.1 > 0.25) %>%      #significance
    arrange(desc(avg_log2FC)) %>%
    select(gene, avg_log2FC, pct.1) %>%
    head(15) %>%
    print()

}


# Clusters  Cell_Type         Identifying_Genes
# 0         T-Cells           CD2, IL7R, CD3D
# 1         T-Cells           CCR7, LEF1, CD3D
# 2         B-Cell            CD79A, MS4A1
# 3         NK Cells          GZMK, NCR3, NKG7
# 4         T-Cells           CCR7, LEF1, CD3D
# 5         Monocytes         FCGR1A, CD14, LYZ, FPR1
# 6         Monocytes         S100A8, S100A9, S100A12, IL8, LYZ
# 7         Monocytes         FCGR3A, LYZ
# 8         NK Cells          GNLY, GZMB, FGFBP2
# 9         T-Cells           CD8B, CD3D
# 10        Dendridic Cells   FCER1A, CLEC10A, CD1C
# 11        Platlets          PPBP, GP9


new.cluster.ids <- c("T Cells", "T Cells", "B Cells", "NK Cells", "T Cells", "Monocytes",             
  "Monocytes", "Monocytes", "NK Cells", "T Cells", "Dendritic Cells", "Platelets")

names(new.cluster.ids) <- levels(pbmc)

pbmc <- RenameIdents(
  pbmc,
  new.cluster.ids
)

DimPlot(
  pbmc,
  reduction = "umap",
  label = TRUE,
  repel = TRUE
)
