library(Seurat)
library(Signac)
library(EnsDb.Hsapiens.v86)
library(dplyr)
library(ggplot2)
library(Rcpp)
library(SeuratObject)
library(Seurat)
library(Matrix)
library(dplyr)
library(cowplot)
library(ggplot2)
library(RcppCNPy)
library(Matrix)
library(Rcpp)
library(SeuratObject)
library(Seurat)
library(Matrix)
library(dplyr)
library(cowplot)
library(ggplot2)
library(harmony)
library(zellkonverter)
library(RcppCNPy)

library("BSgenome.Hsapiens.UCSC.hg38")
options(future.globals.maxSize = 1e11)
#loads ReadCB-h5 script
#setwd("/Volumes/weirauchlab/project/JDM/JDM-Rproj")
ReadCB_h5 <- function(filename, use.names = TRUE, unique.features = TRUE) {
  if (!requireNamespace('hdf5r', quietly = TRUE)) {
    stop("Please install hdf5r to read HDF5 files")
  }
  if (!file.exists(filename)) {
    stop("File not found")
  }
  infile <- hdf5r::H5File$new(filename = filename, mode = 'r')
  genomes <- names(x = infile)
  output <- obj()
  if (hdf5r::existsGroup(infile, 'matrix')) {
    # cellranger version 3
    message('CellRanger version 3+ format H5')
    if (use.names) {
      feature_slot <- 'features/name'
    } else {
      feature_slot <- 'features/id'
    }
  } else {
    message('CellRanger version 2 format H5')
    if (use.names) {
      feature_slot <- 'gene_names'
    } else {
      feature_slot <- 'genes'
    }
  }
  for (genome in genomes) {
    counts <- infile[[paste0(genome, '/data')]]
    indices <- infile[[paste0(genome, '/indices')]]
    indptr <- infile[[paste0(genome, '/indptr')]]
    shp <- infile[[paste0(genome, '/shape')]]
    features <- infile[[paste0(genome, '/', feature_slot)]][]
    barcodes <- infile[[paste0(genome, '/barcodes')]]
    sparse.mat <- sparseMatrix(
      i = indices[] + 1,
      p = indptr[],
      x = as.numeric(x = counts[]),
      dims = shp[],
      giveCsparse = FALSE
    )
    if (unique.features) {
      features <- make.unique(names = features)
    }
    rownames(x = sparse.mat) <- features
    colnames(x = sparse.mat) <- barcodes[]
    sparse.mat <- as(object = sparse.mat, Class = 'dgCMatrix')
    # Split v3 multimodal
    if (infile$exists(name = paste0(genome, '/features'))) {
      types <- infile[[paste0(genome, '/features/feature_type')]][]
      types.unique <- unique(x = types)
      if (length(x = types.unique) > 1) {
        message("Genome ", genome, " has multiple modalities, returning a list of matrices for this genome")
        sparse.mat <- sapply(
          X = types.unique,
          FUN = function(x) {
            return(sparse.mat[which(x = types == x), ])
          },
          simplify = FALSE,
          USE.NAMES = TRUE
        )
      }
    }
    output[[genome]] <- sparse.mat
  }
  infile$close_all()
  if (length(x = output) == 1) {
    return(output[[genome]])
  } else{
    return(output)
  }
}


library(rhdf5)
library(Seurat)



library(Seurat)




filter_mouse_cells_gex <- function(seurat_obj) {
  summed_counts <- sum_counts_by_genome(seurat_obj)
  
  # Identify mouse-dominant cells (>=90% mouse reads and <=70% human reads)
  mouse_dominant_cells <- summed_counts$Cell[
    (summed_counts$Mouse_Sum / (summed_counts$Mouse_Sum + summed_counts$Human_Sum)) >= 0.9 &
      (summed_counts$Human_Sum / (summed_counts$Mouse_Sum + summed_counts$Human_Sum)) <= 0.7
  ]
  
  # Remove mouse-dominant cells from raw counts matrix
  raw_counts <- GetAssayData(seurat_obj, assay = "RNA", slot = "counts")
  raw_counts <- raw_counts[, !colnames(raw_counts) %in% mouse_dominant_cells, drop = FALSE]
  
  # Remove mouse genes from raw counts matrix
  mouse_genes <- grep("^GRCm39-", rownames(raw_counts), value = TRUE)
  raw_counts <- raw_counts[!rownames(raw_counts) %in% mouse_genes, , drop = FALSE]
  
  # Remove GRCh38 tag from human gene names in raw counts matrix
  rownames(raw_counts) <- sub("^GRCh38-", "", rownames(raw_counts))
  
  return(raw_counts)
}




counts <-  Read_CellBender_h5_Mat("/Volumes/weirauchlab/team/swoh2j/JDM-Multiome/cellbender-outs/cm1gex_FPR_0.01.h5")
cm1gex <- CreateSeuratObject(counts, min.features = 200)
counts <- Read_CellBender_h5_Mat("/Volumes/weirauchlab/team/swoh2j/JDM-Multiome/cellbender-outs/cm2gex_FPR_0.01.h5")
cm2gex <- CreateSeuratObject(counts, min.features = 200)
counts <- Read_CellBender_h5_Mat("/Volumes/weirauchlab/team/swoh2j/JDM-Multiome/cellbender-outs/jdm1gextry3_FPR_0.01.h5")
jdm1gex<- CreateSeuratObject(counts, min.features = 200)
counts <- Read_CellBender_h5_Mat("/Volumes/weirauchlab/team/swoh2j/JDM-Multiome/cellbender-outs/jdm2gex_FPR_0.01.h5")
jdm2gex <- CreateSeuratObject(counts, min.features = 200)
counts <- Read_CellBender_h5_Mat("/Volumes/weirauchlab/team/swoh2j/JDM-Multiome/cellbender-outs/jdm3gex_FPR_0.01.h5")
jdm3gex <- CreateSeuratObject(counts, min.features = 200)
counts <- Read_CellBender_h5_Mat("/Volumes/weirauchlab/team/swoh2j/JDM-Multiome/cellbender-outs/jdm456cm34sample1_FPR_0.01.h5")
jdm456s1gex<- CreateSeuratObject(counts, min.features = 200)
counts <- Read_CellBender_h5_Mat("/Volumes/weirauchlab/team/swoh2j/JDM-Multiome/cellbender-outs/jdm456cm34sample2_FPR_0.01.h5")
jdm456s2gex <- CreateSeuratObject(counts, min.features = 200)



dir.create("/Volumes/weirauchlab/team/swoh2j/JDM-Multiome/dataset-qc")
obj <- c(cm1gex, cm2gex, jdm1gex, jdm2gex, jdm3gex, jdm456s1gex, jdm456s2gex)
for (i in 1:length(obj)) {
  obj[[i]] <- NormalizeData(obj[[i]])
  obj[[i]] <- filter_mouse_cells_gex(obj[[i]])
  obj[[i]] <- CreateSeuratObject(obj[[i]], min.features = 200)
}



names <- c("cm1", "cm2", "jdm1", "jdm2", "jdm3", "jdm456s1", "jdm456s2")
for (i in 1:length(obj)) {
  z <- quantile(obj[[i]]@meta.data[["nFeature_RNA"]], probs = c(0.05, 0.1, 0.15, 0.9, 0.98))
  y <- quantile(obj[[i]]@meta.data[["nCount_RNA"]], probs = c(0.05, 0.1, 0.15, 0.9, 0.98))  
  ##Label percentage of RNA reads associated with mitochdndrial genes per nucleus
  obj[[i]] <- PercentageFeatureSet(obj[[i]], pattern = "^MT-", col.name = "percent.mt")
  ##subsetting to just be cells within 10-90% range
  m <- quantile(obj[[i]]@meta.data[["percent.mt"]], probs = c(0.05, 0.1, 0.15, 0.9, 0.98))  
  print(names[i])
  print("Mito-reads")
  print(m)
  print("nFeature RNA")
  print(z)
  print("nCount RNA")
  print(y)
  ##Subset out top 90%
  obj[[i]] <- subset(obj[[i]], subset = nFeature_RNA < z[5])
  obj[[i]] <- subset(obj[[i]], subset = percent.mt < 5)
  ##Create Single cell experiment to write H5AD file
}

mean(obj[[1]]$nCount_RNA)

# Load required library
library(ggplot2)

# Create data
reads <- c(2864.94, 813.897, 4655.495, 10589.55, 1029.539)
samples <- c("CM1", "CM2", "JDM1", "JDM2", "JDM3")
disease <- c("CM", "CM", "JDM", "JDM", "JDM")

# Combine into a data frame
data <- data.frame(Sample = samples, Reads = reads, Disease = disease)

# Plot
ggplot(data, aes(x = Sample, y = Reads, fill = Disease)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("CM" = "red", "JDM" = "blue")) +
  labs(title = "Mean number of reads per cell",
       x = "Sample",
       y = "Mean Reads",
       fill = "Disease") +
  theme_minimal()



# Create data
reads <- c(1501.137, 497.4945, 2113.861, 2568.871, 612.5661)
samples <- c("CM1", "CM2", "JDM1", "JDM2", "JDM3")
disease <- c("CM", "CM", "JDM", "JDM", "JDM")

# Combine into a data frame
data <- data.frame(Sample = samples, Reads = reads, Disease = disease)

# Plot
ggplot(data, aes(x = Sample, y = Reads, fill = Disease)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("CM" = "red", "JDM" = "blue")) +
  labs(title = "Mean number of detected genes per cell",
       x = "Sample",
       y = "Mean Reads",
       fill = "Disease") +
  theme_minimal()
ggsave("mean-features-per-cell-per-sample.jpeg", width = 10, height = 10, dpi = 1000)





list_sce <- obj

for (i in 1:length(list_sce)) {
 DefaultAssay(list_sce[[i]]) <- "RNA"
list_sce[[i]] <- as.SingleCellExperiment(list_sce[[i]])
}
writeH5AD(list_sce[[1]], file = "cm1.h5ad", version = "0.7.6")
writeH5AD(list_sce[[2]], file = "cm2.h5ad", version = "0.7.6")
writeH5AD(list_sce[[3]], file = "jdm1.h5ad", version = "0.7.6")
writeH5AD(list_sce[[4]], file = "jdm2.h5ad", version = "0.7.6")
writeH5AD(list_sce[[5]], file = "jdm3.h5ad", version = "0.7.6")
writeH5AD(list_sce[[6]], file = "jdm456cm34s1.h5ad", version = "0.7.6")
writeH5AD(list_sce[[7]], file = "jdm456cm34s2.h5ad", version = "0.7.6")

##Stop here, load in newest version of R.




obj[[1]]$orig.ident <- "CM1"
obj[[2]]$orig.ident <- "CM2"
obj[[3]]$orig.ident <- "JDM1"
obj[[4]]$orig.ident <- "JDM2"
obj[[5]]$orig.ident <- "JDM3"
obj[[6]]$orig.ident <- "JDM456S1"
obj[[7]]$orig.ident <- "JDM456S2"

obj[[1]]$SEX <- "F"
obj[[2]]$SEX <- "F"
obj[[3]]$SEX <- "F"
obj[[4]]$SEX <- "F"
obj[[5]]$SEX <- "F"
obj[[6]]$SEX <- "MIX"
obj[[7]]$SEX <- "MIX"






fmat <- npyLoad("/Volumes/Millay-Sequencing/cluster-jobs/JDM/solo-output/cm1/preds.npy")
character_fmat <- as.character(fmat)
character_fmat <- replace(character_fmat, character_fmat == "0", "Singlet")
character_fmat <- replace(character_fmat, character_fmat == "4.94065645841247e-324", "Doublet")
obj[[1]]$doublet <- character_fmat 



fmat <- npyLoad("/Volumes/Millay-Sequencing/cluster-jobs/JDM/solo-output/cm2/preds.npy")
character_fmat <- as.character(fmat)
character_fmat <- replace(character_fmat, character_fmat == "0", "Singlet")
character_fmat <- replace(character_fmat, character_fmat == "4.94065645841247e-324", "Doublet")
obj[[2]]$doublet <- character_fmat 


fmat <- npyLoad("/Volumes/Millay-Sequencing/cluster-jobs/JDM/solo-output/jdm1/preds.npy")
table(fmat)
character_fmat <- as.character(fmat)
character_fmat <- replace(character_fmat, character_fmat == "0", "Singlet")
character_fmat <- replace(character_fmat, character_fmat == "4.94065645841247e-324", "Doublet")
obj[[3]]$doublet <- character_fmat 

fmat <- npyLoad("/Volumes/Millay-Sequencing/cluster-jobs/JDM/solo-output/jdm2/preds.npy")
table(fmat)

character_fmat <- as.character(fmat)
character_fmat <- replace(character_fmat, character_fmat == "0", "Singlet")
character_fmat <- replace(character_fmat, character_fmat == "4.94065645841247e-324", "Doublet")
obj[[4]]$doublet <- character_fmat 

fmat <- npyLoad("/Volumes/Millay-Sequencing/cluster-jobs/JDM/solo-output/jdm3/preds.npy")
table(fmat)
character_fmat <- as.character(fmat)
character_fmat <- replace(character_fmat, character_fmat == "0", "Singlet")
character_fmat <- replace(character_fmat, character_fmat == "4.94065645841247e-324", "Doublet")
obj[[5]]$doublet <- character_fmat 




for (i in 1:length(obj)) {
  obj[[i]] <- SCTransform(obj[[i]], vars.to.regress = "percent.mt")
  obj[[i]] <- RunPCA(obj[[i]])
  obj[[i]] <- FindNeighbors(obj[[i]], dims = 1:30)
  obj[[i]] <- FindClusters(obj[[i]], resolution = 1)
  obj[[i]] <- RunUMAP(obj[[i]], dims = 1:30)
}


table(obj[[1]]$doublet)




# integrate datasets

allobj <- merge(obj[[1]], obj[2:5])
allobj <- subset(allobj, subset = nFeature_RNA >= 200)

allobj <- SCTransform(allobj)
allobj <- RunPCA(allobj)

allobj <- IntegrateLayers(object = allobj, method = HarmonyIntegration, normalization.method = "SCT", verbose = F, new.reduction = "harmony")
allobj <- FindNeighbors(allobj, reduction = "harmony", dims = 1:30)
allobj <- FindClusters(allobj, resolution = 0.5)
allobj <- RunUMAP(allobj, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
condition <- allobj$orig.ident
x <- which(allobj$orig.ident %in% c("JDM1", "JDM2", "JDM3"))
condition[x] <- "JDM"
x <- which(allobj$orig.ident %in% c("CM1", "CM2"))
condition[x] <- "CM"

allobj$conditon <- condition


allobj$rawcluster <-  Idents(allobj)
Idents(allobj) <- "doublet"
doublet <- subset(allobj, idents = "Doublet")
Idents(allobj) <- "rawcluster"
Idents(doublet) <- "rawcluster"
doublet_counts <- table(Idents(doublet)) 
all_counts <- table(Idents(allobj))
doublet_counts/all_counts
##13 is Sat MN doublets
##15 is adipocytes
DefaultAssay(allobj) <- "RNA"
allobj <- NormalizeData(allobj)
allobj <- JoinLayers(allobj, assay = "RNA")

thirteen_v_2<- FindMarkers(allobj, ident.1= c("13"), ident.2 = c("2"))
DefaultAssay(allobj) <- "SCT"

##Angiostatic and Angiogenic plots
FeaturePlot(allobj, features = c("THBS1"), split.by = "conditon", order = TRUE)
ggsave("THBS1-feature-plot-ordered.jpeg", width = 10, height = 10, dpi = 1000)
FeaturePlot(allobj, features = c("THBS1"), split.by = "conditon")
ggsave("THBS1-feature-plot-unordered.jpeg", width = 10, height = 10, dpi = 1000)
#allobj <- subset(allobj, idents = c("13"), invert = TRUE)
DefaultAssay(allobj) <- "SCT"
Idents(allobj) <- "doublet"
allobj <- subset(allobj, idents = c("Singlet"))
allobj <- FindNeighbors(allobj, reduction = "harmony", dims = 1:30)
allobj <- FindClusters(allobj, resolution = 1)
allobj <- RunUMAP(allobj, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")






DimPlot(allobj, label = TRUE) + NoLegend()
genes <- c("MYH2", "MYH1", "MYH7", "MYH3", "DCN", "PECAM1", "PAX7", "PTPRC", "MEGF10")

for (i in 1:length(genes)) {
  FeaturePlot(
    object = allobj,
    features = genes[i],
    pt.size = 0.1,
    max.cutoff = 'q95',
  )
  ggsave(paste(genes[i], "feature.jpeg", sep = "-"), width = 10, height = 10, dpi = 1000)
  
}
DefaultAssay(allobj) <- "RNA"
allobj <- NormalizeData(allobj)
allobj <- ScaleData(allobj)
allobj$rawcluster <- Idents(allobj)

markers <- FindAllMarkers(allobj, only.pos = TRUE)

markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 5) %>%
  ungroup() -> top10

DoHeatmap(allobj, features = top10$gene) + NoLegend()
ggsave("marker-heatmap-integrated-object.jpeg", width = 20, height = 10, dpi =1000)
allobj$rawcluster <- Idents(allobj)
Idents(allobj) <- "rawcluster"
allobj <- RenameIdents(allobj, "0" = "Type I Myonuclei", "1" = "Type IIa Myonuclei", "2" = "Type I Myonuclei", "3" = "FAPs", "4" = "Type I Myonuclei", "5" = "Satellite Cells",
             "6" = "Type I Myonuclei", "7" = "Monocytes", "8" = "Type IIa Myonuclei", "9" = "RPL Myogenic Population", "10" = "Type IIx Myonuclei", "11" = "Endo1", "12" = "Type IIa Myonuclei", 
             "13" = "CHD4+ Myogenic", "14" = "Embryonic Myonuclei", "15" = "FN+ FAPs", "16" = "POSTN+ FAPs", "17" = "T-Cells", "18" = "Myocytes", "19" = "Mitochondrial", "20" = "Pericytes", "21" = "Adipocytes", 
             "22" = "Endo2", "23" = "Type I Myonuclei", "24" = "Neuronal", 
             "25" = "Neuromuscular Junction", "26" = "Satellite Cells", "27" = "Satellite Cells")
DimPlot(allobj, label = TRUE) + NoLegend()
allobj$celltype <- Idents(allobj)
saveRDS(allobj, "Final-Int-Obj-for-Manuscript.RDS")



###Figure 3 Images
features = c("MYH1", "MYH2", "MYH7B", "CHD4", "MYH3", "MYH8", "MEGF10", "PAX7", "ACHE", "MT-CO1", "RPLP1",  "DCN", "FN1", "POSTN", "PECAM1", "EGFLAM", "PTPRC", "ADIPOQ", "NRG3")
Idents(allobj) <-"celltype"
allobj$celltype <- droplevels(allobj$celltype)
allobj$celltype2 <- factor(allobj$celltype, levels = c("Neuronal", "Adipocytes", "Monocytes", "T-Cells", "Pericytes", "Endo2", "Endo1", "POSTN+ FAPs", "FN+ FAPs", "FAPs", "Mitochondrial", "RPL Myogenic Population", "Neuromuscular Junction", "Satellite Cells", "Myocytes", "Embryonic Myonuclei",  "CHD4+ Myogenic", "Type I Myonuclei", "Type IIa Myonuclei", "Type IIx Myonuclei"))

Idents(allobj) <- "celltype"
DimPlot(allobj, label = TRUE, pt.size = 1) + NoLegend() + ggtitle("")
Idents(allobj) <- "celltype"
DimPlot(allobj, label = TRUE, pt.size = 1) + NoLegend() + ggtitle("")
ggsave("Figure 3A UMAP-10x10-labelled-ptsize1.pdf", width = 10, height = 10, dpi = 1000)
ggsave("Figure 3A UMAP-10x10-labelled-ptsize1.jpeg", width = 10, height = 10, dpi = 1000)

Idents(allobj) <- "celltype"
DimPlot(allobj, label = TRUE, pt.size = 1) + NoLegend() + ggtitle("")
ggsave("Figure 3A UMAP-10x10-labelled-ptsize1.pdf", width = 10, height = 10, dpi = 1000)
DimPlot(allobj, label = FALSE, pt.size = 1) + NoLegend() + ggtitle("")
ggsave("Figure 3A UMAP-10x10-unlabelled-ptsize1.pdf", width = 10, height = 10, dpi = 1000)
DimPlot(allobj, label = TRUE, pt.size = 1) + NoLegend() + ggtitle("")
ggsave("Figure 3A UMAP-20x20-labelled-ptsize1.pdf", width = 20, height = 10, dpi = 1000)
DimPlot(allobj, label = FALSE, pt.size = 1) + NoLegend() + ggtitle("")
ggsave("Figure 3A UMAP-20x20-unlabelled-ptsize1.pdf", width = 20, height = 10, dpi = 1000)
Idents(allobj) <- "celltype"
DimPlot(allobj, label = TRUE, pt.size = 2) + NoLegend() + ggtitle("")
ggsave("Figure 3A UMAP-10x10-labelled-ptsize2.pdf", width = 10, height = 10, dpi = 1000)
DimPlot(allobj, label = FALSE, pt.size = 2) + NoLegend() + ggtitle("")
ggsave("Figure 3A UMAP-10x10-unlabelled-ptsize2.pdf", width = 10, height = 10, dpi = 1000)
DimPlot(allobj, label = TRUE, pt.size = 2) + NoLegend() + ggtitle("")
ggsave("Figure 3A UMAP-20x20-labelled-ptsize2.pdf", width = 20, height = 10, dpi = 1000)
DimPlot(allobj, label = FALSE, pt.size = 2) + NoLegend() + ggtitle("")
ggsave("Figure 3A UMAP-20x20-unlabelled-ptsize2.pdf", width = 20, height = 10, dpi = 1000)


Idents(allobj) <- "conditon"
tmp <- subset(allobj, idents = c("JDM"))
Idents(tmp) <- "celltype"
DimPlot(tmp, label = FALSE, pt.size = 1) + NoLegend() + ggtitle("")
ggsave("Figure 3B UMAP-JDM-ONLY-10x10-ptsize1.pdf", width = 10, height = 10, dpi = 1000)
ggsave("Figure 3B UMAP-JDM-ONLY-10x10-ptsize1.jpeg", width = 10, height = 10, dpi = 1000)

ggsave("Figure 3B UMAP-JDM-ONLY-20x20-ptsize1.pdf", width = 20, height = 20, dpi = 1000)
DimPlot(tmp, label = FALSE, pt.size = 2) + NoLegend() + ggtitle("")
ggsave("Figure 3B UMAP-JDM-ONLY-10x10-ptsize2.pdf", width = 10, height = 10, dpi = 1000)
ggsave("Figure 3B UMAP-JDM-ONLY-20x20-ptsize2.pdf", width = 20, height = 20, dpi = 1000)
tmp <- subset(allobj, idents = c("CM"))
Idents(tmp) <- "celltype"
DimPlot(tmp, label = FALSE, pt.size = 1) + NoLegend() + ggtitle("")
ggsave("Figure 3C UMAP-CM-ONLY-10x10-ptsize1.pdf", width = 10, height = 10, dpi = 1000)
ggsave("Figure 3C UMAP-CM-ONLY-10x10-ptsize1.jpeg", width = 10, height = 10, dpi = 1000)

ggsave("Figure 3C UMAP-CM-ONLY-20x20-ptsize1.pdf", width = 20, height = 20, dpi = 1000)
DimPlot(tmp, label = FALSE, pt.size = 2) + NoLegend() + ggtitle("")
ggsave("Figure 3C UMAP-CM-ONLY-10x10-ptsize2.pdf", width = 10, height = 10, dpi = 1000)
ggsave("Figure 3C UMAP-CM-ONLY-20x20-ptsize2.pdf", width = 20, height = 20, dpi = 1000)


Idents(allobj) <- "celltype2"

DotPlot(allobj, features = features, dot.scale = 10, dot.min = 0.2)
#ggsave("Dotplot-updated.jpeg", width = 20, height = 10, dpi = 1000)
ggsave("Figure 3D Dotplot-20x10.pdf", width = 20, height = 10, dpi = 1000)
ggsave("Figure 3D Dotplot-20x10.jpeg", width = 20, height = 10, dpi = 1000)

ggsave("Figure 3D Dotplot-10x10.pdf", width = 10, height = 10, dpi = 1000)
ggsave("Figure 3D Dotplot-10x10.jpeg", width = 10, height = 10, dpi = 1000)
ggsave("Figure 3D Dotplot-20x20.pdf", width = 20, height = 20, dpi = 1000)
##get cell counts from each dataset
Idents(allobj) <- "orig.ident"
tmp <- subset(allobj, idents = c("CM1"))
Idents(tmp) <- "celltype"
x <- table(Idents(tmp))
write.csv(x, "Figure3E-cell-counts-CM1")
tmp <- subset(allobj, idents = c("CM2"))
Idents(tmp) <- "celltype"
x <- table(Idents(tmp))
write.csv(x, "Figure3E-cell-counts-CM2")
tmp <- subset(allobj, idents = c("JDM1"))
Idents(tmp) <- "celltype"
x <- table(Idents(tmp))
write.csv(x, "Figure3E-cell-counts-JDM1")
tmp <- subset(allobj, idents = c("JDM2"))
Idents(tmp) <- "celltype"
x <- table(Idents(tmp))
write.csv(x, "Figure3E-cell-counts-JDM2")
tmp <- subset(allobj, idents = c("JDM3"))
Idents(tmp) <- "celltype"
x <- table(Idents(tmp))
write.csv(x, "Figure3E-cell-counts-JDM3")
Idents(allobj) <- "celltype2"
#### Figure 6 violin plots
genes <- c("VEGFA", "VEGFC", "IFIT1", "THBS1", "THBS2", "CXCL9", "CXCL10", "CXCL11", "VWF", "CXCR3", "FLT1", "KDR")
allobj$condition <- allobj$conditon
for (i in 1:length(genes)) {
  VlnPlot(allobj, features = genes[i], split.by = "condition")
  ggsave(paste("Figure6B-20x10-ptsize1", paste(genes[i], "VLN-Plot.pdf", sep = "-"), sep = "-"), width = 20, height = 10)
  ggsave(paste("Figure6B-10x10-ptsize1", paste(genes[i], "VLN-Plot.pdf", sep = "-"), sep = "-"), width = 10, height = 10)
  ggsave(paste("Figure6B-20x20-ptsize1", paste(genes[i], "VLN-Plot.pdf", sep = "-"), sep = "-"), width = 20, height = 20)
  VlnPlot(allobj, features = genes[i], split.by = "condition", pt.size = 0)
  ggsave(paste("Figure6B-20x10-ptsize0", paste(genes[i], "VLN-Plot.pdf", sep = "-"), sep = "-"), width = 20, height = 10)
  ggsave(paste("Figure6B-10x10-ptsize0", paste(genes[i], "VLN-Plot.pdf", sep = "-"), sep = "-"), width = 10, height = 10)
  ggsave(paste("Figure6B-20x20-ptsize0", paste(genes[i], "VLN-Plot.pdf", sep = "-"), sep = "-"), width = 20, height = 20)
  ggsave(paste("Figure6B-10x10-ptsize0", paste(genes[i], "VLN-Plot.jpeg", sep = "-"), sep = "-"), width = 10, height = 10)
  
}






















FeaturePlot(allobj, features = c("THBS1"), split.by = "conditon", order = TRUE)
ggsave("THBS1-feature-plot-ordered.pdf", width = 10, height = 10, dpi = 1000)
FeaturePlot(allobj, features = c("THBS1"), split.by = "conditon")
ggsave("THBS1-feature-plot-unordered.pdf", width = 10, height = 10, dpi = 1000)
VlnPlot(allobj, features = c("THBS1"), split.by = "conditon")
ggsave("THBS1-vln-plot-unordered.pdf", width = 10, height = 10, dpi = 1000)

FeaturePlot(allobj, features = c("COL18A1"), split.by = "conditon", order = TRUE)
ggsave("COL18A1-feature-plot-ordered.pdf", width = 10, height = 10, dpi = 1000)
FeaturePlot(allobj, features = c("COL18A1"), split.by = "conditon")
ggsave("COL18A1-feature-plot-unordered.pdf", width = 10, height = 10, dpi = 1000)
VlnPlot(allobj, features = c("COL18A1"), split.by = "conditon")
ggsave("COL18A1-vln-plot-unordered.pdf", width = 10, height = 10, dpi = 1000)

FeaturePlot(allobj, features = c("THBS2"), split.by = "conditon", order = TRUE)
ggsave("THBS2-feature-plot-ordered.pdf", width = 10, height = 10, dpi = 1000)
FeaturePlot(allobj, features = c("THBS2"), split.by = "conditon")
ggsave("THBS2feature-plot-unordered.pdf", width = 10, height = 10, dpi = 1000)
VlnPlot(allobj, features = c("THBS2"), split.by = "conditon")
ggsave("THBS2-vln-plot-unordered.pdf", width = 10, height = 10, dpi = 1000)



FeaturePlot(allobj, features = c("ADGRB1"), split.by = "conditon", order = TRUE)
ggsave("ADGRB1-feature-plot-ordered.jpeg", width = 10, height = 10, dpi = 1000)
FeaturePlot(allobj, features = c("ADGRB1"), split.by = "conditon")
ggsave("ADGRB1-feature-plot-unordered.jpeg", width = 10, height = 10, dpi = 1000)
VlnPlot(allobj, features = c("ADGRB1"), split.by = "conditon")
ggsave("ADGRB1-vln-plot-unordered.jpeg", width = 10, height = 10, dpi = 1000)



FeaturePlot(allobj, features = c("ANGPT2"), split.by = "conditon", order = TRUE)
ggsave("ANGPT2-feature-plot-ordered.jpeg", width = 10, height = 10, dpi = 1000)
FeaturePlot(allobj, features = c("ANGPT2"), split.by = "conditon")
ggsave("ANGPT2-feature-plot-unordered.jpeg", width = 10, height = 10, dpi = 1000)
VlnPlot(allobj, features = c("ANGPT2"), split.by = "conditon")
ggsave("ANGPT2-vln-plot-unordered.jpeg", width = 10, height = 10, dpi = 1000)


FeaturePlot(allobj, features = c("KDR"), split.by = "conditon", order = TRUE)
ggsave("KDR-feature-plot-ordered.jpeg", width = 10, height = 10, dpi = 1000)
FeaturePlot(allobj, features = c("KDR"), split.by = "conditon")
ggsave("KDR-feature-plot-unordered.jpeg", width = 10, height = 10, dpi = 1000)
VlnPlot(allobj, features = c("KDR"), split.by = "conditon")
ggsave("KDR-vln-plot-unordered.jpeg", width = 10, height = 10, dpi = 1000)



FeaturePlot(allobj, features = c("MMP7"), split.by = "conditon", order = TRUE)
ggsave("MMP7-feature-plot-ordered.jpeg", width = 10, height = 10, dpi = 1000)
FeaturePlot(allobj, features = c("MMP7"), split.by = "conditon")
ggsave("MMP7-feature-plot-unordered.jpeg", width = 10, height = 10, dpi = 1000)
VlnPlot(allobj, features = c("MMP7"), split.by = "conditon")
ggsave("MMP7-vln-plot-unordered.jpeg", width = 10, height = 10, dpi = 1000)


Idents(allobj) <- "orig.ident"
x <- subset(allobj, idents = c("JDM1"))
Idents(x) <- "celltype"
DimPlot(x, label = FALSE) + NoLegend()
ggsave("JDM1-UMAP-ONLY.JPEG", width = 10, height = 10, dpi = 1000)
x <- subset(allobj, idents = c("JDM2"))
Idents(x) <- "celltype"
DimPlot(x, label = FALSE) + NoLegend()
ggsave("JDM2-UMAP-ONLY.JPEG", width = 10, height = 10, dpi = 1000)
x <- subset(allobj, idents = c("JDM3"))
Idents(x) <- "celltype"
DimPlot(x, label = FALSE) + NoLegend()
ggsave("JDM3-UMAP-ONLY.JPEG", width = 10, height = 10, dpi = 1000)




















allobj$celltype  <- Idents(allobj)
allobj$celltype_condition <- paste(Idents(allobj), allobj$conditon)
Idents(allobj) <- "celltype_condition"
endo_degs_cm_jdm <- FindMarkers(allobj, ident.1 = c("Endothelial Cells JDM"), ident.2 = c("Endothelial Cells CM"))
Idents(allobj) <- "celltype"

DefaultAssay(allobj) <- "RNA"

endo_subset_all <- subset(allobj, idents = c("Endothel"))
DefaultAssay(endo_subset_all) <- "SCT"
endo_subset_all <- FindNeighbors(endo_subset_all, reduction = "harmony", dims = 1:30)
endo_subset_all  <- FindClusters(endo_subset_all, resolution = 0.5)
endo_subset_all <- RunUMAP(endo_subset_all, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
DimPlot(endo_subset_all, label = TRUE, reduction = "umap.harmony") + NoLegend()
DefaultAssay(endo_subset_all) <- "RNA"
endo_subset_all <- JoinLayers(endo_subset_all, assay = "RNA")
endo_subset_all <- NormalizeData(endo_subset_all)
endo_markers <- FindAllMarkers(endo_subset_all, only.pos = TRUE)
endo_subset_all <- subset(endo_subset_all, idents = c("1"), invert = TRUE)
DefaultAssay(endo_subset_all) <- "SCT"
endo_subset_all <- FindNeighbors(endo_subset_all, reduction = "harmony", dims = 1:30)
endo_subset_all  <- FindClusters(endo_subset_all, resolution = 0.5)
endo_subset_all <- RunUMAP(endo_subset_all, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
DimPlot(endo_subset_all, label = TRUE, reduction = "umap.harmony") + NoLegend()
DefaultAssay(endo_subset_all) <- "RNA"

endo_subset_all <- subset(endo_subset_all, nFeature_RNA >= 500)
endo_markers <- FindAllMarkers(endo_subset_all, only.pos = TRUE)



allobj <- JoinLayers(allobj, assay  = "RNA")
endo_markers <- FindAllMarkers(endo_subset_all, only.pos = TRUE)


allobj <- NormalizeData(allobj)
DimPlot(allobj, label = TRUE) + NoLegend()
all_obj_markers <- FindAllMarkers(allobj, only.pos = TRUE)



FeaturePlot(allobj, features = c("PECAM1"))


Idents(allobj) <- "doublet"





singlet_obj <- subset(allobj, idents = c("Singlet"))
singlet_obj <- RunPCA(singlet_obj)
singlet_obj <- FindNeighbors(singlet_obj, reduction = "harmony", dims = 1:30)
singlet_obj <- FindClusters(singlet_obj, resolution = 0.5)
singlet_obj <- RunUMAP(singlet_obj, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
DefaultAssay(singlet_obj) <- "RNA"
singlet_obj <- JoinLayers(singlet_obj, assay  = "RNA")

singlet_obj <- NormalizeData(singlet_obj)
DimPlot(singlet_obj, label = TRUE) + NoLegend()

raw_cluster_markers_singlet <- FindAllMarkers(singlet_obj, only.pos = TRUE)
endo_subset_all <- subset(singlet_obj, idents = c("5"))
DefaultAssay(endo_subset_all) <- "SCT"
endo_subset_all <- SCTransform(endo_subset_all)
endo_subset_all <- RunPCA(endo_subset_all)
endo_subset_all <- FindNeighbors(endo_subset_all, reduction = "harmony", dims = 1:30)
endo_subset_all  <- FindClusters(endo_subset_all, resolution = 0.5)
endo_subset_all <- RunUMAP(endo_subset_all, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
DimPlot(endo_subset_all, label = TRUE, reduction = "umap.harmony") + NoLegend()
DefaultAssay(endo_subset_all) <- "RNA"
endo_subset_all <- JoinLayers(endo_subset_all, assay = "RNA")
endo_markers <- FindAllMarkers(endo_subset_all, only.pos = TRUE)


endo_subset_all <- subset(endo_subset_all, idents = c("0", "3"), invert = TRUE)
DefaultAssay(endo_subset_all) <- "SCT"
endo_subset_all <- FindNeighbors(endo_subset_all, reduction = "harmony", dims = 1:30)
endo_subset_all  <- FindClusters(endo_subset_all, resolution = 0.5)
endo_subset_all <- RunUMAP(endo_subset_all, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
DefaultAssay(endo_subset_all) <- "RNA"
DimPlot(endo_subset_all, label = TRUE)
endo_markers_cleaned <- FindAllMarkers(endo_subset_all, only.pos = TRUE)
endo_subset_all <- RenameIdents(endo_subset_all, "1" = "EC1", "0" = "EC3", "2" = "EC2", "3" = "EC3", "4" = "EC2")



DefaultAssay(endo_subset_all) <- "SCT"
endo_subset_all <- RunPCA(endo_subset_all)
endo_subset_all <- FindNeighbors(endo_subset_all, reduction = "harmony", dims = 1:30)
endo_subset_all  <- FindClusters(endo_subset_all, resolution = 0.5)
endo_subset_all <- RunUMAP(endo_subset_all, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
DefaultAssay(endo_subset_all) <- "RNA"
DimPlot(endo_subset_all, label = TRUE)

####Individual Dataset processing 

DimPlot(obj[[1]], label = TRUE) + NoAxes() + NoLegend()
cm1 <- obj[[1]]
DimPlot(cm1, label = TRUE)

cm1$rawcluster <- Idents(cm1)
Idents(cm1) <- "doublet"
doublet <- subset(cm1, idents = c("Doublet"))
Idents(doublet) <- "rawcluster"
db_counts <- table(Idents(doublet))
Idents(cm1) <- "rawcluster"
raw_cluster_counts <-  table(Idents(cm1))
db_counts/raw_cluster_counts
Idents(cm1) <- "doublet"
cm1 <- subset(cm1, idents = c("Singlet"))


markers_cm1 <- FindAllMarkers(cm1)
cm1 <- SCTransform(cm1)
cm1 <- RunPCA(cm1)
cm1 <- FindNeighbors(cm1, dims = 1:30)
cm1 <- FindClusters(cm1, resolution = 1)
cm1 <- RunUMAP(cm1, dims = 1:30)
DimPlot(cm1, label = TRUE)
markers_cm1_cleaned <- FindAllMarkers(cm1)





table(obj[[1]]$doublet)








table(obj[[2]]$doublet)







table(obj[[6]]$doublet)



obj[[3]]$doublet <- npyLoad()




obj[[6]]$rawcluster <- Idents(obj[[6]])
Idents(obj[[6]]) <- "doublet"
db <- subset(obj[[6]], idents = c("Doublet"))
Idents(obj[[6]]) <- "rawcluster"
Idents(db) <- "rawcluster"
doublets <- table(Idents(db))
all <-table(Idents(obj[[6]]))
doublets/all












x <- which(allobj_join$orig.ident %in% c("CM1", "CM2"))

vec <- allobj_join$orig.ident
vec[x] <- "CM"
vec[-x] <- "JDM"
allobj_join$condition <- vec

writeH5AD(obj[[2]], file = "cm2.h5ad")
writeH5AD(obj[[3]], file = "jdm1.h5ad")



for (i in 1:length(obj)) {
  obj[[i]] <- SCTransform(obj[[i]], vars.to.regress = "percent.mt")
  obj[[i]] <- RunPCA(obj[[i]])
  obj[[i]] <- FindNeighbors(obj[[i]], dims = 1:30)
  obj[[i]] <- FindClusters(obj[[i]], resolution = 1)
  obj[[i]] <- RunUMAP(obj[[i]], dims = 1:30)
}

for (i in 1:length(obj)) {
  DimPlot(obj[[i]], label.size = 9, label = TRUE) + NoLegend()
  ggsave(paste(unique(obj[[i]]$orig.ident), "500feat-UMAP-RAW-Clusters.jpeg"), width = 20, height = 10, dpi = 1000)
  
  markers <- FindAllMarkers(obj[[i]], only.pos = TRUE)
  
  markers %>%
    group_by(cluster) %>%
    dplyr::filter(avg_log2FC > 1) %>%
    slice_head(n = 5) %>%
    ungroup() -> top10
  
  DoHeatmap(obj[[i]], features = top10$gene) + NoLegend()
  ggsave(paste(unique(obj[[i]]$orig.ident), "500feat-Heatmap-top5-markers.jpeg"), width = 20, height = 10, dpi = 1000)
}

for (i in 1:length(obj)) {
  FeaturePlot(
    object = obj[[i]],
    features = c("MYH2", "MYH1", "MYH7", "MYH3", "DCN", "PECAM1", "PAX7", "PTPRC", "MEGF10"),
    pt.size = 0.1,
    max.cutoff = 'q95',
    ncol = 3
  )
  ggsave(paste(unique(obj[[i]]$orig.ident), "feat500-GEX-FEATURE-CELLTYPE-markers.jpeg"), width = 20, height = 10, dpi = 1000)
  
}




###CM1 cleanup
tmp <- subset(obj[[1]], idents = c("2"), invert = TRUE)
###greatly cleans data.
tmp <- SCTransform(tmp)

tmp <- RunPCA(tmp)
tmp <- FindNeighbors(tmp, dims = 1:30)
tmp <- FindClusters(tmp, resolution = 1)
tmp <- RunUMAP(tmp, dims = 1:30)
DimPlot(tmp)

DimPlot(tmp, label.size = 9, label = TRUE) + NoLegend()
ggsave(paste(unique(tmp$orig.ident), "UMAP-RAW-Clusters-with-subset.jpeg"), width = 20, height = 10, dpi = 1000)
FeaturePlot(
  object = tmp,
  features = c("MYH2", "MYH1", "MYH7", "MYH3", "DCN", "PECAM1", "PAX7", "PTPRC", "MEGF10"),
  pt.size = 0.1,
  max.cutoff = 'q95',
  ncol = 3
)

markers <- FindAllMarkers(tmp, only.pos = TRUE)

markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 5) %>%
  ungroup() -> top10

DoHeatmap(tmp, features = top10$gene) + NoLegend()


ggsave(paste(unique(tmp$orig.ident), "subset-Heatmap-CELLTYPE-markers.jpeg"), width = 20, height = 10, dpi = 1000)
obj[[1]] <- tmp

###CM2 cleanup
tmp <- subset(obj[[2]], idents = c("0"), invert = TRUE)
###greatly cleans data.
tmp <- SCTransform(tmp)

tmp <- RunPCA(tmp)
tmp <- FindNeighbors(tmp, dims = 1:30)
tmp <- FindClusters(tmp, resolution = 1)
tmp <- RunUMAP(tmp, dims = 1:30)
DimPlot(tmp)

DimPlot(tmp, label.size = 9, label = TRUE) + NoLegend()
ggsave(paste(unique(tmp$orig.ident), "UMAP-RAW-Clusters-with-subset.jpeg"), width = 20, height = 10, dpi = 1000)
FeaturePlot(
  object = tmp,
  features = c("MYH2", "MYH1", "MYH7", "MYH3", "DCN", "PECAM1", "PAX7", "PTPRC", "MEGF10"),
  pt.size = 0.1,
  max.cutoff = 'q95',
  ncol = 3
)

markers <- FindAllMarkers(tmp, only.pos = TRUE)

markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 5) %>%
  ungroup() -> top10

DoHeatmap(tmp, features = top10$gene) + NoLegend()




markers <- FindAllMarkers(obj[[6]], only.pos = TRUE)

markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 5) %>%
  ungroup() -> top10

DoHeatmap(obj[[6]], features = top10$gene) + NoLegend()




obj[[2]] <- tmp

#JDMCMS2 cleanup
tmp <- subset(obj[[7]], idents = c("0"), invert = TRUE)
###greatly cleans data.
tmp <- SCTransform(tmp)

tmp <- RunPCA(tmp)
tmp <- FindNeighbors(tmp, dims = 1:30)
tmp <- FindClusters(tmp, resolution = 1)
tmp <- RunUMAP(tmp, dims = 1:30)
DimPlot(tmp)

DimPlot(tmp, label.size = 9, label = TRUE) + NoLegend()
ggsave(paste(unique(tmp$orig.ident), "UMAP-RAW-Clusters-with-subset.jpeg"), width = 20, height = 10, dpi = 1000)
FeaturePlot(
  object = tmp,
  features = c("MYH2", "MYH1", "MYH7", "MYH3", "DCN", "PECAM1", "PAX7", "PTPRC", "MEGF10"),
  pt.size = 0.1,
  max.cutoff = 'q95',
  ncol = 3
)

markers <- FindAllMarkers(tmp, only.pos = TRUE)

markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 5) %>%
  ungroup() -> top10

DoHeatmap(tmp, features = top10$gene) + NoLegend()

obj[[7]] <- tmp












allobj <- merge(obj[[1]], obj[2:5])

allobj <- SCTransform(allobj)
allobj <- RunPCA(allobj)



# integrate datasets
allobj <- IntegrateLayers(object = allobj, method = HarmonyIntegration, normalization.method = "SCT", verbose = F, new.reduction = "harmony")
allobj <- FindNeighbors(allobj, reduction = "harmony", dims = 1:30)
allobj <- FindClusters(allobj, resolution = 0.6)
allobj <- RunUMAP(allobj, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
condition <- allobj$orig.ident
x <- which(allobj$orig.ident %in% c("JDM1", "JDM2", "JDM3"))
condition[x] <- "JDM"
x <- which(allobj$orig.ident %in% c("CM1", "CM2"))
condition[x] <- "CM"
x <- which(allobj$orig.ident %in% c("JDM456S1", "JDM456S2"))
condition[x] <- "JDMCM"
allobj$conditon <- condition

allobj <- PrepSCTFindMarkers(allobj)

all_int_markers <- FindAllMarkers(allobj, only.pos = TRUE, min.pct = 0.1)
DimPlot(allobj, reduction = "umap.harmony")

FeaturePlot(
  object = allobj,
  features = c("MYH2", "MYH1", "MYH7", "MYH3", "DCN", "PECAM1", "PAX7", "PTPRC", "MEGF10"),
  pt.size = 0.1,
  max.cutoff = 'q95',
  ncol = 3, reduction = "umap.harmony"
)
ggsave("integrated-feature-CELLTYPE-markers.jpeg", width = 20, height = 10, dpi = 1000)
allobj$rawclusterres06 <- Idents(allobj)
Idents(allobj) <- "rawclusterres06"
allobj<- RenameIdents(allobj, "0" = "Type I Myonuclei", "1" = "Type IIx Myonuclei", "2" = "Type IIa Myonuclei", "7" = "Type I Myonuclei", "3" = "Immunoreactive Myonuclei", "4" = "FAPs", "5" = "Immune Cells", "6" = "MUSCs", "8" = "Endothelial Cells", "9" = "FAPs", "10" = "Pericytes", "11" = "Embryonic Myonuclei", "12" = "FAPs", "13" = "Immune Cells", "14" = "Metabolically altered Myonuclei", "15" = "Neuronal", "16" = "NMJ")
allobj$celltype <- Idents(allobj)


all_int_markers <- FindAllMarkers(allobj, only.pos = TRUE, min.pct = 0.1)

allobj$celltype_by_condition <- paste(Idents(allobj), allobj$conditon, sep = "_")
saveRDS(allobj, "integrated_object_SCT_allsamples.RDS")
Idents(allobj) <- celltype_by_condition
celltype_vector <- unique(allobj$celltype)

DefaultAssay(allobj) <- "RNA"
allobj <- NormalizeData(allobj)
allobj <- JoinLayers(allobj, assay = "RNA")
markers <- list()
Idents(allobj) <- "celltype_by_condition"
for (i in 1:length(celltype_vector)) {
  markers[[i]] <- FindMarkers(allobj, ident.1 = paste(celltype_vector[i], "JDM", sep = "_"), ident.2 = c(paste(celltype_vector[i], "CM", sep = "_")), only.pos = TRUE)
  write.csv(markers[[i]], paste(celltype_vector[i], "jdm-vs-cm-degs-sct.csv", sep = "-"))
}

DefaultAssay(allobj) <- "SCT"
for (i in 1:length(celltype_vector)) {
  markers[[i]] <- FindMarkers(allobj, ident.1 = paste(celltype_vector[i], "JDM", sep = "_"), ident.2 = c(paste(celltype_vector[i], "CM", sep = "_")), only.pos = TRUE)
  write.csv(markers[[i]], paste(celltype_vector[i], "jdm-vs-cm-degs-sct.csv", sep = "-"))
}
names(markers) <- celltype_vector

jdm_autoantibodies <- c("MORC3", "IFIH1", "TRIM33", "CHD4", "CHD3")

VlnPlot(
  object = allobj,
  features = jdm_autoantibodies,
  pt.size = 0
)
ggsave("JDM-Autoantibodies.jpeg", width = 20, height = 10, dpi = 1000)

VlnPlot(
  object = allobj,
  features = jdm_autoantibodies,
  pt.size = 0, split.by = "conditon"
)
ggsave("JDM-Autoantibodies-split-by-conditon.jpeg", width = 20, height = 10, dpi = 1000)

for (i in 1:length(jdm_autoantibodies)) {
  VlnPlot(
    object = allobj,
    features = jdm_autoantibodies[i],
    pt.size = 0, split.by = "orig.ident"
  )
  ggsave(paste(jdm_autoantibodies[i], "VLN-Plot-by-sample.jpeg"), width = 10, height = 10, dpi = 1000)
}

allobj <- RenameIdents(allobj,
             "0" = "Type I Myonuclei", 
             "1" = "Type IIa Myonuclei",
             "2" = "Type IIa/Type I Mix",
             "3" = "Faps", 
             "4" = "Endothelial Cells", 
             "5" = "Muscle Stem Cells", 
             "6" = "Monocytes",
             "7" = "Mitochonrial Myonuclei",
             "8" = "Sex-gene MN Cluster",
             "9" = "Myocytes-Regenerating Myonuclei", 
             "10" =  "CHD4+ Type I Myonuclei",
             "11" = "Faps Doublet", 
             "12" = "Type IIx Myonuclei",
             "13" = "Pericytes",
             "14" = "T-Cells", 
             "15" = "Adipocytes",
             "16" = "Dividing MUSCs", 
             "17" = "Neuromuscular Junction", 
             "18" = "ZNF385D Myonuclei", 
             "19" = "Neuronal")

allobj$celltype <- Idents(allobj) 
saveRDS(allobj, "integrated-500feat-jdmcm.RDS")

allobj <- subset(allobj, idents = c("Faps Doublet"), invert = TRUE)
saveRDS(allobj, "integrated-500feat-jdmcm-cleaned.RDS")




VlnPlot(
  object = allobj,
  features = jdm_autoantibodies,
  pt.size = 0,
  ncol = 3, order = TRUE, min.cutoff = 0.5
)



highly_expressed <- tmp_mark %>%
  dplyr::filter(pct.1 > 0.4)

allobj$celltype.stim <- paste(allobj$seurat_annotations, allobj$stim, sep = "_")
Idents(allobj) <- "celltype.stim"
b.interferon.response <- FindMarkers(allobj, ident.1 = "B_STIM", ident.2 = "B_CTRL", verbose = FALSE)


zellkonverterAnnDataEnv()
DefaultAssay(obj[[1]]) <- "RNA"


writeH5AD(obj[[1]], file = "cm1.h5ad")
writeH5AD(obj[[2]], file = "cm2.h5ad")
writeH5AD(obj[[3]], file = "jdm3.h5ad")



markers <- FindAllMarkers(obj[[2]])

markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 5) %>%
  ungroup() -> top10
DoHeatmap(obj[[2]], features = top10$gene) + NoLegend()

tmp <- subset(obj[[2]], idents = c("0","1"), invert = TRUE)
###greatly cleans data.
tmp <- SCTransform(tmp)

tmp <- RunPCA(tmp)
tmp <- FindNeighbors(tmp, dims = 1:30)
tmp <- FindClusters(tmp, resolution = 1)
tmp <- RunUMAP(tmp, dims = 1:30)
DimPlot(tmp)

markers <- FindAllMarkers(tmp)

markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 5) %>%
  ungroup() -> top10
DoHeatmap(obj[[3]], features = top10$gene) + NoLegend()

#cm1_summed_counts <- sum_counts_by_genome(obj[[1]])

library(Seurat)



FeaturePlot(
  object = allobj,
  features = c("MYH2", "MYH1", "MYH7", "MYH3", "DCN", "PECAM1", "PAX7", "PTPRC", "MEGF10"),
  pt.size = 0.1,
  max.cutoff = 'q95',
  ncol = 3
)


markers <- FindAllMarkers(obj[[6]])
















filter_mouse_cells_gex <- function(seurat_obj) {
  summed_counts <- sum_counts_by_genome(seurat_obj)
  
  # Identify mouse-dominant cells (>=90% mouse reads)
  mouse_dominant_cells <- summed_counts$Cell[(summed_counts$Mouse_Sum / (summed_counts$Mouse_Sum + summed_counts$Human_Sum)) >= 0.9]
  
  # Remove mouse-dominant cells from Seurat object
  seurat_obj <- subset(seurat_obj, cells = setdiff(Cells(seurat_obj), mouse_dominant_cells))
  
  # Remove mouse genes from raw counts matrix
  raw_counts <- GetAssayData(seurat_obj, assay = "RNA", slot = "counts")
  mouse_genes <- grep("^GRCm39-", rownames(raw_counts), value = TRUE)
  raw_counts <- raw_counts[!rownames(raw_counts) %in% mouse_genes, , drop = FALSE]
  
  # Update Seurat object with filtered counts
  seurat_obj <- SetAssayData(seurat_obj, assay = "RNA", slot = "counts", new.data = raw_counts)
  
  return(seurat_obj)
}

# Function to sum normalized counts based on genome prefix
sum_counts_by_genome <- function(seurat_obj) {
  # Extract normalized counts
  norm_counts <- GetAssayData(seurat_obj, assay = "RNA", slot = "data")
  
  # Identify mouse and human genes
  mouse_genes <- grep("^GRCm39-", rownames(norm_counts), value = TRUE)
  human_genes <- grep("^GRCh38-", rownames(norm_counts), value = TRUE)
  
  # Sum normalized counts per cell for each genome
  mouse_counts <- colSums(norm_counts[mouse_genes, , drop = FALSE])
  human_counts <- colSums(norm_counts[human_genes, , drop = FALSE])
  
  # Create a dataframe with the summed counts
  summed_counts <- data.frame(
    Cell = colnames(norm_counts),
    Mouse_Sum = mouse_counts,
    Human_Sum = human_counts
  )
  
  return(summed_counts)
}

# Example usage
# seurat_obj <- Read10X("path/to/data") %>% CreateSeuratObject()
# result <- sum_counts_by_genome(seurat_obj)
# head(result)


filter_mouse_cells <- function(seurat_obj) {
  summed_counts <- sum_counts_by_genome(seurat_obj)
  
  # Identify mouse-dominant cells (>=90% mouse reads and >=70% human reads)
  mouse_dominant_cells <- summed_counts$Cell[
    (summed_counts$Mouse_Sum / (summed_counts$Mouse_Sum + summed_counts$Human_Sum)) >= 0.9 &
      (summed_counts$Human_Sum / (summed_counts$Mouse_Sum + summed_counts$Human_Sum)) >= 0.7
  ]
  
  # Remove mouse-dominant cells from raw counts matrix
  raw_counts <- GetAssayData(seurat_obj, assay = "RNA", slot = "counts")
  raw_counts <- raw_counts[, !colnames(raw_counts) %in% mouse_dominant_cells, drop = FALSE]
  
  # Remove mouse genes from raw counts matrix
  mouse_genes <- grep("^GRCm39-", rownames(raw_counts), value = TRUE)
  raw_counts <- raw_counts[!rownames(raw_counts) %in% mouse_genes, , drop = FALSE]
  
  # Remove GRCh38 tag from human gene names in raw counts matrix
  rownames(raw_counts) <- sub("^GRCh38-", "", rownames(raw_counts))
  
  return(raw_counts)
}





for (i in 1:length(obj)) {
obj[[i]] <- SCTransform(obj[[i]])
obj[[i]] <- RunPCA(obj[[i]])
obj[[i]] <- FindNeighbors(obj[[i]], dims = 1:30)
obj[[i]] <- FindClusters(obj[[i]], resolution = 1)
obj[[i]] <- RunUMAP(obj[[i]], dims = 1:30)
}










summed_counts <- sum_counts_by_genome(obj1)
plot_summed_counts <- function(summed_counts) {
  ggplot(summed_counts, aes(x = Mouse_Sum, y = Human_Sum)) +
    geom_point(alpha = 0.5) +
    labs(x = "Mouse Gene Expression", y = "Human Gene Expression", 
         title = "Scatter Plot of Summed Normalized Counts") +
    theme_minimal()
}
plot_summed_counts()
cm1_summed_counts <- sum_counts_by_genome(obj[[1]])
cm2_summed_counts <- sum_counts_by_genome(obj[[2]])
jdm3_summed_counts <- sum_counts_by_genome(obj[[3]])
plot_summed_counts(cm1_summed_counts)
plot_summed_counts(cm2_summed_counts)
plot_summed_counts(jdm3_summed_counts)


