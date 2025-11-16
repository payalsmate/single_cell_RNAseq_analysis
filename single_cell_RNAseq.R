library(rstudioapi)
library(configr)
library(Seurat)
library(Matrix)
library(dplyr)
library(future)
library(ggplot2)  # for saving plots

verbose_print = function(msg) {
  if (getOption("verbose_flag", default = FALSE)) {
    cat(msg, "\n")
  }
}

plan(sequential)  # disables parallel copy, reduces memory
options(future.globals.maxSize = 10 * 1024^3)  # 10 GB

#directory of this script
script_dir = dirname(rstudioapi::getActiveDocumentContext()$path)

# Set working directory to script folder
setwd(script_dir)

config = read.config("config.json", file.type = "json")
options(verbose_flag = config$verbose)
# Set working directory from config
setwd(config$working_directory)

# Ensure output folders exist
folders = c(config$output_folder, config$data_folder, config$plot_folder)
for (folder in folders) {
  if (!dir.exists(folder)) {
    dir.create(folder, recursive = TRUE)
  }
}

# Define paths for saving files
data_initial_rds_path = file.path(config$data_folder, config$initial_seurat_rds_filename)
data_final_rds_path = file.path(config$data_folder, config$final_seurat_rds_filename)

fibro_rds_path = file.path(config$data_folder, "fibroblast_subtypes.rds")
elbow_plot_path = file.path(config$plot_folder, "elbow_plot.png")
umap_plot_path = file.path(config$plot_folder, "umap_plot.png")
fibro_umap_plot_path = file.path(config$plot_folder, "fibroblast_umap_plot.png")

if (config$is_create_seurat_from_raw) {
  counts = read.table(config$raw_counts_path, header = TRUE, row.names = 1, sep = "\t")
  metadata = read.table(config$metadata_path, header = TRUE, row.names = 1, sep = "\t")
  counts = counts[, rownames(metadata)]
  
  seurat_obj = CreateSeuratObject(counts = counts, meta.data = metadata, project = config$project_name)
  
  # Save initial Seurat object
  saveRDS(seurat_obj, data_initial_rds_path)
} else {
  verbose_print("Reading seurat object from pre-saved rds file")
  seurat_obj = readRDS(data_initial_rds_path)
  verbose_print("Done reading seurat object from pre-saved rds file")
}

# Mitochondrial filtering
seurat_obj[["percent.mt"]] = PercentageFeatureSet(seurat_obj, pattern = "^MT-")
verbose_print("Done mitochondrial filtering")

# Normalization and feature selection
verbose_print("Performing Normalization")
seurat_obj = SCTransform(seurat_obj, verbose = FALSE, return.only.var.genes = TRUE, variable.features.n = 3000, conserve.memory = TRUE)
verbose_print("Done normalization")
verbose_print("Selecting features")
seurat_obj = FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 3000)
verbose_print("Done selecting features")
all.genes = rownames(seurat_obj)
verbose_print("Scaling data")
seurat_obj = ScaleData(seurat_obj, features = all.genes)
verbose_print("Done scaling data")
verbose_print("Running PCA")
seurat_obj = RunPCA(seurat_obj, features = VariableFeatures(seurat_obj), npcs = 100)
verbose_print("Done running PCA")

# Save ElbowPlot
p_elbow = ElbowPlot(seurat_obj, ndims = 100)
ggsave(filename = elbow_plot_path, plot = p_elbow, width = 6, height = 4)

# Dimensionality reduction and clustering
verbose_print("Running UMAP projection")
seurat_obj = RunUMAP(seurat_obj, dims = 1:75)
verbose_print("Done UMAP projection")

verbose_print("Finding neighbor cells")
seurat_obj = FindNeighbors(seurat_obj, dims = 1:75)
verbose_print("Done finding neighbors")

verbose_print("Find cell clusters")
seurat_obj = FindClusters(seurat_obj, resolution = 0.5)
verbose_print("Done clustering cells")

# Save UMAP cluster plot
p_umap = DimPlot(seurat_obj, reduction = "umap", label = TRUE)
ggsave(filename = umap_plot_path, plot = p_umap, width = 6, height = 5)

# Marker identification
markers = FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
top_markers = markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
View(top_markers)

fibro_markers = c("COL1A1", "COL1A2", "PDGFRA", "FAP", "THY1", "ACTA2", "DCN")
fibro_markers_found = markers %>% filter(gene %in% fibro_markers)
print(fibro_markers_found)

fibro_clusters = unique(fibro_markers_found$cluster)
print(fibro_clusters)

# Subset fibroblast clusters and downstream analysis
fibro_seurat_obj = subset(seurat_obj, idents = fibro_clusters)
fibro_seurat_obj = FindVariableFeatures(fibro_seurat_obj)
fibro_seurat_obj = ScaleData(fibro_seurat_obj)
fibro_seurat_obj = RunPCA(fibro_seurat_obj)
fibro_seurat_obj = RunUMAP(fibro_seurat_obj, dims = 1:15)
fibro_seurat_obj = FindNeighbors(fibro_seurat_obj, dims = 1:15)
fibro_seurat_obj = FindClusters(fibro_seurat_obj, resolution = 0.4)

# Save fibroblast subtype plot
p_fibro_umap = DimPlot(fibro_seurat_obj, reduction = "umap", label = TRUE)
ggsave(filename = fibro_umap_plot_path, plot = p_fibro_umap, width = 6, height = 5)

# Save Seurat objects for downstream analysis in data folder
saveRDS(seurat_obj, file = data_final_rds_path)
saveRDS(fibro_seurat_obj, file = fibro_rds_path)
