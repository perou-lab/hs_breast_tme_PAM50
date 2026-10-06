import scib
import scanpy as sc
import os
import anndata
import pandas as pd

print("Read in integrated AnnData object")
adata_int = anndata.read_h5ad("all_combined_samples_curated_integrated.h5ad")
adata_int.obs["dataset"] = adata_int.obs["dataset"].astype('category')
adata_int.obs["cellType_major"] = adata_int.obs["cellType_major"].astype('category')
adata_int.obs["SingleR"] = adata_int.obs["SingleR"].astype('category')

print("Save old distances")
adata_int.obsp['seurat_integrated_graph'] = adata_int.obsp.pop('distances')

print("Run new neighbors on integrated object")
sc.pp.neighbors(adata_int, use_rep = 'X_pca', n_pcs = 50, n_neighbors = 20, metric = 'euclidean')

print("Read in un-integrated AnnData object")
adata = anndata.read_h5ad("all_combined_samples_curated_unintegrated.h5ad")
adata.obs["dataset"] = adata.obs["dataset"].astype('category')
adata.obs["cellType_major"] = adata.obs["cellType_major"].astype('category')
adata.obs["SingleR"] = adata.obs["SingleR"].astype('category')

print("Save old distances")
adata.obsp['seurat_unintegrated_graph'] = adata.obsp.pop('distances')

print("Run new neighbors un-integrated object")
sc.pp.neighbors(adata, use_rep = 'X_pca', n_pcs = 50, n_neighbors = 20, metric = 'euclidean')

print("graph_connectivity")
graph_conn = scib.metrics.graph_connectivity(adata_int, label_key = 'SingleR')
print(graph_conn)

print("pcr_comparison")
pcr_comp = scib.metrics.pcr_comparison(adata, adata_int, covariate = 'dataset', embed = 'X_pca')
print(pcr_comp)

print("silhouette_batch")
sil_batch = scib.metrics.silhouette_batch(adata_int, batch_key = "dataset", label_key = "SingleR", embed="X_pca")
print(sil_batch)