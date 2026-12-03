# Breast TME by PAM50 using human scRNAseq data

Code for analysis and figure generation for "Genomic Characterization of the Breast Tumor Microenvironment by PAM50 Subtype Using an Integrated Single-Cell RNA Sequencing Dataset" by O’Connell et al.

Code for processing and annotating human scRNAseq data can be found in `processing_human_data`. Initial processing of four individual datasets includes QC filtering of cells and singleR annotation (1a-d), and running inferCNV per sample (1e). Subsequent integration (2a) and processing (3) of the combined data includes assessment of batch correction (2b), pseudobulking (2c), and cell type annotation (4a-c). Scripts are generally labeled to be run in order, exceptions are noted in the code.

The fully processed and annotated Seurat object can be found at 10.5281/zenodo.24793526. Seurat objects of individual major cell groups (i.e., T cells, Fibroblasts) can be made using the overall processed object. Cumulatively, these objects are used for subsequent analyses and generating figures panels with human scRNAseq data (Figures 1-6, Supplemental Figures 1-5, 7, 9). Scripts for figure generation are labeled as `FigureX_description`.

Code for processing and annotating mouse scRNAseq data can be found in `processing_mouse_data`. These scripts go through initial processing of two mouse mammary tumor samples (1), running inferCNV (2a-b) and singleR (2c), and cell type annotation (3) of the two samples together. Scripts are generally labeled to be run in order, exceptions are noted in the code. The fully processed and annotated Seurat object can be found at 10.5281/zenodo.24793526 and is used for subsequent analyses and generating figure panels with mouse scRNAseq data (`Figure_S10_KLUV_T11A_Cxcl16_Cxcr6.r`).

Further description of the data processing and analyses performed here can be found in the Methods and Data Availability sections of the manuscript.
