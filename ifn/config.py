from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
DATA = ROOT / "data"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"

SEED = 20261224
FDR = 0.05
MIN_GENES = 200  # genes detected per cell
MAX_MADS = 5  # cells further than this from the median are removed
MIN_CELLS = 10  # cells per donor and condition needed for a pseudobulk sample

GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
SERIES = f"{GEO}/series/GSE96nnn/GSE96583/suppl"
SAMPLES = f"{GEO}/samples/GSM2560nnn"
FILES = {
    "genes.tsv.gz": f"{SERIES}/GSE96583_batch2.genes.tsv.gz",
    "cells.tsv.gz": f"{SERIES}/GSE96583_batch2.total.tsne.df.tsv.gz",
    "ctrl.mtx.gz": f"{SAMPLES}/GSM2560248/suppl/GSM2560248_2.1.mtx.gz",
    "stim.mtx.gz": f"{SAMPLES}/GSM2560249/suppl/GSM2560249_2.2.mtx.gz",
    "ctrl_barcodes.tsv.gz": f"{SAMPLES}/GSM2560248/suppl/GSM2560248_barcodes.tsv.gz",
    "stim_barcodes.tsv.gz": f"{SAMPLES}/GSM2560249/suppl/GSM2560249_barcodes.tsv.gz",
}

# Canonical PBMC markers, chosen before looking at the published labels
MARKERS = {
    "B": ["CD79A", "MS4A1", "CD79B", "BANK1"],
    "CD4 T": ["CD3D", "CD3E", "IL7R", "CD4", "LEF1"],
    "CD8 T": ["CD3D", "CD3E", "CD8A", "CD8B", "GZMK"],
    "NK": ["GNLY", "KLRD1", "KLRF1", "NCAM1", "FGFBP2"],
    "CD14 mono": ["CD14", "LYZ", "S100A8", "S100A9", "VCAN"],
    "CD16 mono": ["FCGR3A", "MS4A7", "VMO1", "CDKN1C"],
    "Dendritic": ["FCER1A", "CD1C", "CLEC10A", "HLA-DQA1"],
    "Megakaryocyte": ["PPBP", "PF4", "GNG11", "ITGA2B"],
}

PUBLISHED_NAMES = {
    "B cells": "B",
    "CD4 T cells": "CD4 T",
    "CD8 T cells": "CD8 T",
    "NK cells": "NK",
    "CD14+ Monocytes": "CD14 mono",
    "FCGR3A+ Monocytes": "CD16 mono",
    "Dendritic cells": "Dendritic",
    "Megakaryocytes": "Megakaryocyte",
}
