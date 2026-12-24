"""Download GSE96583 (batch 2) and remove doublets and low-quality cells."""

import json
import urllib.request

import anndata as ad
import gseapy
import numpy as np
import pandas as pd
import scanpy as sc
from joblib import Parallel, delayed
from scipy.io import mmread
from scipy.stats import median_abs_deviation

from ifn.config import DATA, FILES, MAX_MADS, MIN_GENES, RAW, RESULTS, SEED

RAW.mkdir(parents=True, exist_ok=True)
RESULTS.mkdir(exist_ok=True)

for name, url in FILES.items():
    path = RAW / name
    if not path.exists():
        partial = path.with_name(path.name + ".part")
        urllib.request.urlretrieve(url, partial)
        partial.rename(path)

hallmark_path = RAW / "hallmark_interferon.json"
if not hallmark_path.exists():
    library = gseapy.get_library("MSigDB_Hallmark_2020", organism="Human")
    hallmark_path.write_text(json.dumps({k: v for k, v in library.items() if "Interferon" in k}))

genes = pd.read_csv(RAW / "genes.tsv.gz", sep="\t", header=None, names=["ensembl", "symbol"])
cells = pd.read_csv(RAW / "cells.tsv.gz", sep="\t")


def load(condition):
    counts = mmread(RAW / f"{condition}.mtx.gz", spmatrix=True).T.tocsr().astype(np.int32)
    barcodes = pd.read_csv(RAW / f"{condition}_barcodes.tsv.gz", header=None)[0]
    obs = cells[cells["stim"] == condition]
    # The published table has no shared cell ID, so check that the order is the same
    if not (barcodes.str[:14].values == obs.index.str[:14].values).all():
        raise ValueError(f"{condition}: barcodes and cell table are in a different order")
    obs = pd.DataFrame(
        {
            "donor": "P" + obs["ind"].astype(str).values,
            "condition": condition,
            "published_type": obs["cell"].values,
            "genotype_call": obs["multiplets"].values,
        },
        index=condition + "_" + barcodes.values,
    )
    var = genes.set_index("ensembl")
    return ad.AnnData(counts, obs=obs, var=var)


adata = ad.concat([load("ctrl"), load("stim")], merge="same")
adata.var["mt"] = adata.var["symbol"].str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, inplace=True)


# Doublets of two donors are known from genotypes. Scrublet looks for the rest.
def find_doublets(condition):
    part = adata[adata.obs["condition"] == condition].copy()
    sc.pp.scrublet(part, random_state=SEED)
    return part.obs["predicted_doublet"]


calls = Parallel(n_jobs=2)(delayed(find_doublets)(c) for c in ["ctrl", "stim"])
adata.obs["predicted_doublet"] = pd.concat(calls)[adata.obs_names].astype(bool)

steps = {"loaded": adata.n_obs}
known_doublet = adata.obs["genotype_call"] == "doublet"
known_singlet = adata.obs["genotype_call"] == "singlet"
flagged = adata.obs["predicted_doublet"]
steps["scrublet_flagged_of_genotype_doublets"] = float(flagged[known_doublet].mean())
steps["scrublet_flagged_of_genotype_singlets"] = float(flagged[known_singlet].mean())

adata = adata[known_singlet].copy()
steps["genotype_singlets"] = adata.n_obs
adata = adata[~adata.obs["predicted_doublet"]].copy()
steps["after_scrublet"] = adata.n_obs

keep = adata.obs["n_genes_by_counts"] >= MIN_GENES
for metric in ["log1p_total_counts", "log1p_n_genes_by_counts"]:
    x = adata.obs[metric]
    keep &= (x - x.median()).abs() <= MAX_MADS * median_abs_deviation(x)
adata = adata[keep].copy()
steps["after_quality_filter"] = adata.n_obs

sc.pp.filter_genes(adata, min_cells=10)
steps["genes"] = adata.n_vars
steps["mitochondrial_genes"] = int(adata.var["mt"].sum())

pd.Series(steps, name="value").rename_axis("step").to_csv(RESULTS / "filtering.csv")
adata.write_h5ad(DATA / "filtered.h5ad", compression="gzip")
print(pd.Series(steps).to_string())
print(adata.obs.groupby(["donor", "condition"], observed=True).size().unstack())
