"""Cluster the cells, name the clusters from marker genes, compare with the published labels."""

import warnings

import numpy as np
import pandas as pd
import scanpy as sc
import scanpy.external as sce
from sklearn.metrics import adjusted_rand_score

from ifn.config import DATA, MARKERS, PUBLISHED_NAMES, RESULTS, SEED

warnings.filterwarnings("ignore", category=FutureWarning)

adata = sc.read_h5ad(DATA / "filtered.h5ad")
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key="condition")
hvg = adata[:, adata.var["highly_variable"]].copy()
sc.pp.scale(hvg, max_value=10)
sc.tl.pca(hvg, n_comps=30, random_state=SEED)

# Harmony is used for clustering only. Expression values are not corrected.
sce.pp.harmony_integrate(hvg, ["condition", "donor"], random_state=SEED, verbose=False)
adata.obsm["X_harmony"] = hvg.obsm["X_pca_harmony"]
sc.pp.neighbors(adata, n_neighbors=15, use_rep="X_harmony", random_state=SEED)
sc.tl.umap(adata, random_state=SEED)
sc.tl.leiden(adata, resolution=1.0, random_state=SEED, flavor="igraph", n_iterations=2)

# Mean marker expression per cluster, scaled per gene so that no single gene dominates
by_symbol = adata.var.reset_index().drop_duplicates("symbol").set_index("symbol")["ensembl"]
wanted = sorted({g for genes in MARKERS.values() for g in genes})
found = [g for g in wanted if g in by_symbol.index]
expression = sc.get.obs_df(adata, keys=by_symbol[found].tolist())
expression.columns = found
means = expression.groupby(adata.obs["leiden"], observed=True).mean()
scaled = (means - means.mean()) / means.std()
scores = pd.DataFrame(
    {name: scaled[[g for g in genes if g in found]].mean(axis=1) for name, genes in MARKERS.items()}
)
adata.obs["cell_type"] = adata.obs["leiden"].map(scores.idxmax(axis=1)).astype("category")

published = adata.obs["published_type"].astype(str).map(PUBLISHED_NAMES)
known = published.notna()
agreement = (adata.obs["cell_type"].astype(str)[known] == published[known]).mean()
ari = adjusted_rand_score(published[known], adata.obs["cell_type"][known])
confusion = pd.crosstab(published[known], adata.obs["cell_type"][known])

scores.assign(cell_type=scores.idxmax(axis=1), n=adata.obs["leiden"].value_counts()).to_csv(
    RESULTS / "cluster_scores.csv"
)
confusion.to_csv(RESULTS / "published_vs_ours.csv")
pd.Series({"agreement": agreement, "adjusted_rand_index": ari}).rename_axis("metric").to_csv(
    RESULTS / "annotation_agreement.csv", header=["value"]
)
adata.write_h5ad(DATA / "annotated.h5ad", compression="gzip")

print(scores.round(2).assign(type=scores.idxmax(axis=1), n=adata.obs["leiden"].value_counts()))
print(confusion)
print(f"agreement {agreement:.3f}, ARI {ari:.3f}")
print("cells per type:", np.unique(adata.obs["cell_type"], return_counts=True))
