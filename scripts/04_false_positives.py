"""How many genes does each test call when there is nothing to find?

Untreated donors are divided into two groups of four, in all 35 possible ways.
No group was treated, so a gene called at FDR 5% reflects differences between people.
"""

import pandas as pd
import scanpy as sc
from joblib import Parallel, delayed

from ifn.config import DATA, FDR, MIN_CELLS, RESULTS
from ifn.stats import balanced_splits, deseq, expressed, pseudobulk

adata = sc.read_h5ad(DATA / "annotated.h5ad")
adata = adata[adata.obs["condition"] == "ctrl"]


def load(cell_type):
    cells = adata[adata.obs["cell_type"] == cell_type]
    obs = cells.obs[["donor"]].astype(str)
    bulk, samples = pseudobulk(cells.layers["counts"], obs, ["donor"], MIN_CELLS)
    genes = expressed(bulk)
    logged = sc.AnnData(cells.X[:, genes].copy(), obs=obs)
    return bulk[:, genes], samples, cells.var_names[genes], logged


def compare(cell_type, data, group):
    bulk, samples, genes, logged = data
    samples = samples.assign(group=samples["donor"].isin(group).map({True: "a", False: "b"}))
    donors = deseq(bulk, samples[["group"]], genes, "~group", ["group", "a", "b"])

    logged = logged.copy()
    logged.obs["group"] = logged.obs["donor"].isin(group).map({True: "a", False: "b"}).astype("category")
    sc.tl.rank_genes_groups(logged, "group", groups=["a"], reference="b", method="wilcoxon")
    cells = sc.get.rank_genes_groups_df(logged, "a")
    return {
        "cell_type": cell_type,
        "group_a": " ".join(sorted(group)),
        "genes": len(genes),
        "donor_level": int((donors["padj"] < FDR).sum()),
        "cell_level": int((cells["pvals_adj"] < FDR).sum()),
    }


jobs = []
for cell_type in ["CD14 mono", "CD4 T"]:
    data = load(cell_type)
    jobs += [delayed(compare)(cell_type, data, group) for group in balanced_splits(data[1]["donor"])]

table = pd.DataFrame(Parallel(n_jobs=8)(jobs))
table.to_csv(RESULTS / "false_positives.csv", index=False)
print(table.groupby("cell_type")[["genes", "donor_level", "cell_level"]].describe().T.to_string())
