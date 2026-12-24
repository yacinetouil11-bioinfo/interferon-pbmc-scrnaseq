"""Interferon response per cell type, tested between donors."""

import json

import numpy as np
import pandas as pd
import scanpy as sc
from joblib import Parallel, delayed
from scipy import stats

from ifn.config import DATA, FDR, MIN_CELLS, PUBLISHED_NAMES, RAW, RESULTS
from ifn.stats import (
    bh,
    complete_pairs,
    deseq,
    donor_lfc,
    explained_by_leakage,
    expressed,
    leakage,
    pseudobulk,
)

adata = sc.read_h5ad(DATA / "annotated.h5ad")
counts = adata.layers["counts"]
symbols = adata.var["symbol"]
obs = adata.obs[["donor", "condition", "cell_type"]].astype(str)
obs["published"] = adata.obs["published_type"].astype(str).map(PUBLISHED_NAMES)


def prepare(label, name):
    cells = (obs[label] == name).to_numpy()
    bulk, samples = pseudobulk(counts[cells], obs[cells], ["donor", "condition"], MIN_CELLS)
    paired = complete_pairs(samples).to_numpy()
    return bulk[paired], samples[paired].reset_index(drop=True)


def test(label, name):
    bulk, samples = prepare(label, name)
    if samples["donor"].nunique() < 6:
        return None
    genes = expressed(bulk)
    fit = deseq(
        bulk[:, genes],
        samples[["donor", "condition"]],
        adata.var_names[genes],
        "~donor + condition",
        ["condition", "stim", "ctrl"],
    )
    fit.insert(0, "symbol", symbols[fit.index])
    fit.insert(0, "cell_type", name)
    fit["donors"] = samples["donor"].nunique()
    return fit.rename_axis("ensembl").reset_index()


jobs = [(label, name) for label in ["cell_type", "published"] for name in sorted(set(obs[label].dropna()))]
fits = Parallel(n_jobs=4)(delayed(test)(*job) for job in jobs)
ours = pd.concat(
    [f for (label, _), f in zip(jobs, fits, strict=True) if label == "cell_type" and f is not None]
)
theirs = pd.concat(
    [f for (label, _), f in zip(jobs, fits, strict=True) if label == "published" and f is not None]
)
ours["significant"] = (ours["padj"] < FDR) & (ours["lfc"].abs() > 1)

# Genes that respond in every tested cell type
types = ours["cell_type"].unique()
wide = ours.pivot(index="ensembl", columns="cell_type", values=["lfc", "significant"])
everywhere = wide["significant"].fillna(False).astype(bool).all(axis=1)
same_sign = (
    np.sign(wide["lfc"].astype(float)).abs().sum(axis=1)
    == np.sign(wide["lfc"].astype(float)).sum(axis=1).abs()
)
shared = wide["lfc"][everywhere & same_sign].astype(float)
shared.insert(0, "symbol", symbols[shared.index])
shared["mean_lfc"] = shared[list(types)].mean(axis=1)
shared = shared.sort_values("mean_lfc", ascending=False)

# RNA from lysed monocytes reaches other droplets and can look like a shared response.
# Estimate the leak from monocyte markers and flag genes it could explain.
stim = (obs["condition"] == "stim").to_numpy() & obs["cell_type"].isin(types).to_numpy()
bulk, samples = pseudobulk(counts[stim], obs[stim], ["cell_type"])
cpm = pd.DataFrame(
    bulk / bulk.sum(axis=1, keepdims=True) * 1e6, index=samples["cell_type"], columns=adata.var_names
)
markers = symbols[symbols.isin(["S100A8", "S100A9", "LYZ", "CD14", "VCAN", "FCN1"])].index
share = leakage(cpm, "CD14 mono", markers)
lymphocytes = ["B", "CD4 T", "CD8 T", "NK"]
flag = explained_by_leakage(cpm, "CD14 mono", share).loc[lymphocytes, shared.index]
shared["possible_leakage"] = flag.any(axis=0)
cpm[shared.index].T.assign(symbol=shared["symbol"], possible_leakage=shared["possible_leakage"]).to_csv(
    RESULTS / "shared_expression.csv"
)
share.rename("share_of_monocyte_rna").to_csv(RESULTS / "leakage.csv")

# Independent reference: MSigDB Hallmark interferon gene sets
hallmark = json.loads((RAW / "hallmark_interferon.json").read_text())
known = set(hallmark["Interferon Alpha Response"]) | set(hallmark["Interferon Gamma Response"])
shared["hallmark"] = shared["symbol"].isin(known)
tested = symbols[symbols.index.isin(ours["ensembl"])]
core = shared[~shared["possible_leakage"]]
pd.Series(
    {
        "shared_genes": len(shared),
        "possible_leakage": int(shared["possible_leakage"].sum()),
        "core_genes": len(core),
        "core_in_hallmark": core["hallmark"].mean(),
        "tested_in_hallmark": tested.isin(known).mean(),
    }
).rename_axis("metric").to_csv(RESULTS / "shared_summary.csv", header=["value"])

# Does the response differ between monocytes and CD4 T cells? Paired test over donors.
mono, mono_samples = prepare("cell_type", "CD14 mono")
tcell, tcell_samples = prepare("cell_type", "CD4 T")
genes = expressed(mono) & expressed(tcell)
diff = donor_lfc(mono[:, genes], mono_samples) - donor_lfc(tcell[:, genes], tcell_samples)
contrast = pd.DataFrame(
    {
        "ensembl": adata.var_names[genes],
        "symbol": symbols[genes].to_numpy(),
        "difference": diff.mean().to_numpy(),
        "pvalue": stats.ttest_1samp(diff, 0).pvalue,
    }
)
contrast["padj"] = bh(contrast["pvalue"])

# Same analysis with the published cell labels
both = ours.merge(theirs, on=["cell_type", "ensembl"], suffixes=("", "_published"))
labels = both.groupby("cell_type").apply(
    lambda d: pd.Series({"genes": len(d), "lfc_correlation": d["lfc"].corr(d["lfc_published"])}),
    include_groups=False,
)

ours.to_csv(RESULTS / "response_by_cell_type.csv.gz", index=False)
shared.to_csv(RESULTS / "shared_response.csv")
contrast.sort_values("pvalue").to_csv(RESULTS / "monocyte_vs_cd4_response.csv", index=False)
labels.to_csv(RESULTS / "label_sensitivity.csv")
summary = ours.groupby("cell_type").agg(donors=("donors", "first"), genes_tested=("ensembl", "size"))
hits = ours[ours["significant"]]
summary["up"] = hits[hits["lfc"] > 0].groupby("cell_type").size()
summary["down"] = hits[hits["lfc"] < 0].groupby("cell_type").size()
summary.fillna(0).astype(int).to_csv(RESULTS / "response_summary.csv")

print(summary)
print(labels)
print(pd.read_csv(RESULTS / "shared_summary.csv"))
different = contrast[contrast["padj"] < FDR]
print("differ between monocytes and CD4 T:", len(different))
