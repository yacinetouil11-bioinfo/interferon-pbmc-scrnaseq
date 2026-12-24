"""Donor-level statistics for single-cell data."""

from itertools import combinations

import numpy as np
import pandas as pd
from scipy import sparse, stats


def pseudobulk(counts, obs, by, min_cells=10):
    """Sum counts over cells that share the same values in `by`.

    Groups with fewer than `min_cells` cells are dropped. Returns a samples x genes
    array and a table describing the samples.
    """
    codes = obs.groupby(by, observed=True, sort=True).ngroup().to_numpy()
    n_groups = codes.max() + 1
    indicator = sparse.csr_matrix(
        (np.ones(len(codes), dtype=np.int64), (codes, np.arange(len(codes)))),
        shape=(n_groups, len(codes)),
    )
    summed = indicator @ counts
    summed = summed.toarray() if sparse.issparse(summed) else np.asarray(summed)
    samples = obs.assign(code=codes).drop_duplicates("code").sort_values("code")[by]
    samples = samples.reset_index(drop=True)
    samples["n_cells"] = np.bincount(codes, minlength=n_groups)
    keep = (samples["n_cells"] >= min_cells).to_numpy()
    return summed[keep].astype(int), samples[keep].reset_index(drop=True)


def complete_pairs(samples, donor="donor", condition="condition"):
    """True for samples whose donor is present in both conditions."""
    return samples.groupby(donor, observed=True)[condition].transform("nunique") == 2


def expressed(counts, min_count=10, min_samples=4):
    return (counts >= min_count).sum(axis=0) >= min_samples


def bh(pvalues):
    """Benjamini-Hochberg adjustment that leaves missing values missing."""
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    out[ok] = stats.false_discovery_control(p[ok], method="bh")
    return out


def balanced_splits(donors):
    """All ways to divide the donors into two equal groups, each counted once."""
    donors = sorted(donors)
    if len(donors) % 2:
        raise ValueError("Needs an even number of donors")
    first, rest = donors[0], donors[1:]
    return [{first, *others} for others in combinations(rest, len(donors) // 2 - 1)]


def deseq(counts, samples, genes, design, contrast):
    """Run DESeq2 (PyDESeq2) and return one row per gene."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats

    names = [f"s{i}" for i in range(len(samples))]
    inference = DefaultInference(n_cpus=1)
    dds = DeseqDataSet(
        counts=pd.DataFrame(counts, index=names, columns=genes),
        metadata=samples.set_axis(names).astype({c: str for c in samples.columns}),
        design=design,
        inference=inference,
        quiet=True,
    )
    dds.deseq2()
    result = DeseqStats(dds, contrast=contrast, inference=inference, quiet=True)
    result.summary()
    return result.results_df.rename(columns={"baseMean": "base_mean", "log2FoldChange": "lfc", "lfcSE": "se"})


def donor_lfc(counts, samples, reference="ctrl", prior=1.0):
    """log2 fold change per donor, from counts per million. Donors x genes.

    Each donor is centred on its median gene. Otherwise strong induction of a few genes
    lowers the counts per million of all the others.
    """
    cpm = (counts + prior) / (counts.sum(axis=1, keepdims=True) + prior) * 1e6
    logged = pd.DataFrame(np.log2(cpm)).groupby([samples["donor"], samples["condition"]]).first()
    other = [c for c in samples["condition"].unique() if c != reference]
    lfc = logged.xs(other[0], level=1) - logged.xs(reference, level=1)
    return lfc.sub(lfc.median(axis=1), axis=0)


def leakage(cpm, source, markers):
    """Share of `source` RNA seen in each cell type, from genes only `source` should express.

    `cpm` is a cell types x genes table. Free RNA from lysed cells ends up in every droplet,
    so marker genes of the source appear at a low level in other cell types.
    """
    return cpm[markers].sum(axis=1) / cpm.loc[source, markers].sum()


def explained_by_leakage(cpm, source, share, factor=3.0):
    """True where expression is below `factor` times the level expected from leakage alone."""
    expected = np.outer(share, cpm.loc[source])
    explained = cpm.le(factor * expected)
    explained.loc[source] = False
    return explained
