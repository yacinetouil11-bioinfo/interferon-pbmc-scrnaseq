import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from ifn.stats import (
    balanced_splits,
    bh,
    complete_pairs,
    donor_lfc,
    explained_by_leakage,
    leakage,
    pseudobulk,
)


def test_pseudobulk_sums_cells_and_drops_small_groups():
    counts = sparse.csr_matrix([[1, 0], [2, 5], [4, 4], [7, 7]])
    obs = pd.DataFrame({"donor": ["b", "a", "b", "c"], "condition": ["ctrl"] * 4})
    bulk, samples = pseudobulk(counts, obs, ["donor", "condition"], min_cells=1)
    assert samples["donor"].tolist() == ["a", "b", "c"]
    assert bulk.tolist() == [[2, 5], [5, 4], [7, 7]]

    bulk, samples = pseudobulk(counts, obs, ["donor", "condition"], min_cells=2)
    assert samples["donor"].tolist() == ["b"]
    assert bulk.tolist() == [[5, 4]]


def test_complete_pairs():
    samples = pd.DataFrame({"donor": ["a", "a", "b"], "condition": ["ctrl", "stim", "ctrl"]})
    assert complete_pairs(samples).tolist() == [True, True, False]


def test_balanced_splits_are_counted_once():
    splits = balanced_splits(list("abcdefgh"))
    assert len(splits) == 35
    assert all(len(s) == 4 for s in splits)
    everyone = set("abcdefgh")
    assert not any((everyone - s) in splits for s in splits)
    with pytest.raises(ValueError):
        balanced_splits(["a", "b", "c"])


def test_bh_ignores_missing_values():
    adjusted = bh([0.01, np.nan, 0.04])
    assert np.isnan(adjusted[1])
    np.testing.assert_allclose(adjusted[[0, 2]], [0.02, 0.04])


def test_donor_lfc_is_not_shifted_by_one_strong_gene():
    samples = pd.DataFrame({"donor": ["a", "a"], "condition": ["ctrl", "stim"]})
    lfc = donor_lfc(np.array([[100, 100, 200, 300], [800, 100, 200, 300]]), samples, prior=0)
    np.testing.assert_allclose(lfc.loc["a"], [3, 0, 0, 0], atol=1e-12)


def test_leakage_flags_only_what_it_can_explain():
    cpm = pd.DataFrame(
        {"marker": [1000.0, 10.0], "leaked": [5000.0, 60.0], "real": [500.0, 400.0]},
        index=["mono", "t"],
    )
    share = leakage(cpm, "mono", ["marker"])
    assert share["t"] == pytest.approx(0.01)
    flag = explained_by_leakage(cpm, "mono", share)
    assert flag.loc["t"].to_dict() == {"marker": True, "leaked": True, "real": False}
    assert not flag.loc["mono"].any()
