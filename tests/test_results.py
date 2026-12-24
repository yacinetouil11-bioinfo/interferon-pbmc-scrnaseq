from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"


@pytest.fixture(scope="module")
def shared():
    return pd.read_csv(RESULTS / "shared_response.csv", index_col=0)


def test_known_interferon_genes_are_shared(shared):
    core = shared[~shared["possible_leakage"]]
    assert {"ISG15", "MX1", "IFIT1", "IFI6", "OAS1"} <= set(core["symbol"])
    assert (core.loc[core["symbol"] == "ISG15", "mean_lfc"] > 0).all()


def test_shared_genes_agree_with_the_full_table(shared):
    full = pd.read_csv(RESULTS / "response_by_cell_type.csv.gz")
    full = full[full["ensembl"].isin(shared.index)]
    assert full["significant"].all()
    assert (full.groupby("ensembl")["lfc"].agg(lambda x: np.sign(x).nunique()) == 1).all()
    assert (full.groupby("ensembl").size() == full["cell_type"].nunique()).all()


def test_readme_quotes_the_results(shared):
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    steps = pd.read_csv(RESULTS / "filtering.csv", index_col=0)["value"]
    summary = pd.read_csv(RESULTS / "shared_summary.csv", index_col=0)["value"]
    response = pd.read_csv(RESULTS / "response_summary.csv", index_col=0)
    agreement = pd.read_csv(RESULTS / "annotation_agreement.csv", index_col=0)["value"]
    splits = pd.read_csv(RESULTS / "false_positives.csv").groupby("cell_type")
    contrast = pd.read_csv(RESULTS / "monocyte_vs_cd4_response.csv")
    differs = (contrast["padj"] < 0.05) & (contrast["difference"].abs() > 1)

    expected = [
        f"{steps['after_quality_filter']:,.0f} cells",
        f"{agreement['agreement']:.0%} of cells",
        f"{summary['core_genes']:.0f} genes",
        f"{summary['core_in_hallmark']:.0%} of them",
        f"{response.loc['CD14 mono', 'up']} up and {response.loc['CD14 mono', 'down']} down",
        f"{response.loc['CD4 T', 'up']} up and {response.loc['CD4 T', 'down']} down",
        f"median of {splits['cell_level'].median()['CD14 mono']:.0f} genes",
        f"{splits['cell_level'].median()['CD4 T']:.0f} in CD4 T cells",
        f"at most {splits['donor_level'].max().max()}",
        f"{differs.sum()} genes",
    ]
    missing = [text for text in expected if text not in readme]
    assert not missing
