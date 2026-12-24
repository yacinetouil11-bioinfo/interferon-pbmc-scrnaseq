import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from adjustText import adjust_text
from matplotlib.colors import LinearSegmentedColormap

from ifn.config import DATA, FDR, FIGURES, RESULTS

FIGURES.mkdir(exist_ok=True)
INK, GREY, LIGHT = "#191919", "#666666", "#c4c4c4"
BLUE, ORANGE, RED = "#257de0", "#f47230", "#ec4647"
TYPE_COLOURS = {
    "CD4 T": "#257de0",
    "CD14 mono": "#f47230",
    "NK": "#00b894",
    "B": "#f2a600",
    "CD8 T": "#ee7fac",
    "CD16 mono": "#008a17",
    "Dendritic": "#6a4ce2",
    "Megakaryocyte": "#ec4647",
}
ORDER = ["CD14 mono", "CD16 mono", "Dendritic", "B", "CD4 T", "CD8 T", "NK"]
DIVERGING = LinearSegmentedColormap.from_list("lfc", [BLUE, "#efefef", RED])
SEQUENTIAL = LinearSegmentedColormap.from_list("share", ["#f7f9fc", "#84b9f3", "#0f4a96"])

plt.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 9.5,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": LIGHT,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "xtick.color": GREY,
        "ytick.color": GREY,
        "legend.frameon": False,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
    }
)


def heatmap(ax, table, cmap, vmin, vmax, fmt, dark):
    image = ax.imshow(table, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    for (i, j), value in np.ndenumerate(table.to_numpy()):
        ax.text(j, i, fmt(value), ha="center", va="center", fontsize=8, color="white" if dark(value) else INK)
    ax.set_xticks(range(table.shape[1]), table.columns, rotation=35, ha="right")
    ax.set_yticks(range(table.shape[0]), table.index)
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    ax.set_xticks(np.arange(0.5, table.shape[1] - 1), minor=True)
    ax.set_yticks(np.arange(0.5, table.shape[0] - 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.5)
    ax.tick_params(which="minor", length=0)
    return image


# Figure 1: cell types ---------------------------------------------------------

adata = sc.read_h5ad(DATA / "annotated.h5ad")
rng = np.random.default_rng(0)
shuffled = rng.permutation(adata.n_obs)
umap = adata.obsm["X_umap"][shuffled]
types = adata.obs["cell_type"].astype(str).to_numpy()[shuffled]

fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.8), width_ratios=[1.1, 1])
left.scatter(*umap.T, s=1.5, c=[TYPE_COLOURS[t] for t in types], linewidths=0, rasterized=True)
for name in TYPE_COLOURS:
    x, y = np.median(umap[types == name], axis=0)
    left.text(
        x, y, name, ha="center", va="center", fontweight="bold", fontsize=9,
        bbox={"boxstyle": "round,pad=0.2", "fc": "white", "ec": "none", "alpha": 0.8},
    )  # fmt: skip
left.set(title=f"{adata.n_obs:,} cells from 8 donors", xlabel="UMAP 1", ylabel="UMAP 2", xticks=[], yticks=[])

confusion = pd.read_csv(RESULTS / "published_vs_ours.csv", index_col=0)
names = [*ORDER, "Megakaryocyte"]
confusion = confusion.reindex(index=names, columns=names).fillna(0)
percent = 100 * confusion.div(confusion.sum(axis=1), axis=0)
heatmap(right, percent, SEQUENTIAL, 0, 100, lambda v: f"{v:.0f}" if v >= 0.5 else "", lambda v: v > 55)
agreement = pd.read_csv(RESULTS / "annotation_agreement.csv", index_col=0)["value"]
right.set(
    title=f"Agreement with published labels: {agreement['agreement']:.0%}",
    xlabel="This analysis",
    ylabel="Published label (% of row)",
)
fig.tight_layout(w_pad=3)
fig.savefig(FIGURES / "01_cell_types.png")

# Figure 2: false positives ----------------------------------------------------

splits = pd.read_csv(RESULTS / "false_positives.csv")
fig, axes = plt.subplots(1, 2, figsize=(9, 3.4), sharey=True, sharex=True)
for ax, (cell_type, table) in zip(axes, splits.groupby("cell_type"), strict=True):
    for y, (column, colour) in enumerate([("donor_level", BLUE), ("cell_level", ORANGE)]):
        jitter = rng.uniform(-0.16, 0.16, len(table))
        ax.scatter(
            table[column], y + jitter, s=30, color=colour, alpha=0.75, edgecolor="white", linewidth=0.6
        )
        median = table[column].median()
        ax.plot([median, median], [y - 0.3, y + 0.3], color=INK, linewidth=1.5)
        ax.text(median, y + 0.34, f"median {median:.0f}", ha="center" if median > 20 else "left", fontsize=9)
    ax.set(
        title={"CD14 mono": "CD14 monocytes", "CD4 T": "CD4 T cells"}[cell_type],
        xlabel="Genes called at FDR 5%",
        ylim=(-0.5, 1.6),
    )
    ax.grid(axis="x", color="#ececec", linewidth=0.6)
    ax.set_axisbelow(True)
axes[0].set_yticks([0, 1], ["Donors as\nreplicates\n(DESeq2)", "Cells as\nreplicates\n(Wilcoxon)"])
fig.suptitle(
    "Untreated donors compared with each other, 35 splits",
    x=0.02,
    ha="left",
    fontweight="bold",
    fontsize=11.5,
)
fig.tight_layout()
fig.savefig(FIGURES / "02_false_positives.png")

# Figure 3: response per cell type ---------------------------------------------

summary = pd.read_csv(RESULTS / "response_summary.csv", index_col=0).loc[ORDER[::-1]]
shared = pd.read_csv(RESULTS / "shared_response.csv", index_col=0)
core = shared[~shared["possible_leakage"]]

fig, (left, right) = plt.subplots(1, 2, figsize=(11, 6.4), width_ratios=[1, 1.15])
left.barh(summary.index, summary["up"], color=RED, height=0.6, label="Up")
left.barh(summary.index, -summary["down"], color=BLUE, height=0.6, label="Down")
for y, (up, down) in enumerate(zip(summary["up"], summary["down"], strict=True)):
    left.text(up + 12, y, up, va="center", fontsize=9)
    left.text(-down - 12, y, down, va="center", ha="right", fontsize=9)
left.axvline(0, color=INK, linewidth=0.8)
left.set(title="Genes changed more than two-fold by IFN-β", xlabel="Number of genes", xlim=(-720, 980))
left.set_xticks([-500, 0, 500], ["500", "0", "500"])
left.tick_params(axis="y", length=0, labelcolor=INK)
left.legend(loc="lower right")

top = core.head(25).set_index("symbol")[ORDER]
image = heatmap(right, top, DIVERGING, -8, 8, lambda v: f"{v:.1f}", lambda v: abs(v) > 5)
right.set_title("Top 25 of the shared genes")
right.set_yticks(range(len(top)), top.index, style="italic")
fig.colorbar(image, ax=right, shrink=0.4, label="log2 fold change").outline.set_visible(False)
fig.tight_layout(w_pad=2)
fig.savefig(FIGURES / "03_response.png")

# Figure 4: leakage, and monocytes against CD4 T cells -------------------------

share = pd.read_csv(RESULTS / "leakage.csv", index_col=0)["share_of_monocyte_rna"]
level = pd.read_csv(RESULTS / "shared_expression.csv", index_col=0)
flagged = level["possible_leakage"]

fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.8))
left.scatter(
    level.loc[~flagged, "CD14 mono"],
    level.loc[~flagged, "CD4 T"],
    s=26,
    color=LIGHT,
    edgecolor="white",
    linewidth=0.5,
)
left.scatter(
    level.loc[flagged, "CD14 mono"],
    level.loc[flagged, "CD4 T"],
    s=42,
    color=ORANGE,
    edgecolor="white",
    linewidth=0.5,
)
line = np.geomspace(level["CD14 mono"].min(), level["CD14 mono"].max(), 2)
left.plot(line, share["CD4 T"] * line, color=GREY, linestyle="--", linewidth=1)
left.text(
    line[1],
    share["CD4 T"] * line[1] * 0.12,
    "dashed: expected\nfrom leakage alone",
    color=GREY,
    fontsize=8.5,
    ha="right",
    va="top",
)
offsets = {"CXCL10": (-7, 4), "CCL8": (-8, 3), "CCL2": (4, -14)}
for _, row in level[flagged].iterrows():
    left.annotate(
        row["symbol"], (row["CD14 mono"], row["CD4 T"]), xytext=offsets.get(row["symbol"], (-7, 4)),
        textcoords="offset points", ha="left" if row["symbol"] == "CCL2" else "right", style="italic",
    )  # fmt: skip
left.set(
    title="Expression of shared genes in two cell types",
    xlabel="Counts per million, stimulated CD14 monocytes",
    ylabel="Counts per million, stimulated CD4 T cells",
    xscale="log",
    yscale="log",
)

response = pd.read_csv(RESULTS / "response_by_cell_type.csv.gz")
response = response.pivot(index="ensembl", columns="cell_type", values="lfc")[["CD14 mono", "CD4 T"]].dropna()
contrast = pd.read_csv(RESULTS / "monocyte_vs_cd4_response.csv").set_index("ensembl")
contrast = contrast.join(response, how="inner")
differs = (contrast["padj"] < FDR) & (contrast["difference"].abs() > 1)
right.axhline(0, color=LIGHT, linewidth=0.8)
right.axvline(0, color=LIGHT, linewidth=0.8)
for mask, colour, label in [
    (~differs, LIGHT, "Similar or uncertain"),
    (differs, BLUE, "Differs (FDR 5%, over two-fold)"),
]:
    right.scatter(
        contrast.loc[mask, "CD14 mono"],
        contrast.loc[mask, "CD4 T"],
        s=9,
        color=colour,
        linewidths=0,
        label=label,
    )
right.axline((0, 0), slope=1, color=GREY, linestyle="--", linewidth=0.8)
named = contrast[
    contrast["symbol"].isin(["CXCL11", "IL1B", "CXCL8", "MX1", "ISG15", "CTSC", "SOCS1", "CD38"])
]
texts = [
    right.text(r["CD14 mono"], r["CD4 T"], r["symbol"], style="italic", fontsize=8.5)
    for _, r in named.iterrows()
]
adjust_text(texts, ax=right, arrowprops={"arrowstyle": "-", "color": GREY, "lw": 0.6})
right.set(
    title="IFN-β response in two cell types",
    xlabel="log2 fold change, CD14 monocytes",
    ylabel="log2 fold change, CD4 T cells",
)
right.legend(loc="lower right", markerscale=2, fontsize=8.5)
fig.tight_layout(w_pad=3)
fig.savefig(FIGURES / "04_leakage_and_specificity.png")
