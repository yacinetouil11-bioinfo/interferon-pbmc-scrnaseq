# Interferon response of human immune cells, by cell type

Single-cell RNA-seq of blood immune cells from 8 lupus patients, with and without 6 hours of interferon-beta (IFN-β). The analysis asks which genes respond in every cell type and which responses differ, and it tests between patients, not between cells.

87 genes respond in all seven cell types tested ([table](results/shared_response.csv), [report](report/report.pdf)).

![Response per cell type](figures/03_response.png)

## Results

- After quality control there are 24,043 cells. Cell types were assigned from marker genes and match the published label for 90% of cells.
- CD14 monocytes respond most: 844 up and 578 down by more than two-fold. CD4 T cells: 337 up and 86 down.
- 87 genes respond in every cell type tested. 61% of them are in the MSigDB Hallmark interferon sets, against 3% of all tested genes.
- 606 genes respond differently in CD14 monocytes and CD4 T cells.
- `CXCL10`, `CCL8` and `CCL2` also looked shared, but about 0.7% of monocyte RNA is found in lymphocyte droplets, which is enough to explain them. They are not counted in the 87.

### Why patients are the replicates

Cells from one person are not independent. To see what this does, untreated donors were divided into two groups of four in all 35 possible ways. Neither group was treated, so there is no treatment effect to find.

![Genes called between untreated groups](figures/02_false_positives.png)

A Wilcoxon test on cells calls a median of 136 genes in CD14 monocytes and 82 in CD4 T cells. DESeq2 on donor totals (pseudobulk) calls a median of 0 in both, and at most 47 in a single split.

## Data

[GSE96583](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583), batch 2: 29,065 cells from 8 lupus patients in two 10x runs, control and IFN-β. Donors, and doublets formed by two donors, were identified from genotypes by the original authors.

## Methods

1. Remove genotype doublets, doublets predicted by Scrublet, and low-quality cells.
2. Cluster with Leiden after Harmony integration and name the clusters from marker genes. Harmony is used for clustering only.
3. Sum counts per donor, condition and cell type, then test with PyDESeq2, with donor in the model.
4. Estimate monocyte RNA leakage from genes that only myeloid cells express, and flag shared genes it could explain.
5. Compare monocytes with CD4 T cells using a paired test on the fold change of each donor.

Step 3 was repeated with the published cell labels. Fold changes correlate at 0.97 or higher in every cell type.

## Usage

Python 3.12, 5 to 10 minutes on a laptop.

```bash
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python run_all.py
pytest
```

The statistics are in `ifn/stats.py`, settings in `ifn/config.py`, and `scripts/` run in number order.

## Limitations

- All control cells are in one 10x run and all treated cells in the other, so a technical difference between runs cannot be separated from the treatment.
- All donors have lupus, a disease with a raised interferon response. Healthy donors may respond differently.
- Cell types with more cells give more power, so the number of genes per cell type is not a pure measure of response strength.
- Scrublet flagged only 23% of the known genotype doublets. Some doublets formed by two cells of the same donor will remain.
- CD8 T and NK cells are hard to separate here: 34% of published CD8 T cells are labelled NK in this analysis.
- The count tables contain no mitochondrial genes, so that quality check was not possible.
- The leakage estimate is an average. It flags genes that could be explained by leakage and does not correct the counts.

## References

- Kang HM et al. 2018, *Nat Biotechnol* 36(1):89-94, [doi:10.1038/nbt.4042](https://doi.org/10.1038/nbt.4042) (data)
- Squair JW et al. 2021, *Nat Commun* 12:5692, [doi:10.1038/s41467-021-25960-2](https://doi.org/10.1038/s41467-021-25960-2) (false discoveries in single-cell tests)
- Zimmerman KD et al. 2021, *Nat Commun* 12:738, [doi:10.1038/s41467-021-21038-1](https://doi.org/10.1038/s41467-021-21038-1) (cells are not independent replicates)

Code: MIT licence.
