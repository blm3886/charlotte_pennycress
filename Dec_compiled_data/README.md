# Harmony batch correction — 12 pennycress libraries (HPIv3)

Checks whether the 12 pennycress single-cell libraries need batch correction, and
applies Harmony (batch = sample) for comparison.

## Input

`Compiled_Counts_Table/pennycress_12libraries_HPIv3_counts.h5ad` — the 12 CellRanger
10.1.0 `filtered_feature_bc_matrix.h5` files (`Ta_s1_v3` … `Ta_s12_v3`), counted
against the **Tarvense.Ta1014.HPIv3 (Helixer)** annotation and merged into one table:
32,550 cells × 30,940 genes, raw UMI counts plus a `lognorm` layer
(normalize_total 1e4 + log1p). Data files are not in git (see `.gitignore`).

## Script

[`Scripts/harmony_correct_12_samples.py`](Scripts/harmony_correct_12_samples.py)

```bash
cd Dec_compiled_data/Scripts
/data1/bfernando/miniconda3/envs/res-env/bin/python harmony_correct_12_samples.py
```

Steps:

1. 2,000 highly variable genes (`seurat_v3`, chosen across samples with `batch_key=sample`)
2. PCA, 50 components → uncorrected neighbours / UMAP (kept for comparison)
3. Harmony on the PCA, batch = `sample` → `X_pca_harmony`
4. Neighbours (k = 15), UMAP and Leiden clusters (resolution 1.0) on `X_pca_harmony`
5. Sample-mixing score for every cell, before and after correction

Output (not in git): `Compiled_Counts_Table/pennycress_12libraries_HPIv3_harmony.h5ad` —
same counts and layers as the input, plus `obsm['X_pca']`, `obsm['X_pca_harmony']`,
`obsm['X_umap']`, `obsm['X_umap_uncorrected']`, `obs['leiden_harmony']`,
`obs['mixing_uncorrected']`, `obs['mixing_harmony']`.

Harmony corrects the PCA embedding only, **not** the counts. Use the corrected
embedding for UMAP and clustering; for differential expression use raw counts with
sample as a covariate.

## The mixing score

For each cell, take its 30 nearest neighbours in PCA space and compute the Shannon
entropy of their sample labels, divided by the entropy of the whole dataset's sample
make-up.

- **1.0** — neighbours look like a random draw from all cells (ideal mixing)
- **0** — all neighbours come from the cell's own sample (strong batch effect)

Because libraries differ in size (sample1 is 18 % of cells, sample3 is 5 %), "ideal"
means matching those proportions, not equal numbers per sample. Random sampling noise
keeps even perfectly mixed data slightly below 1.

## Results

Per-sample scores (median over that sample's cells):

| Sample    | Cells  | Uncorrected | Harmony |
|-----------|-------:|------------:|--------:|
| sample1   | 5,870  | 0.833       | 0.911   |
| sample2   | 2,720  | 0.896       | 0.913   |
| sample3   | 1,579  | 0.887       | 0.914   |
| sample4   | 2,616  | 0.882       | 0.912   |
| sample5   | 2,410  | 0.887       | 0.915   |
| sample6   | 2,200  | 0.887       | 0.912   |
| sample7   | 2,042  | 0.895       | 0.913   |
| sample8   | 2,268  | 0.888       | 0.914   |
| sample9   | 2,664  | 0.888       | 0.914   |
| sample10  | 2,833  | 0.892       | 0.914   |
| sample11  | 2,749  | 0.888       | 0.915   |
| sample12  | 2,599  | 0.892       | 0.914   |
| **All cells** | **32,550** | **0.882** | **0.913** |

![Before vs after Harmony](Figures/harmony_before_after.png)

- The samples are already well mixed without correction (median 0.88); no sample forms
  its own cluster.
- sample1 had the only noticeable sample effect (0.833); Harmony brought it in line
  with the rest (0.911).
- The UMAP keeps the same overall shape after correction, so Harmony removed a small
  sample effect without merging distinct regions of the data.
