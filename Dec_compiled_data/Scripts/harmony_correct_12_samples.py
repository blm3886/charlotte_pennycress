#!/usr/bin/env python
"""
Harmony batch correction of the 12 pennycress libraries (HPIv3 / Helixer counts).

Input  (read only, never changed):
    Compiled_Counts_Table/pennycress_12libraries_HPIv3_counts.h5ad
Output (new file, same folder):
    Compiled_Counts_Table/pennycress_12libraries_HPIv3_harmony.h5ad
        X / layers['counts']   raw UMI counts (unchanged; Harmony never touches counts)
        layers['lognorm']      normalize_total(1e4) + log1p (unchanged)
        obsm['X_pca']          PCA before correction
        obsm['X_pca_harmony']  PCA after Harmony, batch = sample
        obsm['X_umap']         UMAP built on X_pca_harmony
        obsm['X_umap_uncorrected']  UMAP built on X_pca (for comparison)
        obs['leiden_harmony']  Leiden clusters on the Harmony graph
        obs['mixing_uncorrected'], obs['mixing_harmony']  per-cell sample-mixing score
Figure:
    Figures/harmony_before_after.png

Harmony corrects the low-dimensional embedding (PCA), not the gene counts. Use
X_pca_harmony / X_umap / leiden_harmony for clustering and plots; keep using raw
counts with sample as a covariate for differential expression.

Usage:
    /data1/bfernando/miniconda3/envs/res-env/bin/python harmony_correct_12_samples.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.neighbors import NearestNeighbors

# ----------------------------------------------------------------- settings
BASE = Path("/data2/bfernando/charlotte_pennycress/Dec_compiled_data")
IN_FILE = BASE / "Compiled_Counts_Table" / "pennycress_12libraries_HPIv3_counts.h5ad"
OUT_FILE = BASE / "Compiled_Counts_Table" / "pennycress_12libraries_HPIv3_harmony.h5ad"
FIG_DIR = BASE / "Figures"

BATCH_KEY = "sample"
N_TOP_GENES = 2000
N_PCS = 50
N_NEIGHBORS = 15
LEIDEN_RES = 1.0
MIX_K = 30           # neighbours used for the mixing score
SEED = 0
# --------------------------------------------------------------------------

assert IN_FILE != OUT_FILE
FIG_DIR.mkdir(parents=True, exist_ok=True)
samples = [f"sample{i}" for i in range(1, 13)]


def mixing_score(emb, batches, k=MIX_K):
    """Entropy of batch labels among each cell's k neighbours, divided by the
    entropy of the overall batch make-up. 1 = ideal mixing, 0 = one batch only."""
    idx = NearestNeighbors(n_neighbors=k + 1).fit(emb).kneighbors(emb, return_distance=False)[:, 1:]
    codes = pd.Categorical(batches, categories=samples).codes
    nb = codes[idx]
    p = np.stack([(nb == j).mean(1) for j in range(len(samples))], axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        h = -np.nansum(np.where(p > 0, p * np.log(p), 0), axis=1)
    g = np.bincount(codes, minlength=len(samples)) / len(codes)
    return h / -(g * np.log(g)).sum()


# 1. load; analysis runs on the stored log-normalised layer
adata = sc.read_h5ad(IN_FILE)
adata.X = adata.layers["lognorm"].copy()
adata.obs[BATCH_KEY] = adata.obs[BATCH_KEY].astype("category").cat.reorder_categories(samples)
print(adata)

# 2. HVGs and PCA (uncorrected)
sc.pp.highly_variable_genes(adata, n_top_genes=N_TOP_GENES, flavor="seurat_v3",
                            layer="counts", batch_key=BATCH_KEY)
sc.pp.pca(adata, n_comps=N_PCS, mask_var="highly_variable", random_state=SEED)

# 3. uncorrected UMAP, kept for comparison
sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, use_rep="X_pca", random_state=SEED)
sc.tl.umap(adata, random_state=SEED)
adata.obsm["X_umap_uncorrected"] = adata.obsm["X_umap"].copy()

# 4. Harmony on the PCA, batch = sample
sc.external.pp.harmony_integrate(adata, key=BATCH_KEY, basis="X_pca",
                                 adjusted_basis="X_pca_harmony", random_state=SEED)

# 5. graph, UMAP and clusters on the corrected embedding
sc.pp.neighbors(adata, n_neighbors=N_NEIGHBORS, use_rep="X_pca_harmony", random_state=SEED)
sc.tl.umap(adata, random_state=SEED)
sc.tl.leiden(adata, resolution=LEIDEN_RES, random_state=SEED, flavor="leidenalg",
             key_added="leiden_harmony")

# 6. mixing score before vs after
adata.obs["mixing_uncorrected"] = mixing_score(adata.obsm["X_pca"], adata.obs[BATCH_KEY])
adata.obs["mixing_harmony"] = mixing_score(adata.obsm["X_pca_harmony"], adata.obs[BATCH_KEY])
summary = adata.obs.groupby(BATCH_KEY, observed=True)[["mixing_uncorrected", "mixing_harmony"]].median().round(3)
print("\nMedian sample-mixing score (1 = ideal)")
print(f"  uncorrected: {adata.obs['mixing_uncorrected'].median():.3f}")
print(f"  harmony:     {adata.obs['mixing_harmony'].median():.3f}")
print(summary)

# 7. before / after figure
cmap = plt.get_cmap("tab20")
colors = {s: cmap(i) for i, s in enumerate(samples)}
c = [colors[s] for s in adata.obs[BATCH_KEY].astype(str)]
order = np.random.default_rng(SEED).permutation(adata.n_obs)
fig, ax = plt.subplots(2, 2, figsize=(15, 13))
for row, (key, mix, name) in enumerate([("X_umap_uncorrected", "mixing_uncorrected", "Uncorrected PCA"),
                                        ("X_umap", "mixing_harmony", "Harmony (batch = sample)")]):
    U = adata.obsm[key]
    a = ax[row, 0]
    a.scatter(U[order, 0], U[order, 1], s=0.5, c=[c[i] for i in order], rasterized=True)
    for s in samples:
        a.scatter([], [], color=colors[s], s=25, label=s)
    a.legend(ncol=2, fontsize=8, frameon=False, loc="lower left")
    a.set_title(f"{name}: UMAP by sample")
    a = ax[row, 1]
    sca = a.scatter(U[order, 0], U[order, 1], s=0.5, c=adata.obs[mix].values[order],
                    cmap="viridis", vmin=0, vmax=1, rasterized=True)
    plt.colorbar(sca, ax=a, fraction=0.04, label="sample-mixing score (1 = ideal)")
    a.set_title(f"{name}: local mixing (k={MIX_K}), median {adata.obs[mix].median():.2f}")
for a in ax.flat:
    a.set_xticks([]); a.set_yticks([])
fig.suptitle("Pennycress 12 libraries (HPIv3): before vs after Harmony", fontsize=14)
fig.tight_layout()
fig.savefig(FIG_DIR / "harmony_before_after.png", dpi=130)
plt.close(fig)

fig = sc.pl.umap(adata, color="leiden_harmony", legend_loc="on data", size=4, frameon=False,
                 title=f"Harmony: Leiden clusters (resolution {LEIDEN_RES})", return_fig=True)
fig.savefig(FIG_DIR / "umap_harmony_by_leiden.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# 8. save: put raw counts back in X, record settings
adata.X = adata.layers["counts"].copy()
adata.uns["harmony_settings"] = dict(batch_key=BATCH_KEY, n_top_genes=N_TOP_GENES, n_pcs=N_PCS,
                                     n_neighbors=N_NEIGHBORS, leiden_resolution=LEIDEN_RES,
                                     seed=SEED, input=str(IN_FILE))
adata.uns["description"] = (str(adata.uns.get("description", "")) +
                            " Harmony (batch=sample) on 50-PC PCA of 2000 HVGs: obsm X_pca_harmony;"
                            " X_umap and leiden_harmony built on it; X_umap_uncorrected for comparison.")
adata.write_h5ad(OUT_FILE, compression="gzip")
print(f"\nSaved {OUT_FILE}")
print(f"Figures in {FIG_DIR}: harmony_before_after.png, umap_harmony_by_leiden.png")
