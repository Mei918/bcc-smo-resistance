"""Core analyses behind the manuscript's quantitative claims."""

import numpy as np
import pandas as pd
from scipy.stats import pearsonr
from sklearn.decomposition import PCA

from data_io import (GROUPS, SAMPLES, load_deg_all, load_deg_full,
                     load_fpkm_samples)

# Stringency used for the reversibility analysis (NOT for the headline DEG
# counts, which come from the pipeline at nominal p <= 0.05, no FC filter).
REV_PADJ = 0.05
REV_LFC = 1.0


def run_pca(root, n_top_var=2000, n_components=2):
    """PCA on log2(FPKM+1) of the most variable genes.

    Returns (scores, explained_variance_pct, groups).
    """
    fpkm = load_fpkm_samples(root)
    mat = np.log2(fpkm[SAMPLES].to_numpy() + 1)
    top = np.argsort(mat.var(axis=1))[-n_top_var:]
    X = mat[top].T
    X = X - X.mean(axis=0)
    pca = PCA(n_components=n_components).fit(X)
    return pca.transform(X), pca.explained_variance_ratio_ * 100, GROUPS


def reversibility(root, padj=REV_PADJ, lfc=REV_LFC):
    """Quantify how much of the resistance signature reverts after washout.

    A gene significantly changed in SG vs NT is called *reverted* if, in
    RY vs NT, it is either no longer significant (padj >= cutoff) or retains
    less than half of its original fold-change magnitude.

    Returns (per_gene_frame, summary_dict).
    """
    sg = (load_deg_full(root, "SGvsNT")
          [["gene_id", "gene_name", "log2FoldChange", "padj"]]
          .rename(columns={"log2FoldChange": "lfc_SGvsNT", "padj": "padj_SGvsNT"}))
    ry = (load_deg_full(root, "RYvsNT")
          [["gene_id", "log2FoldChange", "padj"]]
          .rename(columns={"log2FoldChange": "lfc_RYvsNT", "padj": "padj_RYvsNT"}))
    merged = sg.merge(ry, on="gene_id", how="inner")

    sig = merged[(merged["padj_SGvsNT"] < padj)
                 & (merged["lfc_SGvsNT"].abs() >= lfc)].copy()

    sig["reverted"] = ((sig["padj_RYvsNT"] >= padj)
                       | (sig["lfc_RYvsNT"].abs() < 0.5 * sig["lfc_SGvsNT"].abs()))

    retained = (sig["lfc_RYvsNT"] / sig["lfc_SGvsNT"]).replace(
        [np.inf, -np.inf], np.nan).dropna()
    r, p = pearsonr(sig["lfc_SGvsNT"], sig["lfc_RYvsNT"])

    summary = {
        "n_signature_genes": int(len(sig)),
        "n_reverted": int(sig["reverted"].sum()),
        "pct_reverted": round(100 * sig["reverted"].mean(), 1),
        "median_fraction_retained": round(float(retained.median()), 3),
        "pearson_r": round(float(r), 3),
        "pearson_p": float(p),
        "padj_cutoff": padj,
        "abs_lfc_cutoff": lfc,
    }
    return sig, summary


def ppi_hub_genes(edges, top_n=15):
    """Rank genes by PPI node degree from a STRING edge list."""
    degree = pd.concat([edges["node1_name"], edges["node2_name"]]).value_counts()
    return degree.head(top_n).rename_axis("gene").reset_index(name="degree")


def top_degs(root, comparison, n=10, min_fpkm=20, biotype="protein_coding"):
    """Top up- and down-regulated genes for a comparison, expression-filtered."""
    df = load_deg_all(root, comparison)
    if biotype:
        df = df[df["gene_biotype"] == biotype]
    test, ref = comparison.split("vs")
    present = [c for c in (test, ref) if c in df.columns]
    if present and min_fpkm:
        df = df[df[present].max(axis=1) > min_fpkm]
    cols = ["gene_name", "log2FoldChange", "padj", "gene_description"]
    return (df.nlargest(n, "log2FoldChange")[cols],
            df.nsmallest(n, "log2FoldChange")[cols])
