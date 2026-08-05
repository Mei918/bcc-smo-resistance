"""Core analyses behind the manuscript's quantitative claims.

The manuscript reports a SG_1-EXCLUDED primary analysis: differential
expression is computed with pydeseq2 (a Python implementation of the DESeq2
negative-binomial model) on the SG_2/SG_3 (n = 2) resistant group, and
functional enrichment is computed with GSEApy/Enrichr. A single
false-discovery-rate threshold (padj < 0.05, |log2FC| >= 1) is applied to
all differential-expression, enrichment, and reversibility analyses.
"""

import numpy as np
import pandas as pd
from scipy.stats import pearsonr
from sklearn.decomposition import PCA

from data_io import (ALL_SAMPLES, GROUP_MEMBERS, GROUPS, SAMPLES,
                     load_count_matrix, load_fpkm_samples)

# Single FDR-controlled threshold used throughout the manuscript.
PADJ = 0.05
LFC = 1.0
# Backwards-compatible aliases (reversibility used these names historically).
REV_PADJ = PADJ
REV_LFC = LFC


def run_deseq(root, test, ref, members=None):
    """DESeq2 (pydeseq2) differential expression for one contrast.

    ``test``/``ref`` are group codes ('NT','DM','SG','RY'). By default the
    SG_1-excluded ``GROUP_MEMBERS`` mapping is used. Returns a results frame
    indexed by gene_id with a ``gene_name`` column added.
    """
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    from pydeseq2.default_inference import DefaultInference

    members = members or GROUP_MEMBERS
    cols = members[ref] + members[test]
    mat, name_map = load_count_matrix(root, samples=cols)
    meta = pd.DataFrame(
        {"condition": [ref] * len(members[ref]) + [test] * len(members[test])},
        index=cols)
    inf = DefaultInference(n_cpus=1)   # single-threaded: joblib multiprocessing
                                       # is restricted in sandboxed environments
    dds = DeseqDataSet(counts=mat.T, metadata=meta, design_factors="condition",
                       ref_level=["condition", ref], inference=inf, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", test, ref], inference=inf,
                    quiet=True)
    st.summary()
    res = st.results_df.copy()
    res["gene_name"] = name_map.reindex(res.index).values
    return res


def deg_counts(res, padj=PADJ, lfc=LFC):
    """(total, up, down) DEGs at padj < cutoff and |log2FC| >= lfc."""
    d = res.dropna(subset=["padj"])
    up = int(((d["padj"] < padj) & (d["log2FoldChange"] >= lfc)).sum())
    dn = int(((d["padj"] < padj) & (d["log2FoldChange"] <= -lfc)).sum())
    return up + dn, up, dn


def sig_gene_names(res, direction, padj=PADJ, lfc=LFC):
    """Gene symbols of significant up/down genes for enrichment input."""
    d = res.dropna(subset=["padj"])
    if direction == "up":
        m = (d["padj"] < padj) & (d["log2FoldChange"] >= lfc)
    else:
        m = (d["padj"] < padj) & (d["log2FoldChange"] <= -lfc)
    return d.loc[m, "gene_name"].dropna().astype(str).tolist()


def enrich(gene_list, libraries=("GO_Biological_Process_2021",
                                 "KEGG_2019_Mouse")):
    """GSEApy/Enrichr over-representation analysis (mouse).

    Returns the results frame sorted by adjusted p-value, or an empty frame
    if fewer than five genes are supplied.
    """
    import gseapy as gp
    if len(gene_list) < 5:
        return pd.DataFrame()
    res = gp.enrichr(gene_list=gene_list, gene_sets=list(libraries),
                     organism="mouse", outdir=None)
    return res.results.sort_values("Adjusted P-value")


def sg1_diagnostics(root):
    """Quality-control diagnostics that justify excluding SG_1.

    Returns a dict with per-sample library sizes and the within-SG pairwise
    correlations of log2 FPKM (SG_1 vs SG_2/SG_3 versus SG_2 vs SG_3).
    """
    mat, _ = load_count_matrix(root, samples=ALL_SAMPLES)
    lib = (mat.sum() / 1e6).round(1).to_dict()          # million reads
    fpkm = load_fpkm_samples(root)
    expr = (fpkm[ALL_SAMPLES] > 1).sum(axis=1) >= 3
    L = np.log2(fpkm.loc[expr, ALL_SAMPLES].to_numpy() + 1)
    corr = pd.DataFrame(np.corrcoef(L.T), index=ALL_SAMPLES, columns=ALL_SAMPLES)
    return {
        "library_size_M": lib,
        "sg1_vs_sg2": round(float(corr.loc["SG_1", "SG_2"]), 3),
        "sg1_vs_sg3": round(float(corr.loc["SG_1", "SG_3"]), 3),
        "sg2_vs_sg3": round(float(corr.loc["SG_2", "SG_3"]), 3),
        "corr_matrix": corr,
    }


def sg1_sensitivity(root):
    """Compare SG-vs-NT with vs without SG_1 (the inclusion sensitivity test).

    Returns a summary dict: DEG counts for each design, the all-gene log2FC
    correlation, and the sign-agreement among union-significant genes.
    """
    members_incl = dict(GROUP_MEMBERS, SG=["SG_1", "SG_2", "SG_3"])
    res_excl = run_deseq(root, "SG", "NT")                       # n = 2 (primary)
    res_incl = run_deseq(root, "SG", "NT", members=members_incl)  # n = 3
    a = (res_excl.dropna(subset=["padj"])[["log2FoldChange", "padj"]]
         .rename(columns={"log2FoldChange": "lfc_excl", "padj": "padj_excl"}))
    b = (res_incl.dropna(subset=["padj"])[["log2FoldChange", "padj"]]
         .rename(columns={"log2FoldChange": "lfc_incl", "padj": "padj_incl"}))
    m = a.join(b, how="inner")
    r, _ = pearsonr(m["lfc_excl"], m["lfc_incl"])
    union = m[(m["padj_excl"] < PADJ) | (m["padj_incl"] < PADJ)]
    sign_agree = float((np.sign(union["lfc_excl"]) ==
                        np.sign(union["lfc_incl"])).mean())
    return {
        "n2_excluded": deg_counts(res_excl),
        "n3_included": deg_counts(res_incl),
        "lfc_correlation": round(float(r), 3),
        "sign_agreement_pct": round(100 * sign_agree, 1),
        "res_excl": res_excl,
        "res_incl": res_incl,
    }


def run_pca(root, n_top_var=2000, n_components=2, samples=None):
    """PCA on log2(FPKM+1) of the most variable genes.

    Defaults to ALL twelve samples (including SG_1): the PCA is an
    unsupervised quality-control overview, and showing all samples is what
    reveals SG_1 as an outlier and the RY return-to-baseline. Pass
    ``samples=SAMPLES`` to restrict to the SG_1-excluded set.

    Returns (scores, explained_variance_pct, groups).
    """
    if samples is None:
        samples = ALL_SAMPLES
    groups = [s.split("_")[0] for s in samples]
    fpkm = load_fpkm_samples(root)
    mat = np.log2(fpkm[samples].to_numpy() + 1)
    top = np.argsort(mat.var(axis=1))[-n_top_var:]
    X = mat[top].T
    X = X - X.mean(axis=0)
    pca = PCA(n_components=n_components).fit(X)
    return pca.transform(X), pca.explained_variance_ratio_ * 100, groups


def reversibility(res_sg, res_ry, padj=PADJ, lfc=LFC):
    """Quantify how the resistance signature behaves after drug washout.

    Operates on the SG_1-excluded pydeseq2 result frames (as produced by
    :func:`run_deseq`), both indexed by gene_id. Genes in the SG-vs-NT
    signature (padj < cutoff, |log2FC| >= lfc) are followed into RY vs NT.

    Reported metrics (matching the manuscript):
      * pct_lost_significance  -- fraction no longer significant in RY
      * pct_same_sign_reduced  -- same direction, smaller magnitude in RY
      * pct_direction_flip     -- reversed sign in RY (overshoot)
      * pearson_r              -- SG-vs-RY log2FC correlation over the signature

    Returns (per_gene_frame, summary_dict).
    """
    sg = (res_sg.dropna(subset=["padj"])[["gene_name", "log2FoldChange", "padj"]]
          .rename(columns={"log2FoldChange": "lfc_SGvsNT", "padj": "padj_SGvsNT"}))
    ry = (res_ry.dropna(subset=["padj"])[["log2FoldChange", "padj"]]
          .rename(columns={"log2FoldChange": "lfc_RYvsNT", "padj": "padj_RYvsNT"}))
    merged = sg.join(ry, how="inner")

    sig = merged[(merged["padj_SGvsNT"] < padj)
                 & (merged["lfc_SGvsNT"].abs() >= lfc)].copy()

    same_sign = np.sign(sig["lfc_RYvsNT"]) == np.sign(sig["lfc_SGvsNT"])
    reduced = sig["lfc_RYvsNT"].abs() < sig["lfc_SGvsNT"].abs()
    sig["lost_significance"] = sig["padj_RYvsNT"] >= padj
    sig["same_sign_reduced"] = same_sign & reduced
    sig["direction_flip"] = ~same_sign
    r, p = pearsonr(sig["lfc_SGvsNT"], sig["lfc_RYvsNT"])

    summary = {
        "n_signature_genes": int(len(sig)),
        "pct_lost_significance": round(100 * sig["lost_significance"].mean(), 1),
        "pct_same_sign_reduced": round(100 * sig["same_sign_reduced"].mean(), 1),
        "pct_direction_flip": round(100 * sig["direction_flip"].mean(), 1),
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
