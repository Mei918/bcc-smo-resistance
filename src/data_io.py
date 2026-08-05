"""Loaders for the Novogene RNA-seq deliverable tree.

All ``.xls`` files in the deliverable are tab-separated TEXT, not Excel
binaries -- they must be read with ``sep='\t'``, never ``pd.read_excel``.
"""

from pathlib import Path

import numpy as np
import pandas as pd

# --- Sample / group definitions -------------------------------------------
# All twelve sequenced samples.
ALL_SAMPLES = ["NT_1", "NT_2", "NT_3",
               "DM_1", "DM_2", "DM_3",
               "SG_1", "SG_2", "SG_3",
               "RY_1", "RY_2", "RY_3"]

# SG_1 is a lower-quality, high-variance outlier (lowest library size; lowest
# within-group correlation; see analysis.sg1_diagnostics and Supplementary
# Figure S1). It is EXCLUDED from all primary analyses, so the resistant (SG)
# group is defined as SG_2 + SG_3 (n = 2). NT, DM, RY keep three replicates.
EXCLUDED_SAMPLES = ["SG_1"]
SAMPLES = [s for s in ALL_SAMPLES if s not in EXCLUDED_SAMPLES]

# Group membership for the PRIMARY (SG_1-excluded) design.
GROUP_MEMBERS = {
    "NT": ["NT_1", "NT_2", "NT_3"],
    "DM": ["DM_1", "DM_2", "DM_3"],
    "SG": ["SG_2", "SG_3"],          # SG_1 excluded
    "RY": ["RY_1", "RY_2", "RY_3"],
}
GROUPS = [g for g in ("NT", "DM", "SG", "RY") for _ in GROUP_MEMBERS[g]]

# NT is the drug-naive reference for all primary comparisons.
# Each entry is (test_group, reference_group).
COMPARISONS = [("DM", "NT"), ("SG", "NT"), ("RY", "NT"),
               ("SG", "DM"), ("RY", "DM")]
COMPARISON_NAMES = [f"{t}vs{r}" for t, r in COMPARISONS]

VS_NT = ["DMvsNT", "SGvsNT", "RYvsNT"]


def _read_tsv(path):
    return pd.read_csv(path, sep="\t")


def load_fpkm_samples(root):
    """Per-sample FPKM matrix (gene x 12 samples) with annotation columns."""
    return _read_tsv(Path(root) / "3.Quant/1.Count/gene_fpkm.xls")


def load_fpkm_group(root):
    """Group-mean FPKM (columns NT, DM, SG, RY)."""
    return _read_tsv(Path(root) / "3.Quant/1.Count/gene_fpkm_group.xls")


def load_counts(root):
    """Raw gene-level read counts (full table with annotation columns)."""
    return _read_tsv(Path(root) / "3.Quant/1.Count/gene_count.xls")


def load_count_matrix(root, samples=None):
    """Integer count matrix (gene_id index x samples) for DESeq2/pydeseq2.

    Defaults to the SG_1-excluded sample set (``SAMPLES``). Rounds the
    provider's counts to integers as required by the negative-binomial model.
    Also returns the gene_id -> gene_name mapping.
    """
    if samples is None:
        samples = SAMPLES
    gc = load_counts(root)
    mat = gc.set_index("gene_id")[samples].round().astype(int)
    name_map = gc.set_index("gene_id")["gene_name"]
    return mat, name_map


def load_diff_stat(root):
    """DEG counts per comparison, as reported by the pipeline.

    NOTE: the pipeline's own threshold for these counts is DESeq2 nominal
    p <= 0.05 with NO fold-change filter (see the `threshold` column).
    """
    return _read_tsv(Path(root) / "4.Differential/1.deglist/diff_stat.xls")


def load_deg_all(root, comparison):
    """Significant DEGs + annotation for one comparison (33 columns)."""
    p = Path(root) / f"4.Differential/1.deglist/{comparison}/{comparison}_deg_all.xls"
    return _read_tsv(p)


def load_deg_full(root, comparison):
    """Full per-gene DESeq2 result table (all genes tested)."""
    p = Path(root) / f"4.Differential/1.deglist/{comparison}/{comparison}_deg.xls"
    return _read_tsv(p)


def load_enrichment(root, kind, comparison, direction, significant=True):
    """Load a GO / KEGG / Reactome enrichment table.

    kind      : 'GO' | 'KEGG' | 'Reactome'
    direction : 'UP' | 'DOWN' | 'ALL'
    """
    folder, stem = {
        "GO":       ("1.GO", "GOenrich"),
        "KEGG":     ("2.KEGG", "KEGGenrich"),
        "Reactome": ("3.Reactome", "Reactome_enrich"),
    }[kind]
    suffix = "_significant" if significant else ""
    p = (Path(root) / f"5.Enrichment/{folder}/{comparison}/{direction}"
         / f"{comparison}.{direction.lower()}_{stem}{suffix}.xls")
    if not p.exists():
        return None
    df = _read_tsv(p)
    if "GeneRatio" in df.columns:
        df["gene_ratio"] = df["GeneRatio"].map(
            lambda s: int(str(s).split("/")[0]) / int(str(s).split("/")[1]))
    if "padj" in df.columns:
        df["neg_log10_padj"] = -np.log10(df["padj"])
    return df


def load_ppi(root, comparison, direction="UP"):
    """STRING protein-protein interaction edge list."""
    p = (Path(root) / f"5.Enrichment/4.PPI/{comparison}/{direction}"
         / f"{comparison}.{direction.lower()}_ppi.xls")
    return _read_tsv(p)


def load_snp_function(root):
    """Per-sample coding SNV counts (missense / nonsense / silent)."""
    return _read_tsv(Path(root) / "7.SNP/3.stat/SNP_function.xls")


def count_das_events(root, comparison):
    """Significant differential-splicing events per event class."""
    counts = {}
    for event in ["SE", "A3SS", "A5SS", "RI", "MXE"]:
        p = (Path(root) / f"6.AS/1.daslist/{comparison}"
             / f"{comparison}_{event}_significant.xls")
        counts[event] = len(_read_tsv(p)) if p.exists() else 0
    counts["total"] = sum(v for k, v in counts.items() if k != "total")
    return counts


def count_fusions(root):
    """Predicted fusion transcripts per sample."""
    out = {}
    for sample in SAMPLES:
        p = Path(root) / f"8.Fusion/1.fusionlist/{sample}_fusion.xls"
        out[sample] = len(_read_tsv(p)) if p.exists() else 0
    return out
