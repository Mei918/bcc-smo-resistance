# Reversible SMO-inhibitor resistance in Ptch-deficient murine BCC cells

Analysis code for the RNA-seq study of acquired Smoothened (SMO) inhibitor
resistance and recovery in a *Ptch*-knockout murine basal cell carcinoma (BCC)
cell line.

## Summary of the finding

Resistance to SMO inhibition in this model is consistent with **a reversible,
transcriptionally encoded drug-tolerant persister-like state — not
reactivation of Hedgehog signalling**:

1. **Hedgehog output is suppressed, not restored.** In resistant cells *Gli1*
   falls from ~4.7 to 0.3 FPKM and the drug target *Smo* from 28.9 to 13.9.
   Cells survive while canonical Hh transcription is at its lowest.
2. **The dominant feature is proliferative arrest.** Down (robustly): DNA
   replication, cell cycle, and DNA-repair machinery — the strongest and most
   reproducible signal. Up: a type I interferon module (*Isg15*, *Oas1a*,
   *Ifit1/3*, *Irf7*) and individual stress-defence / detoxification genes
   (e.g. *Serpina3n*, *Gsta4*). Broad pathway-level detoxification enrichment
   is weaker in the primary two-replicate analysis and is reported as
   suggestive (see the SG_1 note below).
3. **The signature largely reverses after drug withdrawal.** Of the SG-vs-NT
   signature genes, ~82% lose significance in recovered cells and ~63% return
   toward baseline with reduced magnitude; ~36% overshoot in the opposite
   direction. Expressed coding variants and gene fusions are *not* elevated —
   consistent with (though not proof of) non-genetic adaptation.

> **Primary analysis excludes SG_1.** One resistant replicate (`SG_1`) is a
> lower-quality, high-variance outlier (lowest library size; within-group
> correlation 0.76 vs 0.95 for SG_2/SG_3). It is **excluded from all primary
> analyses**, so the resistant group is `SG_2 + SG_3` (n = 2). Excluding SG_1
> does not change the direction of the biology (all-gene log2FC correlation
> *r* = 0.89; 98.1% sign agreement) but increases power. The pathway-level
> detoxification signal was substantially driven by SG_1 and is therefore
> reported cautiously.

## Experimental design

| Group | Condition | Description |
|-------|-----------|-------------|
| `NT`  | Nontreated control | Parental *Ptch*-KO murine BCC cells, no treatment |
| `DM`  | Vehicle control | DMSO |
| `SG`  | Resistant | Parental cells + sublethal SMO inhibitor, 3 weeks |
| `RY`  | Recovered | Drug removed from resistant cells, 3 weeks recovery |

n = 3 biological replicates per group (12 samples sequenced). `NT` is the
reference for all primary comparisons. Mouse reference: Ensembl GRCm38
(release 94). **The resistant group is analysed as n = 2 (SG_2, SG_3);** the
outlier replicate SG_1 is excluded (see summary above).

## Installation

```bash
git clone https://github.com/Mei918/bcc-smo-resistance.git
cd bcc-smo-resistance
pip install -r requirements.txt
```

## Usage

Both scripts take the path to the Novogene result tree
(`Result_X202SC22032478-Z01-F002`), which contains the numbered
`1.QC` … `8.Fusion` subdirectories.

```bash
# Regenerate all six manuscript figures into figures/
python src/make_figures.py --result-dir /path/to/Result_X202SC22032478-Z01-F002 \
                           --out figures

# Regenerate tables + key numeric claims into tables/
python src/make_tables.py  --result-dir /path/to/Result_X202SC22032478-Z01-F002 \
                           --out tables
```

Both scripts recompute differential expression from raw counts with
**pydeseq2** (SG_1-excluded design) and functional enrichment with
**GSEApy/Enrichr**, so they reproduce the numbers reported in the manuscript
directly rather than reading the provider's precomputed tables. Enrichment
(Figures 1B and 4, Table 2) queries the Enrichr web service and therefore
needs an internet connection.

`make_tables.py` writes `tables/key_numbers.json` (reversibility statistics)
and `tables/supp_sg1_sensitivity.csv` (the SG_1 inclusion sensitivity test:
n = 2 vs n = 3 DEG counts, log2FC correlation, and sign agreement).

## Figures

| File | Manuscript | Content |
|------|-----------|---------|
| `fig1_degs_pathways.png`   | Figure 1 | DEG counts per comparison; signed KEGG enrichment for the resistant state |
| `fig2_pca.png`             | Figure 2 | PCA — resistant cells separate on PC1, recovered cells return to baseline |
| `fig3_marker_heatmap.png`  | Figure 3 | Curated marker panel (Hedgehog, efflux, detox, interferon, proliferation, mesenchymal) |
| `fig4_go_enrichment.png`   | Figure 4 | GO enrichment dot plot for resistant cells |
| `fig5_network_genomic.png` | Figure 5 | PPI hubs; SNV burden; splicing events; fusion counts |
| `fig6_reversibility.png`   | Figure 6 | Per-gene reversibility of the resistance signature |

## Repository layout

```
src/
  data_io.py       loaders + sample/group definitions (SG_1 excluded)
  analysis.py      pydeseq2 DE, GSEApy/Enrichr enrichment, PCA,
                   reversibility, SG_1 diagnostics + inclusion sensitivity
  plot_style.py    shared figure style and group colour palette
  make_figures.py  regenerates all six figures
  make_tables.py   regenerates tables + key_numbers.json + SG_1 sensitivity
```

## Analysis threshold

A single false-discovery-rate criterion — **padj < 0.05 and |log2FC| >= 1** —
is applied uniformly to all differential-expression, enrichment, and
reversibility analyses. Differential expression uses pydeseq2 (a Python
implementation of the DESeq2 negative-binomial model); enrichment uses
GSEApy/Enrichr (GO Biological Process and KEGG mouse libraries).

## Notes on the source data

- The deliverable's `.xls` files are **tab-separated text**, not Excel
  binaries — they must be read with `sep='\t'` (handled in `data_io.py`).
- One resistant replicate (`SG_1`) is a lower-quality, high-variance outlier
  (lowest library size; lowest within-group correlation; an anomalous 85
  fusion calls versus 2 and 4 in SG_2/SG_3). It is excluded from all primary
  analyses; `analysis.sg1_diagnostics` and `analysis.sg1_sensitivity`
  reproduce the quality-control evidence and the inclusion sensitivity test.

## Two processing pipelines

1. **Sequencing-provider deliverable** (upstream, not re-run here): HISAT2
   (alignment) → featureCounts (quantification), with the provider's original
   DESeq2, clusterProfiler (GO/KEGG/Reactome), STRING (PPI), rMATS (splicing),
   GATK + SnpEff (variants), and STAR-Fusion (fusions).
2. **This repository's re-analysis** (what the manuscript reports): raw counts
   → pydeseq2 (SG_1-excluded differential expression) → GSEApy/Enrichr
   (enrichment), with scikit-learn (PCA) and Matplotlib (figures), in Python.

Read alignment is not re-run; the repository starts from the provider's count
matrix and downstream tables.

## Requirements

Python >= 3.11 (required by pydeseq2 >= 0.5.3) with pandas, numpy, scipy,
scikit-learn, matplotlib, pydeseq2, and gseapy (see `requirements.txt`).
Continuous integration tests the import chain on Python 3.11, 3.12, and 3.13.
