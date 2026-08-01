# Reversible SMO-inhibitor resistance in Ptch-deficient murine BCC cells

Analysis code for the RNA-seq study of acquired Smoothened (SMO) inhibitor
resistance and recovery in a *Ptch*-knockout murine basal cell carcinoma (BCC)
cell line.

## Summary of the finding

Resistance to SMO inhibition in this model is **a reversible, drug-tolerant
"persister" state — not reactivation of Hedgehog signalling**:

1. **Hedgehog output is suppressed, not restored.** In resistant cells *Gli1*
   falls from ~4.7 to 0.2 FPKM and the drug target *Smo* from 28.9 to 11.6.
   Cells survive while canonical Hh transcription is at its lowest.
2. **Resistant cells detoxify and stop dividing.** Up: xenobiotic cytochrome
   P450 metabolism, glutathione conjugation, and an interferon module
   (*Isg15*, *Oas1a*, *Ifit1/3*, *Irf7*). Down: DNA replication, cell cycle,
   homologous recombination, Fanconi-anaemia and mismatch repair.
3. **89% of the signature reverses after drug withdrawal.** Of 886 genes
   significantly changed in resistant cells (padj < 0.05, |log2FC| >= 1), 791
   revert toward baseline in recovered cells, retaining a median of only 22%
   of their original fold change. Mutational burden, gene fusions, and
   splicing are *not* elevated — arguing for non-genetic adaptation.

## Experimental design

| Group | Condition | Description |
|-------|-----------|-------------|
| `NT`  | Nontreated control | Parental *Ptch*-KO murine BCC cells, no treatment |
| `DM`  | Vehicle control | DMSO |
| `SG`  | Resistant | Parental cells + sublethal SMO inhibitor, 3 weeks |
| `RY`  | Recovered | Drug removed from resistant cells, 3 weeks recovery |

n = 3 biological replicates per group (12 samples). `NT` is the reference for
all primary comparisons. Mouse reference: Ensembl GRCm38 (release 94).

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

`make_tables.py` writes `tables/key_numbers.json`, which is the machine-readable
record of the headline statistics (signature size, percent reverted, median
fraction retained, Pearson *r*).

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
  data_io.py       loaders for the deliverable tree (tab-separated .xls files)
  analysis.py      PCA, reversibility quantification, PPI hub ranking
  plot_style.py    shared figure style and group colour palette
  make_figures.py  regenerates all six figures
  make_tables.py   regenerates tables + key_numbers.json
```

## Notes on the source data

- The deliverable's `.xls` files are **tab-separated text**, not Excel
  binaries — they must be read with `sep='\t'` (handled in `data_io.py`).
- The pipeline's headline DEG counts use **DESeq2 nominal p <= 0.05 with no
  fold-change filter** (see the `threshold` column of `diff_stat.xls`). The
  stricter padj < 0.05 & |log2FC| >= 1 criterion is applied only in the
  reversibility analysis, where it is stated explicitly.
- One resistant replicate (`SG_1`) returns an outlying 85 fusion calls versus
  2 and 4 in the other two replicates; it is treated as technical noise rather
  than a recurrent rearrangement.

## Upstream processing

Alignment and quantification were performed by the sequencing provider:
HISAT2 (alignment) → featureCounts (quantification) → DESeq2 (differential
expression), with clusterProfiler (GO/KEGG/Reactome enrichment), STRING (PPI),
rMATS (splicing), GATK + SnpEff (variants), and STAR-Fusion (fusions). This
repository consumes those outputs; it does not re-run read alignment.

## Requirements

Python >= 3.9 with pandas, numpy, scipy, scikit-learn, matplotlib
(see `requirements.txt`).
