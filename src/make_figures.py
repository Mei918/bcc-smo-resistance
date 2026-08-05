"""Regenerate all six manuscript figures (SG_1-excluded primary analysis).

Differential expression is computed with pydeseq2 on the SG_1-excluded design
(resistant group = SG_2, SG_3), and functional enrichment with GSEApy/Enrichr.
A single FDR threshold (padj < 0.05, |log2FC| >= 1) is applied throughout.
Enrichment queries the Enrichr web service, so an internet connection is
required for Figures 1B and 4.

Usage:
    python src/make_figures.py --result-dir /path/to/Result_X202SC22032478-Z01-F002 \
                               --out figures/
"""

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# Allow running as `python src/make_figures.py` from the repository root.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from analysis import (deg_counts, enrich, ppi_hub_genes, reversibility,
                      run_deseq, run_pca, sig_gene_names)
from data_io import (ALL_SAMPLES, GROUP_MEMBERS, SAMPLES, VS_NT,
                     count_das_events, count_fusions, load_fpkm_samples,
                     load_ppi, load_snp_function)
from plot_style import (DOWN_COLOR, GROUP_COLORS, GROUP_ORDER, META_GREY,
                        UP_COLOR, apply_figure_style, panel_letter, set_frame,
                        style_group_ticks)


def _term_value(res, gene_set, term_prefix, field):
    """Extract a value for a term matching ``term_prefix`` in an enrichr frame.

    field 'nlp' -> -log10(adjusted p); 'ratio' -> overlap gene ratio;
    'count' -> overlap numerator. Returns np.nan if the term is absent.
    """
    sub = res[(res["Gene_set"] == gene_set)
              & (res["Term"].str.startswith(term_prefix))]
    if len(sub) == 0:
        return np.nan
    row = sub.iloc[0]
    num, den = (int(x) for x in row["Overlap"].split("/"))
    return {"nlp": -np.log10(row["Adjusted P-value"]),
            "ratio": num / den, "count": num}[field]

# ---------------------------------------------------------------- Figure 1
# DEG counts per comparison (SG_1 excluded) + signed KEGG for the resistant state.

# KEGG terms to display in panel B, with the short labels used on the axis.
# At n = 2 the up-regulated detoxification pathways do not reach FDR
# significance; the down-regulated DNA-replication signature dominates.
KEGG_UP = {"Lysosome": "Lysosome",
           "Glutathione metabolism": "Glutathione metabolism",
           "Antigen processing and presentation": "Antigen presentation"}
KEGG_DOWN = {"DNA replication": "DNA replication",
             "Cell cycle": "Cell cycle",
             "Mismatch repair": "Mismatch repair",
             "Homologous recombination": "Homologous recomb."}


def figure1(root, out, results, enrich_sg):
    labels = ["DM\nvs NT", "SG\nvs NT", "RY\nvs NT"]
    counts = {c: deg_counts(results[c]) for c in VS_NT}   # (total, up, down)
    up = [counts[c][1] for c in VS_NT]
    dn = [counts[c][2] for c in VS_NT]

    fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.0))

    ax = axes[0]
    x = np.arange(len(VS_NT))
    ax.bar(x, up, color=UP_COLOR, width=0.6, label="up")
    ax.bar(x, [-d for d in dn], color=DOWN_COLOR, width=0.6, label="down")
    ax.axhline(0, color="black", lw=0.8)
    for i, (u, d) in enumerate(zip(up, dn)):
        ax.text(i, u + 30, str(u), ha="center", fontsize=6, color=UP_COLOR)
        ax.text(i, -d - 30, str(d), ha="center", va="top", fontsize=6, color=DOWN_COLOR)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("DEGs (padj<0.05, |log$_2$FC|≥1)")
    ax.set_title("FDR-controlled DEGs (SG_1 excluded)\nresistant > recovered > vehicle")
    ax.legend(loc="upper left", fontsize=6)
    ax.margins(y=0.18)
    set_frame(ax)
    panel_letter(ax, "a")

    ax = axes[1]
    up_res, dn_res = enrich_sg["up"], enrich_sg["down"]
    pts = [(lbl, _term_value(up_res, "KEGG_2019_Mouse", term, "nlp"))
           for term, lbl in KEGG_UP.items()]
    pts += [(lbl, -_term_value(dn_res, "KEGG_2019_Mouse", term, "nlp"))
            for term, lbl in KEGG_DOWN.items()]
    pts = sorted([p for p in pts if not np.isnan(p[1])], key=lambda t: t[1])
    names = [p[0] for p in pts]
    vals = [p[1] for p in pts]
    ax.barh(range(len(pts)), vals,
            color=[UP_COLOR if v > 0 else DOWN_COLOR for v in vals], height=0.7)
    ax.axvline(0, color="black", lw=0.8)
    ax.axvline(1.30, color="#888888", ls=":", lw=0.7)   # FDR 0.05
    ax.axvline(-1.30, color="#888888", ls=":", lw=0.7)
    ax.set_yticks(range(len(pts)))
    ax.set_yticklabels(names, fontsize=6)
    ax.set_xlabel(r"$-\log_{10}$ adjP (signed)")
    ax.set_title("SG vs NT KEGG (SG_1 excluded):\n"
                 "DNA replication down dominates; dotted = FDR 0.05",
                 fontsize=7.5)
    set_frame(ax)
    panel_letter(ax, "b")

    fig.tight_layout()
    fig.savefig(out / "fig1_degs_pathways.png")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 2
def figure2(root, out):
    scores, var_pct, groups = run_pca(root)
    fig, ax = plt.subplots(figsize=(3.4, 3.0))
    for g in GROUP_ORDER:
        idx = [i for i, gg in enumerate(groups) if gg == g]
        ax.scatter(scores[idx, 0], scores[idx, 1], c=GROUP_COLORS[g], s=70,
                   edgecolor="white", linewidth=0.6, zorder=3)
        cx, cy = scores[idx, 0].mean(), scores[idx, 1].mean()
        ax.annotate(g, (cx, cy), fontsize=8, fontweight="bold",
                    color=GROUP_COLORS[g], ha="center", va="center",
                    xytext=(0, 18), textcoords="offset points")
    ax.set_xlabel(f"PC1 ({var_pct[0]:.0f}%)")
    ax.set_ylabel(f"PC2 ({var_pct[1]:.0f}%)")
    ax.set_title("Recovered cells return toward\nthe drug-naïve state")
    ax.margins(0.12)
    set_frame(ax)
    fig.tight_layout()
    fig.savefig(out / "fig2_pca.png")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 3
PROGRAMS = {
    "Hedgehog\ntarget/effector": ["Gli1", "Smo", "Gli3"],
    "Drug efflux\n(ABC)":        ["Abcg2", "Abcb1b", "Abcc1"],
    "Xenobiotic /\nglutathione": ["Gstm1", "Gsta4", "Gclc", "Txn1", "Nqo1"],
    "Interferon /\nantiviral":   ["Isg15", "Oas1a", "Ifit1", "Ifit3", "Irf7"],
    "Proliferation":             ["Mki67", "Top2a", "Mcm5", "Ccna2"],
    "Mesenchymal":               ["Vim", "Snai2", "Cdh2"],
}


def figure3(root, out):
    # Group means computed from per-sample FPKM with SG_1 excluded, so the
    # SG column is the mean of SG_2 and SG_3.
    fg = load_fpkm_samples(root)

    def group_mean(row, g):
        return float(np.mean([row[s] for s in GROUP_MEMBERS[g]]))

    rows, labels, blocks = [], [], []
    for program, genes in PROGRAMS.items():
        for gene in genes:
            hit = fg[fg["gene_name"] == gene]
            if len(hit):
                r0 = hit.iloc[0]
                rows.append([group_mean(r0, g) for g in GROUP_ORDER])
                labels.append(gene)
        blocks.append((program, len(labels)))

    M = np.asarray(rows, dtype=float)
    Z = (M - M.mean(axis=1, keepdims=True)) / (M.std(axis=1, keepdims=True) + 1e-9)

    fig, ax = plt.subplots(figsize=(3.0, 5.2))
    im = ax.imshow(Z, aspect="auto", cmap="RdBu_r", vmin=-1.5, vmax=1.5)
    ax.set_xticks(range(len(GROUP_ORDER)))
    ax.set_xticklabels(GROUP_ORDER)
    style_group_ticks(ax)
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontstyle="italic", fontsize=6)
    prev = 0
    for program, end in blocks:
        if prev:
            ax.axhline(prev - 0.5, color="white", lw=2)
        ax.text(len(GROUP_ORDER) + 0.05, (prev + end - 1) / 2, program,
                fontsize=5.5, va="center", ha="left")
        prev = end
    ax.set_title("Group-mean expression (row $z$-score)\nSG = mean(SG_2, SG_3)",
                 fontsize=7)
    cb = fig.colorbar(im, ax=ax, shrink=0.35, pad=0.32, aspect=10)
    cb.set_label("$z$", fontsize=6)
    cb.ax.tick_params(labelsize=5)
    fig.tight_layout()
    fig.savefig(out / "fig3_marker_heatmap.png")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 4
# GO Biological Process dot-plot for the resistant state (SG_1 excluded),
# from GSEApy/Enrichr. Up: type I interferon; down: DNA replication.
GO_UP = ["cellular response to type I interferon",
         "type I interferon signaling pathway",
         "regulation of epidermal cell differentiation"]
GO_DOWN = ["DNA replication initiation", "DNA-dependent DNA replication",
           "mitotic DNA replication",
           "double-strand break repair via break-induced"]


def _go_rows(res, terms):
    out = []
    for term in terms:
        ratio = _term_value(res, "GO_Biological_Process_2021", term, "ratio")
        count = _term_value(res, "GO_Biological_Process_2021", term, "count")
        if not np.isnan(ratio):
            out.append((term, ratio, int(count)))
    return out


def figure4(root, out, enrich_sg):
    up = _go_rows(enrich_sg["up"], GO_UP)
    dn = _go_rows(enrich_sg["down"], GO_DOWN)
    rows = [("down", r) for r in dn[::-1]] + [("up", r) for r in up[::-1]]

    fig, ax = plt.subplots(figsize=(4.8, 3.9))
    labels, ratios = [], [r[1][1] for r in rows]
    for i, (direction, (name, ratio, count)) in enumerate(rows):
        ax.scatter(ratio, i, s=count * 8,
                   c=UP_COLOR if direction == "up" else DOWN_COLOR,
                   alpha=0.85, edgecolor="white", linewidth=0.6, zorder=3)
        labels.append(name)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(labels, fontsize=6.5)
    ax.set_xlabel("Gene ratio")
    xlo = max(0, min(ratios) - 0.06)
    xhi = max(ratios) + 0.06
    ax.set_xlim(xlo, xhi)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.set_title("GO enrichment SG vs NT, FDR<0.05 (SG_1 excluded):\n"
                 "type I interferon up, DNA replication down", fontsize=7.5)
    ax.axhline(len(dn) - 0.5, color="#cccccc", lw=0.8, ls="--")
    ax.text(xlo + 0.004, len(dn) - 0.5 + 0.30, "UP", fontsize=6.5,
            color=UP_COLOR, ha="left", fontweight="bold")
    ax.text(xlo + 0.004, len(dn) - 0.5 - 0.30, "DOWN", fontsize=6.5,
            color=DOWN_COLOR, ha="left", va="top", fontweight="bold")
    for count in (5, 15, 40):
        ax.scatter([], [], s=count * 8, c="#888888", alpha=0.7,
                   edgecolor="white", label=str(count))
    ax.legend(title="gene count", fontsize=6, title_fontsize=6,
              loc="center left", bbox_to_anchor=(1.02, 0.5),
              labelspacing=1.4, borderpad=0.8, framealpha=0)
    set_frame(ax)
    fig.tight_layout()
    fig.savefig(out / "fig4_go_enrichment.png")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 5
def figure5(root, out):
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 6.0))

    # (a) PPI hubs
    ax = axes[0, 0]
    hubs = ppi_hub_genes(load_ppi(root, "SGvsNT", "UP"), top_n=10)
    order = np.argsort(hubs["degree"].to_numpy())
    ax.barh(hubs["gene"].to_numpy()[order], hubs["degree"].to_numpy()[order],
            color=UP_COLOR, height=0.7)
    ax.set_xlabel("PPI node degree")
    ax.set_title("Resistant-state PPI hubs:\ninterferon / inflammatory network")
    for t in ax.get_yticklabels():
        t.set_fontstyle("italic")
        t.set_fontsize(6.5)
    set_frame(ax)
    panel_letter(ax, "a")

    # (b) mutational burden
    ax = axes[0, 1]
    snp = load_snp_function(root)
    snp["group"] = snp["sample"].str.split("_").str[0]
    agg = snp.groupby("group")["MISSENSE"].agg(["mean", "std"]).reindex(GROUP_ORDER)
    x = np.arange(len(GROUP_ORDER))
    ax.bar(x, agg["mean"], yerr=agg["std"],
           color=[GROUP_COLORS[g] for g in GROUP_ORDER],
           capsize=3, width=0.6, error_kw={"lw": 0.8})
    for i, g in enumerate(GROUP_ORDER):
        pts = snp.loc[snp["group"] == g, "MISSENSE"]
        ax.scatter([i] * len(pts), pts, c="black", s=10, zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels(GROUP_ORDER)
    style_group_ticks(ax)
    ax.set_ylabel("Missense variants / sample")
    ax.set_title("No increase in expressed coding\nvariants in resistant cells")
    set_frame(ax)
    panel_letter(ax, "b")

    # (c) differential splicing
    ax = axes[1, 0]
    comps = ["DMvsNT", "SGvsNT", "RYvsNT", "SGvsDM", "RYvsDM"]
    totals = [count_das_events(root, c)["total"] for c in comps]
    colors = [GROUP_COLORS["DM"], GROUP_COLORS["SG"], GROUP_COLORS["RY"],
              GROUP_COLORS["SG"], GROUP_COLORS["RY"]]
    ax.bar(range(len(comps)), totals, color=colors, width=0.65)
    ax.set_xticks(range(len(comps)))
    ax.set_xticklabels([c.replace("vs", "\nvs ") for c in comps], fontsize=6.5)
    ax.set_ylabel("Significant DAS events")
    ax.set_title("Differential alternative splicing\n(skipped-exon dominant)")
    for i, v in enumerate(totals):
        ax.text(i, v + 5, str(v), ha="center", fontsize=6)
    ax.margins(y=0.12)
    set_frame(ax)
    panel_letter(ax, "c")

    # (d) fusion transcripts
    ax = axes[1, 1]
    fus = count_fusions(root)
    for gi, g in enumerate(GROUP_ORDER):
        vals = [fus[s] for s in SAMPLES if s.startswith(g + "_")]
        xs = [gi + (j - 1) * 0.22 for j in range(len(vals))]
        ax.bar(xs, vals, width=0.2, color=GROUP_COLORS[g])
    ax.set_xticks(range(len(GROUP_ORDER)))
    ax.set_xticklabels(GROUP_ORDER)
    style_group_ticks(ax)
    ax.set_ylabel("Fusion transcripts / replicate")
    ax.set_title("Fusion calls sparse & sporadic\n(SG_1 outlier = technical)")
    sg1 = fus.get("SG_1", 0)
    ax.annotate("SG_1", (2 - 0.22, sg1), fontsize=6, ha="center",
                va="bottom", color=GROUP_COLORS["SG"])
    set_frame(ax)
    panel_letter(ax, "d")

    fig.tight_layout()
    fig.savefig(out / "fig5_network_genomic.png")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 6
def figure6(root, out, results):
    sig, summary = reversibility(results["SGvsNT"], results["RYvsNT"])
    # A gene is coloured as "reverting" if it lost significance in RY or its
    # magnitude dropped below half of the resistant fold change.
    reverting = (sig["padj_RYvsNT"] >= summary["padj_cutoff"]) | \
                (sig["lfc_RYvsNT"].abs() < 0.5 * sig["lfc_SGvsNT"].abs())
    fig, ax = plt.subplots(figsize=(3.4, 3.2))
    ax.axhline(0, color="#cccccc", lw=0.8, zorder=1)
    ax.axvline(0, color="#cccccc", lw=0.8, zorder=1)
    lim = [-13, 13]
    ax.plot(lim, lim, ls="--", color=META_GREY, lw=0.9, zorder=1)
    ax.scatter(sig.loc[reverting, "lfc_SGvsNT"], sig.loc[reverting, "lfc_RYvsNT"],
               s=6, c=GROUP_COLORS["RY"], alpha=0.4, edgecolor="none", zorder=2,
               label=f"reverting ({100 * reverting.mean():.0f}%)")
    ax.scatter(sig.loc[~reverting, "lfc_SGvsNT"], sig.loc[~reverting, "lfc_RYvsNT"],
               s=6, c=UP_COLOR, alpha=0.5, edgecolor="none", zorder=3,
               label=f"retained ({100 * (~reverting).mean():.0f}%)")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel(r"Resistant vs. control (log$_2$FC)")
    ax.set_ylabel(r"Recovered vs. control (log$_2$FC)")
    ax.set_title("Resistance signature largely reverses\n"
                 "on withdrawal (SG_1 excluded)", fontsize=8)
    ax.annotate("no change", (9.5, 9.5), fontsize=6, color=META_GREY,
                rotation=45, ha="center", va="bottom")
    ax.legend(loc="lower right", fontsize=6, handletextpad=0.2)
    set_frame(ax)
    fig.tight_layout()
    fig.savefig(out / "fig6_reversibility.png")
    plt.close(fig)
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--result-dir", required=True,
                    help="Path to Result_X202SC22032478-Z01-F002")
    ap.add_argument("--out", default="figures", help="Output directory")
    args = ap.parse_args()

    root = Path(args.result_dir)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    apply_figure_style(sizes=(8, 7, 6))

    # Differential expression once for the three vs-NT contrasts (SG_1 excluded).
    print("[..] running pydeseq2 (SG_1 excluded) for DM/SG/RY vs NT ...")
    results = {name: run_deseq(root, name[:2], name[-2:]) for name in VS_NT}
    for name in VS_NT:
        print(f"     {name}: DEGs (total,up,down) = {deg_counts(results[name])}")

    # Enrichment for the resistant contrast (GSEApy/Enrichr; needs internet).
    print("[..] running GSEApy/Enrichr for SG vs NT up/down ...")
    enrich_sg = {d: enrich(sig_gene_names(results["SGvsNT"], d))
                 for d in ("up", "down")}

    figure1(root, out, results, enrich_sg); print("[ok] figure1")
    figure2(root, out); print("[ok] figure2")
    figure3(root, out); print("[ok] figure3")
    figure4(root, out, enrich_sg); print("[ok] figure4")
    figure5(root, out); print("[ok] figure5")
    summary = figure6(root, out, results); print("[ok] figure6")
    for k, v in summary.items():
        print(f"     {k}: {v}")
    print(f"\nFigures written to {out.resolve()}")


if __name__ == "__main__":
    main()
