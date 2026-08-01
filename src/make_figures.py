"""Regenerate all six manuscript figures.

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

from analysis import ppi_hub_genes, reversibility, run_pca
from data_io import (SAMPLES, VS_NT, count_das_events, count_fusions,
                     load_diff_stat, load_enrichment, load_fpkm_group,
                     load_ppi, load_snp_function)
from plot_style import (DOWN_COLOR, GROUP_COLORS, GROUP_ORDER, META_GREY,
                        UP_COLOR, apply_figure_style, panel_letter, set_frame,
                        style_group_ticks)

# ---------------------------------------------------------------- Figure 1
# DEG counts per comparison + signed KEGG enrichment for the resistant state.

KEGG_UP = ["Metabolism of xenobiotics by cytochrome P450",
           "Glutathione metabolism",
           "Antigen processing and presentation",
           "Phagosome",
           "NOD-like receptor signaling pathway"]
KEGG_UP_SHORT = ["Xenobiotic metab. (CYP450)", "Glutathione metabolism",
                 "Antigen presentation", "Phagosome", "NOD-like receptor"]

KEGG_DOWN = ["DNA replication", "Homologous recombination",
             "Fanconi anemia pathway", "Cell cycle", "Mismatch repair"]
KEGG_DOWN_SHORT = ["DNA replication", "Homologous recomb.",
                   "Fanconi anemia", "Cell cycle", "Mismatch repair"]


def _signed_kegg(root):
    up = load_enrichment(root, "KEGG", "SGvsNT", "UP")
    dn = load_enrichment(root, "KEGG", "SGvsNT", "DOWN")

    def value(df, name):
        row = df[df["Description"] == name]
        return float(row.iloc[0]["neg_log10_padj"]) if len(row) else np.nan

    pts = [(s, value(up, n)) for n, s in zip(KEGG_UP, KEGG_UP_SHORT)]
    pts += [(s, -value(dn, n)) for n, s in zip(KEGG_DOWN, KEGG_DOWN_SHORT)]
    return sorted([p for p in pts if not np.isnan(p[1])], key=lambda t: t[1])


def figure1(root, out):
    stat = load_diff_stat(root).set_index("compare").reindex(VS_NT).reset_index()
    labels = ["DM\nvs NT", "SG\nvs NT", "RY\nvs NT"]

    fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.0))

    ax = axes[0]
    x = np.arange(len(stat))
    ax.bar(x, stat["up"], color=UP_COLOR, width=0.6, label="up")
    ax.bar(x, -stat["down"], color=DOWN_COLOR, width=0.6, label="down")
    ax.axhline(0, color="black", lw=0.8)
    for i, (u, d) in enumerate(zip(stat["up"], stat["down"])):
        ax.text(i, u + 80, str(u), ha="center", fontsize=6, color=UP_COLOR)
        ax.text(i, -d - 80, str(d), ha="center", va="top", fontsize=6, color=DOWN_COLOR)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("DEGs (nominal $p$ ≤ 0.05)")
    ax.set_title("Transcriptional response scales\nresistant > recovered > vehicle")
    ax.legend(loc="upper left", fontsize=6)
    ax.margins(y=0.15)
    set_frame(ax)
    panel_letter(ax, "a")

    ax = axes[1]
    pts = _signed_kegg(root)
    names = [p[0] for p in pts]
    vals = [p[1] for p in pts]
    ax.barh(range(len(pts)), vals,
            color=[UP_COLOR if v > 0 else DOWN_COLOR for v in vals], height=0.7)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(range(len(pts)))
    ax.set_yticklabels(names, fontsize=6)
    ax.set_xlabel(r"$-\log_{10}$ padj (signed by direction)")
    ax.set_title("Resistant cells: detox up,\nDNA-replication machinery down")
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
    fg = load_fpkm_group(root)
    rows, labels, blocks = [], [], []
    for program, genes in PROGRAMS.items():
        for gene in genes:
            hit = fg[fg["gene_name"] == gene]
            if len(hit):
                rows.append([hit.iloc[0][g] for g in GROUP_ORDER])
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
    ax.set_title("Group-mean expression\n(row $z$-score)", fontsize=7.5)
    cb = fig.colorbar(im, ax=ax, shrink=0.35, pad=0.32, aspect=10)
    cb.set_label("$z$", fontsize=6)
    cb.ax.tick_params(labelsize=5)
    fig.tight_layout()
    fig.savefig(out / "fig3_marker_heatmap.png")
    plt.close(fig)


# ---------------------------------------------------------------- Figure 4
GO_UP = ["defense response to other organism", "response to bacterium",
         "response to interferon-beta", "glutathione transferase activity",
         "lysosome"]
GO_DOWN = ["DNA replication", "DNA repair", "double-strand break repair",
           "replication fork", "DNA recombination"]


def _go_rows(root, direction, names):
    df = load_enrichment(root, "GO", "SGvsNT", direction)
    out = []
    for name in names:
        hit = df[df["Description"] == name]
        if len(hit):
            r = hit.iloc[0]
            out.append((name, r["gene_ratio"], int(r["Count"]), r["Category"]))
    return out


def figure4(root, out):
    up = _go_rows(root, "UP", GO_UP)
    dn = _go_rows(root, "DOWN", GO_DOWN)
    rows = [("down", r) for r in dn[::-1]] + [("up", r) for r in up[::-1]]

    fig, ax = plt.subplots(figsize=(5.4, 4.2))
    labels = []
    for i, (direction, (name, ratio, count, cat)) in enumerate(rows):
        ax.scatter(ratio, i, s=count * 3.5,
                   c=UP_COLOR if direction == "up" else DOWN_COLOR,
                   alpha=0.85, edgecolor="white", linewidth=0.6, zorder=3)
        labels.append(f"{name}  ({cat})")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(labels, fontsize=6.5)
    ax.set_xlabel("Gene ratio")
    ax.set_title("GO enrichment in resistant cells (SG vs NT):\n"
                 "immune/detox terms up, DNA replication & repair down")
    ax.axhline(len(dn) - 0.5, color="#cccccc", lw=0.8, ls="--")
    xmax = ax.get_xlim()[1]
    ax.text(xmax * 0.98, len(dn) - 0.5 + 0.3, "UP", fontsize=6,
            color=UP_COLOR, ha="right", fontweight="bold")
    ax.text(xmax * 0.98, len(dn) - 0.5 - 0.3, "DOWN", fontsize=6,
            color=DOWN_COLOR, ha="right", va="top", fontweight="bold")
    ax.margins(x=0.15, y=0.06)
    for count in (20, 50, 90):
        ax.scatter([], [], s=count * 3.5, c="#888888", alpha=0.7,
                   edgecolor="white", label=str(count))
    ax.legend(title="gene count", fontsize=6, title_fontsize=6,
              loc="lower right", labelspacing=1.1, borderpad=0.8)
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
    ax.set_title("No mutational-burden increase\nin resistant cells")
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
def figure6(root, out):
    sig, summary = reversibility(root)
    fig, ax = plt.subplots(figsize=(3.4, 3.2))
    ax.axhline(0, color="#cccccc", lw=0.8, zorder=1)
    ax.axvline(0, color="#cccccc", lw=0.8, zorder=1)
    lim = [-13, 13]
    ax.plot(lim, lim, ls="--", color=META_GREY, lw=0.9, zorder=1)
    rev = sig["reverted"]
    ax.scatter(sig.loc[rev, "lfc_SGvsNT"], sig.loc[rev, "lfc_RYvsNT"], s=9,
               c=GROUP_COLORS["RY"], alpha=0.5, edgecolor="none", zorder=2,
               label=f"reverted ({summary['pct_reverted']:.0f}%)")
    ax.scatter(sig.loc[~rev, "lfc_SGvsNT"], sig.loc[~rev, "lfc_RYvsNT"], s=9,
               c=UP_COLOR, alpha=0.6, edgecolor="none", zorder=3,
               label=f"persistent ({100 - summary['pct_reverted']:.0f}%)")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel(r"Resistant vs. control (log$_2$FC)")
    ax.set_ylabel(r"Recovered vs. control (log$_2$FC)")
    ax.set_title(f"{summary['pct_reverted']:.0f}% of the resistance signature\n"
                 "reverses on drug withdrawal")
    ax.annotate("no reversal", (9.5, 9.5), fontsize=6, color=META_GREY,
                rotation=45, ha="center", va="bottom")
    ax.legend(loc="lower right", fontsize=6, handletextpad=0.2)
    set_frame(ax)
    fig.tight_layout()
    fig.savefig(out / "fig6_reversibility.png")
    plt.close(fig)
    return summary


FIGURES = [figure1, figure2, figure3, figure4, figure5, figure6]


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
    for fn in FIGURES:
        result = fn(root, out)
        print(f"[ok] {fn.__name__}")
        if isinstance(result, dict):
            for k, v in result.items():
                print(f"     {k}: {v}")
    print(f"\nFigures written to {out.resolve()}")


if __name__ == "__main__":
    main()
