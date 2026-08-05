"""Regenerate the manuscript tables and key numeric claims (SG_1 excluded).

DEG counts come from pydeseq2 (SG_1-excluded design) and enrichment-term
counts from GSEApy/Enrichr, matching the primary analysis reported in the
manuscript. Enrichment queries the Enrichr web service (needs internet).

Usage:
    python src/make_tables.py --result-dir /path/to/Result_... --out tables/
"""

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from analysis import (deg_counts, enrich, reversibility, run_deseq,  # noqa: E402
                      sg1_sensitivity, sig_gene_names)
from data_io import (COMPARISON_NAMES, VS_NT, count_das_events,  # noqa: E402
                     count_fusions, load_snp_function)

PADJ = 0.05


def table1_degs(results):
    """Table 1 -- DEG counts per comparison (SG_1-excluded pydeseq2)."""
    label = {
        "DMvsNT": "DM vs NT (vehicle)",
        "SGvsNT": "SG vs NT (resistant)",
        "RYvsNT": "RY vs NT (recovered)",
        "SGvsDM": "SG vs DM (resistant vs vehicle)",
        "RYvsDM": "RY vs DM (recovered vs vehicle)",
    }
    rows = []
    for name in COMPARISON_NAMES:
        total, up, dn = deg_counts(results[name])
        rows.append({"Comparison": label[name], "Up-regulated": up,
                     "Down-regulated": dn, "Total DEGs": total})
    return pd.DataFrame(rows)


def table2_enrichment(enrich_by_comp):
    """Table 2 -- number of significantly enriched GO-BP / KEGG terms."""
    rows = []
    for comp in VS_NT:
        row = {"Comparison": comp.replace("vs", " vs ")}
        for direction in ("up", "down"):
            res = enrich_by_comp[(comp, direction)]
            if len(res) == 0:
                go = kegg = 0
            else:
                sig = res[res["Adjusted P-value"] < PADJ]
                go = int((sig["Gene_set"] == "GO_Biological_Process_2021").sum())
                kegg = int((sig["Gene_set"] == "KEGG_2019_Mouse").sum())
            row[f"GO {direction}"] = go
            row[f"KEGG {direction}"] = kegg
        rows.append(row)
    return pd.DataFrame(rows)


def table_genomic_stability(root):
    """Supplementary -- SNV burden, DAS events, fusion counts."""
    snp = load_snp_function(root)
    snp["group"] = snp["sample"].str.split("_").str[0]
    burden = (snp.groupby("group")[["MISSENSE", "NONSENSE", "SILENT"]]
              .mean().round(0).astype(int).reset_index())

    das = pd.DataFrame([
        dict(comparison=c, **count_das_events(root, c))
        for c in ["DMvsNT", "SGvsNT", "RYvsNT", "SGvsDM", "RYvsDM"]])

    fus = pd.DataFrame(sorted(count_fusions(root).items()),
                       columns=["sample", "n_fusions"])
    return burden, das, fus


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--result-dir", required=True)
    ap.add_argument("--out", default="tables")
    args = ap.parse_args()

    root = Path(args.result_dir)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    # Differential expression for all five contrasts (SG_1 excluded).
    print("[..] running pydeseq2 (SG_1 excluded) for all comparisons ...")
    results = {name: run_deseq(root, name[:2], name[-2:])
               for name in COMPARISON_NAMES}

    t1 = table1_degs(results)
    t1.to_csv(out / "table1_deg_counts.csv", index=False)

    # Enrichment for the three vs-NT contrasts (GSEApy/Enrichr).
    print("[..] running GSEApy/Enrichr for vs-NT contrasts ...")
    enrich_by_comp = {
        (comp, d): enrich(sig_gene_names(results[comp], d))
        for comp in VS_NT for d in ("up", "down")}
    t2 = table2_enrichment(enrich_by_comp)
    t2.to_csv(out / "table2_enrichment_counts.csv", index=False)

    burden, das, fus = table_genomic_stability(root)
    burden.to_csv(out / "supp_snv_burden.csv", index=False)
    das.to_csv(out / "supp_das_events.csv", index=False)
    fus.to_csv(out / "supp_fusion_counts.csv", index=False)

    # Reversibility (SG_1-excluded pydeseq2 results).
    sig, summary = reversibility(results["SGvsNT"], results["RYvsNT"])
    sig.to_csv(out / "supp_reversibility_per_gene.csv", index=False)
    with open(out / "key_numbers.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    # SG_1 inclusion sensitivity analysis (Supplementary).
    print("[..] running SG_1 inclusion sensitivity analysis ...")
    sens = sg1_sensitivity(root)
    sens_tbl = pd.DataFrame([
        {"Analysis": "SG vs NT - all 3 replicates (n=3)",
         "Total DEGs": sens["n3_included"][0], "Up": sens["n3_included"][1],
         "Down": sens["n3_included"][2]},
        {"Analysis": "SG vs NT - SG_1 excluded (n=2, primary)",
         "Total DEGs": sens["n2_excluded"][0], "Up": sens["n2_excluded"][1],
         "Down": sens["n2_excluded"][2]},
    ])
    sens_tbl.to_csv(out / "supp_sg1_sensitivity.csv", index=False)
    sens_meta = {"lfc_correlation": sens["lfc_correlation"],
                 "sign_agreement_pct": sens["sign_agreement_pct"]}
    with open(out / "sg1_sensitivity_meta.json", "w") as fh:
        json.dump(sens_meta, fh, indent=2)

    print(t1.to_string(index=False))
    print()
    print(t2.to_string(index=False))
    print("\nReversibility summary:")
    for k, v in summary.items():
        print(f"  {k}: {v}")
    print("\nSG_1 sensitivity:")
    print(sens_tbl.to_string(index=False))
    print(f"  LFC correlation (n2 vs n3): {sens['lfc_correlation']}")
    print(f"  sign agreement: {sens['sign_agreement_pct']}%")
    print(f"\nTables written to {out.resolve()}")


if __name__ == "__main__":
    main()
