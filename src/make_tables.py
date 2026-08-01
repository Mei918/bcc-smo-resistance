"""Regenerate the manuscript tables and the key numeric claims as CSV/JSON.

Usage:
    python src/make_tables.py --result-dir /path/to/Result_... --out tables/
"""

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))

from analysis import reversibility  # noqa: E402
from data_io import (VS_NT, count_das_events, count_fusions, load_diff_stat,
                     load_enrichment, load_snp_function)  # noqa: E402

ENRICH_KINDS = ["GO", "KEGG", "Reactome"]


def table1_degs(root):
    """Table 1 -- DEG counts per comparison (pipeline threshold)."""
    stat = load_diff_stat(root)
    label = {
        "DMvsNT": "DM vs NT (vehicle)",
        "SGvsNT": "SG vs NT (resistant)",
        "RYvsNT": "RY vs NT (recovered)",
        "SGvsDM": "SG vs DM (resistant vs vehicle)",
        "RYvsDM": "RY vs DM (recovered vs vehicle)",
    }
    out = stat.assign(Comparison=stat["compare"].map(label))
    return out[["Comparison", "up", "down", "all"]].rename(
        columns={"up": "Up-regulated", "down": "Down-regulated", "all": "Total DEGs"})


def table2_enrichment(root):
    """Table 2 -- number of significantly enriched terms per comparison."""
    rows = []
    for comp in VS_NT:
        row = {"Comparison": comp.replace("vs", " vs ")}
        for kind in ENRICH_KINDS:
            for direction in ("UP", "DOWN"):
                df = load_enrichment(root, kind, comp, direction)
                row[f"{kind} {direction.lower()}"] = 0 if df is None else len(df)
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

    t1 = table1_degs(root)
    t1.to_csv(out / "table1_deg_counts.csv", index=False)

    t2 = table2_enrichment(root)
    t2.to_csv(out / "table2_enrichment_counts.csv", index=False)

    burden, das, fus = table_genomic_stability(root)
    burden.to_csv(out / "supp_snv_burden.csv", index=False)
    das.to_csv(out / "supp_das_events.csv", index=False)
    fus.to_csv(out / "supp_fusion_counts.csv", index=False)

    sig, summary = reversibility(root)
    sig.to_csv(out / "supp_reversibility_per_gene.csv", index=False)
    with open(out / "key_numbers.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    print(t1.to_string(index=False))
    print()
    print(t2.to_string(index=False))
    print("\nReversibility summary:")
    for k, v in summary.items():
        print(f"  {k}: {v}")
    print(f"\nTables written to {out.resolve()}")


if __name__ == "__main__":
    main()
