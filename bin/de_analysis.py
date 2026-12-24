"""Gene-level differential expression from Salmon quantifications.

Transcript estimated counts are summed to genes via tx2gene (length-scaled
aggregation is unnecessary here: one transcript per gene in this reference),
then DESeq2 (PyDESeq2) tests LowPi vs SC with Benjamini-Hochberg FDR.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# The textbook phosphate-starvation markers. They are reported every run,
# whether or not they reach significance, so the summary can never be read
# as if they had been tested and passed.
CANONICAL_PHO_MARKERS = {"YBR093C": "PHO5", "YHR136C": "SPL2", "YAR071W": "PHO11"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quant-dirs", nargs="+", required=True)
    ap.add_argument("--tx2gene", required=True)
    ap.add_argument("--samplesheet", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    out = Path(args.outdir)

    sheet = pd.read_csv(args.samplesheet)
    tx2gene = pd.read_csv(args.tx2gene, sep="\t", header=None,
                          names=["transcript", "gene"]).set_index("transcript")["gene"]

    gene_counts = {}
    mapping_rates = {}
    for qdir in args.quant_dirs:
        qdir = Path(qdir)
        sample = qdir.name
        quant = pd.read_csv(qdir / "quant.sf", sep="\t").set_index("Name")
        quant["gene"] = tx2gene.reindex(quant.index)
        gene_counts[sample] = quant.groupby("gene")["NumReads"].sum()
        meta = json.loads((qdir / "aux_info" / "meta_info.json").read_text())
        mapping_rates[sample] = round(float(meta["percent_mapped"]), 2)

    counts = pd.DataFrame(gene_counts).fillna(0).round().astype(int)
    counts = counts[sheet["sample"].tolist()]
    counts.to_csv(out / "gene_counts.csv")

    metadata = sheet.set_index("sample")[["condition"]]
    keep = counts.sum(axis=1) >= 10
    dds = DeseqDataSet(counts=counts[keep].T, metadata=metadata,
                       design="~condition", refit_cooks=True)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["condition", "LowPi", "SC"])
    stats.summary()
    res = stats.results_df.reset_index().rename(columns={"index": "gene"})
    # Sort by padj, then by gene name so ties cannot reorder between runs, and
    # write floats at full double precision with an explicit format: the same
    # inputs then give a byte-identical table instead of last-digit churn.
    res = res.sort_values(["padj", "gene"])
    res.to_csv(out / "de_results.csv", index=False, float_format="%.17g")

    norm = pd.DataFrame(dds.layers["normed_counts"], index=dds.obs_names,
                        columns=dds.var_names).T
    norm.to_csv(out / "normalized_counts.csv")

    sig = res[(res["padj"] < 0.05) & (res["log2FoldChange"].abs() > 1)]
    up = sig[sig["log2FoldChange"] > 0]
    down = sig[sig["log2FoldChange"] < 0]

    # DESeq2 leaves padj as NaN for genes dropped by independent filtering, so
    # "genes tested" overstates how many genes could reach significance at all.
    # The lowest baseMean that still carries a padj is where that filter landed.
    scored = res["padj"].notna()
    markers = []
    for gene_id, symbol in CANONICAL_PHO_MARKERS.items():
        row = res[res["gene"] == gene_id]
        if row.empty:
            markers.append({"gene": gene_id, "symbol": symbol,
                            "status": "absent from the count matrix"})
            continue
        r = row.iloc[0]
        markers.append({
            "gene": gene_id,
            "symbol": symbol,
            "baseMean": float(r["baseMean"]),
            "log2FoldChange": float(r["log2FoldChange"]),
            "pvalue": None if pd.isna(r["pvalue"]) else float(r["pvalue"]),
            "padj": None if pd.isna(r["padj"]) else float(r["padj"]),
            "in_significant_set": bool((sig["gene"] == gene_id).any()),
        })

    summary = {
        "genes_tested": int(keep.sum()),
        "genes_total": int(len(counts)),
        "genes_with_padj": int(scored.sum()),
        "genes_without_padj": int((~scored).sum()),
        "independent_filter_basemean_min": (
            round(float(res.loc[scored, "baseMean"].min()), 2) if scored.any() else None),
        "significant_padj05_lfc1": int(len(sig)),
        "up_in_lowpi": int(len(up)),
        "down_in_lowpi": int(len(down)),
        "canonical_pho_markers": markers,
        "mapping_rates_pct": mapping_rates,
        "library_sizes": {s: int(counts[s].sum()) for s in counts.columns},
        "significant_genes": sig.sort_values("log2FoldChange", ascending=False)[
            ["gene", "log2FoldChange", "padj"]].to_dict("records"),
        "top_up": up.sort_values("log2FoldChange", ascending=False)
                    .head(10)[["gene", "log2FoldChange", "padj"]].to_dict("records"),
        "top_down": down.sort_values("log2FoldChange")
                        .head(10)[["gene", "log2FoldChange", "padj"]].to_dict("records"),
    }
    (out / "de_summary.json").write_text(json.dumps(summary, indent=1, default=float))
    print(json.dumps({k: summary[k] for k in
                      ["genes_tested", "genes_with_padj", "genes_without_padj",
                       "independent_filter_basemean_min", "significant_padj05_lfc1",
                       "up_in_lowpi", "down_in_lowpi", "canonical_pho_markers"]}, indent=1))


if __name__ == "__main__":
    main()
