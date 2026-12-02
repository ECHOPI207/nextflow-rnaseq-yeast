"""Offline verification tests for the RNA-seq Nextflow pipeline outputs."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent


def check(cond, msg):
    print(("PASS" if cond else "FAIL"), "-", msg)
    if not cond:
        raise AssertionError(msg)


def main():
    for f in ["main.nf", "nextflow.config", "modules/fastqc.nf", "modules/fastp.nf",
              "modules/salmon.nf", "modules/multiqc.nf", "modules/deseq2.nf",
              "samplesheet.csv", "bin/de_analysis.py", "data/download_data.sh",
              "reference/tx2gene.tsv"]:
        check((HERE / f).exists(), f"pipeline file {f} exists")

    sheet = pd.read_csv(HERE / "samplesheet.csv")
    check(len(sheet) == 6 and set(sheet["condition"]) == {"SC", "LowPi"},
          "samplesheet: 6 samples, 2 conditions")
    for _, r in sheet.iterrows():
        q = HERE / "results" / "salmon" / r["sample"] / "quant.sf"
        check(q.exists(), f"quant.sf exists for {r['sample']}")
        quant = pd.read_csv(q, sep="\t")
        check(len(quant) == 6571, f"{r['sample']} quant covers 6,571 indexed transcripts")
        check(quant["NumReads"].sum() > 100000, f"{r['sample']} library size sane")

    qc = pd.read_csv(HERE / "qc_summary.csv")
    check((qc["mapping_pct"] > 40).all(), "all mapping rates above 40% (observed 46-51%)")
    check((qc["reads_after"] <= qc["reads_before"]).all(), "trimming never adds reads")

    res = pd.read_csv(HERE / "results" / "de" / "de_results.csv")
    check({"gene", "log2FoldChange", "padj"} <= set(res.columns), "DE table schema")
    sig = res[(res["padj"] < 0.05) & (res["log2FoldChange"].abs() > 1)]
    check(len(sig) >= 10, "a real DEG set exists")
    symbols = pd.read_csv(HERE / "reference" / "gene_symbols.tsv", sep="\t",
                          header=None, names=["gene", "symbol"]).set_index("gene")["symbol"]
    pho = {"PHO5", "PHO84", "PHO89", "PHO11", "PHO12", "PHO3", "PHO8", "SPL2"}
    up_symbols = {symbols.get(g, g) for g in sig.loc[sig["log2FoldChange"] > 0, "gene"]}
    hits = pho & up_symbols
    check(len(hits) >= 2, f"PHO regulon induced in LowPi (found {sorted(hits)})")

    s = json.loads((HERE / "summary.json").read_text())
    check(s["significant_genes"] == len(sig), "summary DEG count matches DE table")
    check(abs(s["mean_mapping_pct"] - qc["mapping_pct"].mean()) < 0.2,
          "summary mapping rate matches QC table")
    for f in ["CASE_STUDY.pdf", "REPORT.md", "DATA_DICTIONARY.md", "README.md",
              "figures/pca.png", "figures/volcano.png", "figures/library_mapping.png",
              "results/multiqc/multiqc_report.html", "results/pipeline_trace.txt"]:
        check((HERE / f).exists(), f"deliverable {f} exists")
    print("\nAll P4 tests passed.")


if __name__ == "__main__":
    main()
