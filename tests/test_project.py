"""Offline verification tests for the RNA-seq Nextflow pipeline outputs."""
import json
from pathlib import Path

import pandas as pd
import pytest

HERE = Path(__file__).resolve().parents[1]

PIPELINE_FILES = ["main.nf", "nextflow.config", "modules/fastqc.nf", "modules/fastp.nf",
                  "modules/salmon.nf", "modules/multiqc.nf", "modules/deseq2.nf",
                  "samplesheet.csv", "bin/de_analysis.py", "data/download_data.sh",
                  "reference/tx2gene.tsv"]

@pytest.mark.parametrize("f", PIPELINE_FILES)
def test_pipeline_file_exists(f):
    assert (HERE / f).exists(), f"pipeline file {f} exists"

@pytest.fixture(scope="module")
def sheet():
    return pd.read_csv(HERE / "samplesheet.csv")

def test_samplesheet(sheet):
    assert len(sheet) == 6 and set(sheet["condition"]) == {"SC", "LowPi"}

def test_quant_files(sheet):
    for _, r in sheet.iterrows():
        q = HERE / "results" / "salmon" / r["sample"] / "quant.sf"
        assert q.exists(), f"quant.sf exists for {r['sample']}"
        quant = pd.read_csv(q, sep="\t")
        assert len(quant) == 6571, f"{r['sample']} quant covers 6,571 indexed transcripts"
        assert quant["NumReads"].sum() > 100000, f"{r['sample']} library size sane"

@pytest.fixture(scope="module")
def qc():
    return pd.read_csv(HERE / "qc_summary.csv")

def test_mapping_rates(qc):
    assert (qc["mapping_pct"] > 40).all(), "all mapping rates above 40% (observed 46-51%)"

def test_trimming_never_adds_reads(qc):
    assert (qc["reads_after"] <= qc["reads_before"]).all()

@pytest.fixture(scope="module")
def de():
    return pd.read_csv(HERE / "results" / "de" / "de_results.csv")

def test_de_schema(de):
    assert {"gene", "log2FoldChange", "padj"} <= set(de.columns)

def test_deg_set_exists(de):
    sig = de[(de["padj"] < 0.05) & (de["log2FoldChange"].abs() > 1)]
    assert len(sig) >= 10, "a real DEG set exists"

def test_pho_regulon_induced(de):
    sig = de[(de["padj"] < 0.05) & (de["log2FoldChange"].abs() > 1)]
    symbols = pd.read_csv(HERE / "reference" / "gene_symbols.tsv", sep="\t",
                          header=None, names=["gene", "symbol"]).set_index("gene")["symbol"]
    pho = {"PHO5", "PHO84", "PHO89", "PHO11", "PHO12", "PHO3", "PHO8", "SPL2"}
    up_symbols = {symbols.get(g, g) for g in sig.loc[sig["log2FoldChange"] > 0, "gene"]}
    hits = pho & up_symbols
    assert len(hits) >= 2, f"PHO regulon induced in LowPi (found {sorted(hits)})"

def test_summary_matches_tables(de, qc):
    s = json.loads((HERE / "summary.json").read_text())
    sig = de[(de["padj"] < 0.05) & (de["log2FoldChange"].abs() > 1)]
    assert s["significant_genes"] == len(sig)
    assert abs(s["mean_mapping_pct"] - qc["mapping_pct"].mean()) < 0.2

@pytest.mark.parametrize("f", ["CASE_STUDY.pdf", "REPORT.md", "DATA_DICTIONARY.md", "README.md",
                               "figures/pca.png", "figures/volcano.png", "figures/library_mapping.png",
                               "results/multiqc/multiqc_report.html", "results/pipeline_trace.txt"])
def test_deliverable_exists(f):
    assert (HERE / f).exists(), f"deliverable {f} exists"
