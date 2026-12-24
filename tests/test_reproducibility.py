"""Re-run the differential expression step and check the committed tables.

The Salmon quantifications are in the repository, so the DE step can be redone
from a clone with no FASTQs and no Nextflow. If the committed tables ever stop
matching what the committed code produces from the committed inputs, that is
what this file is here to catch.

The comparison is to a relative tolerance of 1e-9 rather than bit-exact. On one
machine the pinned versions give byte-identical output, but the same code on a
different CPU and a different BLAS build lands a few units in the last place
away: observed differences are around 5e-15 relative, which is floating-point
noise and not a change in the result. A tolerance of 1e-9 is still far tighter
than anything that could alter a gene call.
"""
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

pytest.importorskip("pydeseq2", reason="pydeseq2 is pinned in requirements.txt")

HERE = Path(__file__).resolve().parents[1]
SAMPLES = ["SC_R1", "SC_R2", "SC_R3", "LowPi_R1", "LowPi_R2", "LowPi_R3"]
NUMERIC = ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
RTOL = 1e-9


@pytest.fixture(scope="module")
def rerun(tmp_path_factory):
    out = tmp_path_factory.mktemp("de")
    cmd = [sys.executable, str(HERE / "bin" / "de_analysis.py"),
           "--quant-dirs", *[str(HERE / "results" / "salmon" / s) for s in SAMPLES],
           "--tx2gene", str(HERE / "reference" / "tx2gene.tsv"),
           "--samplesheet", str(HERE / "samplesheet.csv"),
           "--outdir", str(out)]
    done = subprocess.run(cmd, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-2000:]
    return out


def test_de_table_reproduces(rerun):
    read = dict(float_precision="round_trip")
    committed = pd.read_csv(HERE / "results" / "de" / "de_results.csv", **read).set_index("gene").sort_index()
    fresh = pd.read_csv(rerun / "de_results.csv", **read).set_index("gene").sort_index()
    assert committed.index.equals(fresh.index), "same genes"
    for col in NUMERIC:
        assert committed[col].isna().equals(fresh[col].isna()), f"{col}: same genes left untested"
        pd.testing.assert_series_equal(committed[col].dropna(), fresh[col].dropna(),
                                       rtol=RTOL, atol=0, obj=col)


def test_de_summary_reproduces(rerun):
    committed = json.loads((HERE / "results" / "de" / "de_summary.json").read_text())
    fresh = json.loads((rerun / "de_summary.json").read_text())
    assert committed.keys() == fresh.keys()

    counts = ["genes_tested", "genes_total", "genes_with_padj", "genes_without_padj",
              "significant_padj05_lfc1", "up_in_lowpi", "down_in_lowpi"]
    for key in counts:
        assert committed[key] == fresh[key], key
    assert committed["library_sizes"] == fresh["library_sizes"]
    assert committed["mapping_rates_pct"] == fresh["mapping_rates_pct"]
    assert committed["independent_filter_basemean_min"] == pytest.approx(
        fresh["independent_filter_basemean_min"], rel=RTOL)

    for key in ("significant_genes", "top_up", "top_down"):
        assert [g["gene"] for g in committed[key]] == [g["gene"] for g in fresh[key]], key
        for a, b in zip(committed[key], fresh[key]):
            assert a["log2FoldChange"] == pytest.approx(b["log2FoldChange"], rel=RTOL)
            assert a["padj"] == pytest.approx(b["padj"], rel=RTOL)

    assert ([m["symbol"] for m in committed["canonical_pho_markers"]]
            == [m["symbol"] for m in fresh["canonical_pho_markers"]])
    for a, b in zip(committed["canonical_pho_markers"], fresh["canonical_pho_markers"]):
        assert a["in_significant_set"] == b["in_significant_set"], a["symbol"]
        assert a["padj"] is None and b["padj"] is None, a["symbol"]
        for key in ("baseMean", "log2FoldChange", "pvalue"):
            assert a[key] == pytest.approx(b[key], rel=RTOL), f"{a['symbol']} {key}"
