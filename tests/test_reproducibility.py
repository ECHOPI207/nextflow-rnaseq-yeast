"""Re-run the differential expression step and check the committed tables.

The Salmon quantifications are in the repository, so the DE step can be redone
from a clone with no FASTQs and no Nextflow. If the committed tables ever stop
matching what the committed code produces from the committed inputs, that is
what this file is here to catch.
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
                                       check_exact=True, obj=col)


def test_de_summary_reproduces(rerun):
    committed = json.loads((HERE / "results" / "de" / "de_summary.json").read_text())
    fresh = json.loads((rerun / "de_summary.json").read_text())
    assert committed == fresh, "the committed DE summary is what this code produces"
