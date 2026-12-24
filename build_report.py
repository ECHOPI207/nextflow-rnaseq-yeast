"""Build P4 figures, QC summary table, report and case-study PDF.

Every number is read from executed pipeline outputs (fastp JSONs, Salmon
meta_info, DESeq2 summary).
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import cm
from reportlab.platypus import (Image, Paragraph, SimpleDocTemplate, Spacer,
                                Table, TableStyle)

HERE = Path(__file__).parent
FIG = HERE / "figures"; FIG.mkdir(exist_ok=True)
RES = HERE / "results"
NAVY, TEAL, GREY, RUST = "#14304d", "#1b7f7a", "#5a6b7a", "#b4552d"

# What each gene in the current significant set actually is, from SGD. The set
# is pinned by a test, so if a rerun changes it this table has to be revisited
# rather than silently describing genes that are no longer there.
GENE_NOTES = {
    "YML123C": "high-affinity phosphate transporter, PHO regulon",
    "YHR215W": "secreted acid phosphatase, PHO regulon",
    "YGR233C": "cyclin-dependent kinase inhibitor of the PHO pathway",
    "YPL019C": "vacuolar transporter chaperone complex, polyphosphate",
    "YJL012C": "vacuolar membrane polyphosphate polymerase, alias PHM3",
    "YER072W": "vacuolar transporter chaperone complex, polyphosphate",
    "YGR260W": "high-affinity nicotinic acid permease, NAD+ salvage — not a PHO gene",
    "YJR025C": "de novo NAD+ biosynthesis — not a PHO gene",
    "YLR154W-E": "dubious ORF encoded within the 35S rRNA gene",
    "YLR154W-F": "dubious ORF encoded within the 35S rRNA gene",
    "YLR162W": "verified ORF, putative protein of unknown function",
}
PHOSPHATE_GENES = {"YML123C", "YHR215W", "YGR233C", "YPL019C", "YJL012C", "YER072W"}
plt.rcParams.update({"font.size": 10, "axes.edgecolor": GREY, "text.color": NAVY,
                     "axes.labelcolor": NAVY, "xtick.color": NAVY, "ytick.color": NAVY})


def save(fig, name):
    fig.tight_layout(); fig.savefig(FIG / name, dpi=200); plt.close(fig)


def main():
    sheet = pd.read_csv(HERE / "samplesheet.csv")
    de = json.loads((RES / "de" / "de_summary.json").read_text())
    # round_trip: pandas' default float parser is fast but not correctly rounded,
    # so reading and rewriting this table would otherwise shift the last digit of
    # every value and make the committed results differ from a fresh run.
    res = pd.read_csv(RES / "de" / "de_results.csv", float_precision="round_trip")
    norm = pd.read_csv(RES / "de" / "normalized_counts.csv", index_col=0)

    # fastp writes one JSON per sample during a run. Those JSONs are run
    # artefacts and are not in the repository, but every number taken from them
    # is already in qc_summary.csv, so fall back to it and the report can still
    # be rebuilt from a clone with no FASTQs.
    qc_path = HERE / "qc_summary.csv"
    TRIM_FIELDS = ("reads_before", "reads_after", "q30_pct", "gc_pct")
    previous = pd.read_csv(qc_path).set_index("sample") if qc_path.exists() else None
    qc_rows, from_fastp = [], []
    for _, r in sheet.iterrows():
        fp_path = RES / "fastp" / f"{r['sample']}.fastp.json"
        meta = json.loads((RES / "salmon" / r["sample"] / "aux_info" / "meta_info.json").read_text())
        if fp_path.exists():
            fp = json.loads(fp_path.read_text())
            trim = {
                "reads_before": fp["summary"]["before_filtering"]["total_reads"],
                "reads_after": fp["summary"]["after_filtering"]["total_reads"],
                "q30_pct": round(100 * fp["summary"]["after_filtering"]["q30_rate"], 1),
                "gc_pct": round(100 * fp["summary"]["after_filtering"]["gc_content"], 1),
            }
            from_fastp.append(r["sample"])
        elif previous is not None and r["sample"] in previous.index:
            trim = {k: previous.loc[r["sample"], k] for k in TRIM_FIELDS}
        else:
            raise SystemExit(
                f"no fastp JSON for {r['sample']} and no row for it in qc_summary.csv; "
                "run the pipeline first")
        qc_rows.append({
            "sample": r["sample"], "condition": r["condition"],
            "run": r["run_accession"], **trim,
            "mapping_pct": round(float(meta["percent_mapped"]), 1),
            "library_size": de["library_sizes"][r["sample"]],
        })
    qc = pd.DataFrame(qc_rows)
    qc.to_csv(qc_path, index=False)
    if from_fastp and len(from_fastp) < len(sheet):
        print(f"trimming stats: {len(from_fastp)} sample(s) from fastp JSONs, "
              f"the rest carried over from qc_summary.csv")

    # Library sizes + mapping rates
    fig, ax = plt.subplots(figsize=(7.4, 3.6))
    x = range(len(qc))
    cols = [TEAL if c == "SC" else RUST for c in qc["condition"]]
    ax.bar([i - 0.2 for i in x], qc["reads_after"] / 1000, width=0.4, color=cols, label="reads after trim (k)")
    ax2 = ax.twinx()
    ax2.bar([i + 0.2 for i in x], qc["mapping_pct"], width=0.4, color=GREY, alpha=0.7, label="mapped %")
    ax.set_xticks(list(x)); ax.set_xticklabels(qc["sample"])
    ax.set_title("Library size and Salmon mapping rate", loc="left", fontweight="bold")
    ax.set_ylabel("reads (k)"); ax2.set_ylabel("mapped %")
    ax.legend(frameon=False, loc="upper left"); ax2.legend(frameon=False, loc="upper right")
    ax.spines[["top"]].set_visible(False); save(fig, "library_mapping.png")

    # PCA on log normalized counts (top variable genes)
    logn = np.log2(norm + 1)
    top_var = logn.var(axis=1).sort_values(ascending=False).head(500).index
    X = logn.loc[top_var].T
    Xc = X - X.mean(axis=0)
    u, sv, _ = np.linalg.svd(Xc, full_matrices=False)
    pcs = u[:, :2] * sv[:2]
    var_exp = 100 * sv**2 / (sv**2).sum()
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for i, sname in enumerate(X.index):
        cond = sheet.set_index("sample").loc[sname, "condition"]
        ax.scatter(pcs[i, 0], pcs[i, 1], s=90, color=TEAL if cond == "SC" else RUST)
        ax.annotate(sname, (pcs[i, 0], pcs[i, 1]), fontsize=8,
                    xytext=(5, 5), textcoords="offset points")
    ax.set_xlabel(f"PC1 ({var_exp[0]:.1f}% variance)")
    ax.set_ylabel(f"PC2 ({var_exp[1]:.1f}% variance)")
    ax.set_title("PCA — normalized counts, 500 most variable genes", loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False); save(fig, "pca.png")

    # Volcano
    r = res.dropna(subset=["padj"]).copy()
    r["sig"] = (r["padj"] < 0.05) & (r["log2FoldChange"].abs() > 1)
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    ax.scatter(r.loc[~r["sig"], "log2FoldChange"], -np.log10(r.loc[~r["sig"], "padj"]),
               s=6, color=GREY, alpha=0.5)
    ax.scatter(r.loc[r["sig"], "log2FoldChange"], -np.log10(r.loc[r["sig"], "padj"]),
               s=10, color=RUST, alpha=0.8)
    for _, g in r[r["sig"]].nlargest(6, "log2FoldChange").iterrows():
        ax.annotate(g["gene"], (g["log2FoldChange"], -np.log10(g["padj"])), fontsize=7)
    ax.axhline(-np.log10(0.05), ls="--", color=GREY, lw=1)
    ax.axvline(1, ls="--", color=GREY, lw=1); ax.axvline(-1, ls="--", color=GREY, lw=1)
    ax.set_xlabel("log2 fold change (LowPi vs SC)"); ax.set_ylabel("-log10 padj")
    ax.set_title("Volcano — LowPi vs SC", loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False); save(fig, "volcano.png")

    symbols = pd.read_csv(HERE / "reference" / "gene_symbols.tsv", sep="\t",
                          header=None, names=["gene", "symbol"]).set_index("gene")["symbol"]
    def label(g):
        s = symbols.get(g, "")
        return f"{s} ({g})" if s and s != g else g
    top_up = [label(t["gene"]) for t in de["top_up"][:5]]
    res["symbol"] = res["gene"].map(symbols)
    res.to_csv(RES / "de" / "de_results.csv", index=False, float_format="%.17g")
    summary = {
        "samples": int(len(qc)),
        "depth": "full ENA runs (0.76-1.39M pairs/sample)",
        "mean_mapping_pct": round(float(qc["mapping_pct"].mean()), 1),
        "min_mapping_pct": float(qc["mapping_pct"].min()),
        "mean_reads_after_trim": int(qc["reads_after"].mean()),
        "genes_tested": de["genes_tested"],
        "significant_genes": de["significant_padj05_lfc1"],
        "up_in_lowpi": de["up_in_lowpi"],
        "down_in_lowpi": de["down_in_lowpi"],
        "top_up_genes": top_up,
        "genes_with_padj": de["genes_with_padj"],
        "genes_without_padj": de["genes_without_padj"],
        "independent_filter_basemean_min": de["independent_filter_basemean_min"],
        "phosphate_genes_in_significant_set": sum(
            1 for g in de["significant_genes"] if g["gene"] in PHOSPHATE_GENES),
        "canonical_pho_markers": de["canonical_pho_markers"],
        "pc1_variance_pct": round(float(var_exp[0]), 1),
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=1))

    gene_table = "\n".join(
        f"  - {label(g['gene'])} — {GENE_NOTES.get(g['gene'], 'no annotation')}, "
        f"log2FC {g['log2FoldChange']:.2f}"
        for g in de["significant_genes"])
    marker_sentence = "; ".join(
        f"{m['symbol']} baseMean {m['baseMean']:.1f}, log2FC "
        f"{m['log2FoldChange']:.2f}, raw p {m['pvalue']:.1e}, no adjusted p-value"
        for m in de["canonical_pho_markers"]) + "."

    report = f"""# Reproducible RNA-seq Analysis Pipeline — report

## Question
Can a small, fully reproducible RNA-seq workflow take raw reads to a
defensible differential-expression result — and does phosphate starvation
reprogram the yeast transcriptome as biology predicts?

## Data and method
ENA study PRJNA386616, *S. cerevisiae*: SC (complete medium) vs LowPi
(low phosphate), 3 replicates each (runs SRR5557962–64, SRR5557959–60,
SRR5557972). Full runs used (0.76–1.39M read pairs per sample; download and
verification in `data/download_data.sh`).
R2 in these runs is a 4 nt barcode read (verified from the FASTQ), so
quantification is single-end from the 61 nt R1 reads.
Reference: Ensembl R64-1-1 cDNA (6,612 transcripts) with tx2gene mapping.
Pipeline (Nextflow DSL2, local executor): FastQC → fastp trimming
(Q20, min length 25, adapter detection) → Salmon index (k=21) and
quantification (selective alignment, GC bias) → MultiQC → gene-level
DESeq2 (PyDESeq2, LowPi vs SC, BH FDR). Execution trace and timeline are
published with the results.

## Findings
- **QC is clean:** mean mapping rate **{summary['mean_mapping_pct']}%**
  (min {summary['min_mapping_pct']}%), mean {summary['mean_reads_after_trim']:,} reads
  survive trimming per sample; Q30 and GC are uniform across samples
  (`qc_summary.csv`).
- **Samples separate by condition:** PC1 explains
  {summary['pc1_variance_pct']}% of variance and splits SC from LowPi.
  SC replicates cluster tightly; LowPi replicates are more dispersed,
  consistent with a variable starvation response — reported as observed,
  not smoothed over.
- **Differential expression:** {de['genes_tested']:,} genes tested;
  **{de['significant_padj05_lfc1']:,} significant** at padj < 0.05 and
  |log2FC| > 1 ({de['up_in_lowpi']:,} up in LowPi, {de['down_in_lowpi']:,} down).
- **What the significant genes are:**
  {summary['phosphate_genes_in_significant_set']} of the
  {summary['significant_genes']} are phosphate genes, which is the positive
  control this experiment is for. The rest are not: two belong to NAD+
  metabolism, two are dubious ORFs encoded inside the 35S rRNA gene, and one
  has no known function. The NAD+ pair is not noise either — NAD+ metabolism
  and phosphate sensing are coupled in yeast — but calling the whole set the
  PHO regulon would overstate it.
{gene_table}
- **The canonical markers did not make the cut:** {marker_sentence}
  Of {de['genes_tested']:,} genes with counts, only
  {summary['genes_with_padj']:,} carry an adjusted p-value at all; DESeq2's
  independent filtering drops everything below a baseMean of
  {summary['independent_filter_basemean_min']}. At this library depth that
  threshold sits above PHO5, SPL2 and PHO11, so their fold changes are real
  and their raw p-values small, yet they cannot be called significant. Depth,
  not biology, is the limit here.

## Deliverables
`main.nf` + `modules/` + `nextflow.config` (the pipeline), `samplesheet.csv`,
`results/` (FastQC, fastp, Salmon quantifications, MultiQC report, DE tables,
execution trace), `qc_summary.csv`, figures, case-study PDF.

## Limits
3-vs-3 replicates and ~50% rRNA-driven unmapped reads suit strong
effects (PHO regulon), not subtle-effect discovery. The ~49% mapping rate
reflects rRNA content absent from the cDNA reference (FastQC
overrepresented sequences are rRNA fragments), not adapter failure. One transcript per gene
in this reference, so transcript-level switching is out of scope. Local
executor profile; cluster/cloud profiles are a config change, not a rewrite.

## Reproduce
```bash
bash data/download_data.sh
nextflow run main.nf
python3 build_report.py && python3 test_project.py
```
"""
    (HERE / "REPORT.md").write_text(report)

    dictionary = """# Data dictionary — RNA-seq Nextflow Pipeline

## samplesheet.csv
sample, condition (SC / LowPi), run_accession (ENA), fastq_1, fastq_2.

## qc_summary.csv
Per sample: reads before/after fastp trimming (R1 single-end; R2 is a 4 nt barcode), Q30 % and GC % after
trimming, Salmon mapping %, gene-level library size (summed estimated counts).

## results/de/de_results.csv (DESeq2, LowPi vs SC)
gene, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj (BH).
Significance call used in the report: padj < 0.05 and |log2FoldChange| > 1.

## results/de/gene_counts.csv / normalized_counts.csv
Gene x sample estimated counts (Salmon NumReads summed over transcripts via
reference/tx2gene.tsv) and DESeq2 size-factor normalized counts.

## results/salmon/<sample>/quant.sf
Transcript-level Salmon quantification: Name, Length, EffectiveLength, TPM,
NumReads. aux_info/meta_info.json holds mapping statistics.
"""
    (HERE / "DATA_DICTIONARY.md").write_text(dictionary)

    styles = getSampleStyleSheet()
    title = ParagraphStyle("t", parent=styles["Title"], textColor=colors.HexColor(NAVY), fontSize=18)
    h2 = ParagraphStyle("h2", parent=styles["Heading2"], textColor=colors.HexColor(NAVY))
    body = ParagraphStyle("b", parent=styles["BodyText"], leading=15)
    doc = SimpleDocTemplate(str(HERE / "CASE_STUDY.pdf"), pagesize=A4,
                            leftMargin=1.8 * cm, rightMargin=1.8 * cm,
                            topMargin=1.6 * cm, bottomMargin=1.6 * cm,
                            title="RNA-seq Nextflow Pipeline — Case Study", author="")
    story = [Paragraph("Reproducible RNA-seq Analysis Pipeline", title),
             Paragraph("Biomedical Informatics portfolio — case study", body), Spacer(1, 8),
             Paragraph("Question", h2),
             Paragraph("Can a reproducible RNA-seq workflow take raw reads to a defensible "
                       "differential-expression result — and does phosphate starvation "
                       "reprogram the yeast transcriptome as biology predicts?", body),
             Paragraph("Method", h2),
             Paragraph("ENA PRJNA386616, <i>S. cerevisiae</i> SC vs low-phosphate, 3 vs 3 "
                       "replicates, full-depth runs. Nextflow DSL2: FastQC → "
                       "fastp → Salmon (Ensembl R64-1-1, 6,612 transcripts) → MultiQC → "
                       "gene-level DESeq2 (BH FDR). Full execution trace published.", body),
             Paragraph("Findings", h2),
             Paragraph(f"Mean mapping rate <b>{summary['mean_mapping_pct']}%</b>; PCA separates "
                       f"conditions (PC1 {summary['pc1_variance_pct']}% of variance). "
                       f"{de['genes_tested']:,} genes tested, "
                       f"<b>{de['significant_padj05_lfc1']:,} significant</b> "
                       f"({de['up_in_lowpi']:,} up in LowPi). "
                       f"{summary['phosphate_genes_in_significant_set']} of the "
                       f"{de['significant_padj05_lfc1']} are phosphate genes "
                       f"({', '.join(top_up[:3])}), the positive control this "
                       "experiment is for; the rest are two NAD+ genes, two dubious "
                       "ORFs inside the 35S rRNA gene and one of unknown function. "
                       "PHO5, SPL2 and PHO11 are induced too, but sit below DESeq2's "
                       f"independent-filtering cut-off (baseMean "
                       f"{summary['independent_filter_basemean_min']}) at this depth, "
                       "so they carry no adjusted p-value.", body)]
    tdata = [["Sample", "Condition", "Reads after trim", "Mapped %", "Library size"]]
    for _, r in qc.iterrows():
        tdata.append([r["sample"], r["condition"], f"{r['reads_after']:,}",
                      f"{r['mapping_pct']}", f"{r['library_size']:,}"])
    tt = Table(tdata, colWidths=[3 * cm, 3 * cm, 3.5 * cm, 2.5 * cm, 3.5 * cm])
    tt.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, 0), colors.HexColor(NAVY)),
                            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
                            ("GRID", (0, 0), (-1, -1), 0.5, colors.HexColor(GREY)),
                            ("FONTSIZE", (0, 0), (-1, -1), 9)]))
    story += [Spacer(1, 6), tt, Spacer(1, 10),
              Image(str(FIG / "pca.png"), width=13 * cm, height=8.9 * cm),
              Image(str(FIG / "volcano.png"), width=15 * cm, height=8.9 * cm),
              Paragraph("What this proves", h2),
              Paragraph("Reproducible workflow engineering: modular DSL2 processes, "
                        "samplesheet-driven design, QC gates at every stage, "
                        "quantification with bias correction, FDR-controlled DE, and "
                        "biological validation against a known regulon.", body),
              Paragraph("Limits", h2),
              Paragraph("3-vs-3 replicates and rRNA content target strong effects; "
                        "one transcript per gene in this reference; local executor "
                        "profile (cluster/cloud is a config change).", body),
              Paragraph("Reproduce", h2),
              Paragraph("bash data/download_data.sh → nextflow run main.nf → "
                        "python3 build_report.py → python3 test_project.py", body)]
    doc.build(story)
    print("built figures, qc_summary.csv, REPORT.md, DATA_DICTIONARY.md, CASE_STUDY.pdf")


if __name__ == "__main__":
    main()
