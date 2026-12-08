#!/usr/bin/env python3
# ABOUTME: Replays the detection filters one at a time and counts true and false calls after each,
# ABOUTME: giving the per-stage table and the precision values reported in the paper.

# Run after the pipeline, from scripts/, with the same cohort files the classification used. The
# calls, labels and thresholds are the classifier's own (classify_hotspot_detections.py and
# fragment_geometry.py are imported, not re-implemented), so this table cannot disagree with
# hotspot_detection_classification.tsv about which calls pass.
#
# The canonical filter and the I/L collapse are a single step in the pipeline
# (filter_canonical_peptides.sh collapses both operands), so to count them separately the
# variant-peptide list is rebuilt twice here, once literal and once collapsed. The collapsed
# rebuild must equal the pipeline's non_canonical_peptide_headers.txt, or the script stops.
#
# --exclude-samples drops samples before anything is counted. The paper uses it to leave out
# samples whose calls cannot be scored: pooled injections, and samples with no genomic data.

import argparse
import os
import sys

import pandas as pd
import pyarrow.parquet as pq

import classify_hotspot_detections as ch
import fragment_geometry as fg
import run_samples

CLASSES = ["TP", "POOL_TP", "FP", "POOL_FP"]
TRUE_CLASSES = ("TP", "POOL_TP")


def read_proteins(fasta):
    """FASTA -> one sequence per protein, records cut on lines beginning with '>'."""
    prots, cur = [], []
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    prots.append("".join(cur))
                cur = []
            else:
                cur.append(line.strip())
    if cur:
        prots.append("".join(cur))
    return prots


def build_peptide_lists(peptide_fasta, proteome, out_literal, out_collapsed):
    """Write the non-canonical variant-peptide headers with and without the I/L collapse.

    Variant entries are recognised by the ':<count>' suffix every variant accession carries, as
    in the pipeline's own list. Proteins are joined on a newline, which no peptide contains, so a
    peptide straddling two proteins cannot match: the same test filter_canonical_peptides.sh makes.
    """
    db = "\n".join(read_proteins(proteome))
    db_il = db.replace("I", "L")

    entries, header = [], None
    with open(peptide_fasta) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                header = line[1:]
            elif header is not None:
                if ":" in header:
                    entries.append((header, line))
                header = None

    seqs = {s for _, s in entries}
    literal = {s: s in db for s in seqs}
    collapsed = {s: s.replace("I", "L") in db_il for s in seqs}
    for path, canonical in ((out_literal, literal), (out_collapsed, collapsed)):
        with open(path, "w") as fh:
            for h, s in entries:
                if not canonical[s]:
                    fh.write(h + "\n")


def aggregate(df, qvalue):
    """Precursor x run rows -> one row per mutation x sample call, as the classifier aggregates."""
    cols = ["Gene", "Protein.Change", "Sample", "Classification", "N_Runs_STRICT",
            "N_Runs_Unfiltered", "Frag_Specificity", "N_Precursors"]
    recs = []
    for (gene, pc, sample, cls), grp in df.groupby(
            ["Gene", "Protein.Change", "Sample", "Classification"]):
        recs.append({
            "Gene": gene, "Protein.Change": pc, "Sample": sample, "Classification": cls,
            "N_Runs_STRICT": grp.loc[grp["Q.Value"] <= qvalue, "Run"].nunique(),
            "N_Runs_Unfiltered": grp["Run"].nunique(),
            "Frag_Specificity": grp["Frag_Specificity"].max(),
            "N_Precursors": grp["Precursor.Id"].nunique(),
        })
    return pd.DataFrame(recs, columns=cols)


def tally(stage, calls):
    row = {"stage": stage, "calls": len(calls)}
    for c in CLASSES:
        row[c] = int((calls["Classification"] == c).sum())
    row["true"] = row["TP"] + row["POOL_TP"]
    row["false"] = row["FP"] + row["POOL_FP"]
    row["precision"] = round(row["true"] / row["calls"], 3) if row["calls"] else float("nan")
    return row


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="Count true and false calls after each filter")
    ap.add_argument("-t", "--truth", required=True,
                    help="Ground-truth TSV (Sample, Gene, Protein.Change, Detected.By.DIANN)")
    ap.add_argument("-s", "--sample-map", default="", help="TSV (run, sample, optional run_label)")
    ap.add_argument("--aliases", default="", help="TSV (truth_name, run_name)")
    ap.add_argument("--pools", default="", help="TSV (pool, members)")
    ap.add_argument("-q", "--qvalue", type=float, default=ch.QVALUE_GATE,
                    help="Per-run Q.Value gate (default: %(default)s)")
    ap.add_argument("--fragment-min", type=float, default=fg.FRAGMENT_SPECIFICITY_MIN,
                    help="Fragment-geometry threshold (default: %(default)s)")
    ap.add_argument("--min-replicates", type=int, default=ch.MIN_REPLICATES,
                    help="Injections a call must pass the Q.Value gate in (default: %(default)s)")
    ap.add_argument("-x", "--exclude-samples", default="",
                    help="Comma-separated samples to drop before counting (default: none)")
    ap.add_argument("--report", default=os.path.join(here, "Reports", "report_peptidoforms.parquet"))
    ap.add_argument("--library",
                    default=os.path.join(here, "Library", "library_FROM_peptidoform.parquet"))
    ap.add_argument("--peptide-fasta", default=os.path.join(here, "peptide.fasta"),
                    help="Peptide list Post_DIANN_pipeline.sh wrote from the precursor matrix")
    ap.add_argument("-n", "--non-canonical",
                    default=os.path.join(here, "non_canonical_peptide_headers.txt"))
    ap.add_argument("-p", "--fasta",
                    default=os.path.join(here, os.pardir, "data", "fasta", "proteome.fasta"),
                    help="Search FASTA")
    ap.add_argument("--proteome",
                    default=os.path.join(here, os.pardir, "data", "fasta",
                                         "proteome_nonmutated.fasta"),
                    help="Non-mutated proteome the canonical filter subtracts")
    ap.add_argument("-o", "--outdir",
                    default=os.path.join(here, "Peptidomics_Results", "filter_cascade"))
    args = ap.parse_args()
    excluded = [s for s in args.exclude_samples.split(",") if s]
    os.makedirs(args.outdir, exist_ok=True)

    nc_literal = os.path.join(args.outdir, "nc_literal.txt")
    nc_collapsed = os.path.join(args.outdir, "nc_collapsed.txt")
    build_peptide_lists(args.peptide_fasta, args.proteome, nc_literal, nc_collapsed)
    with open(nc_collapsed) as a, open(args.non_canonical) as b:
        rebuilt, published = sorted(a.read().split()), sorted(b.read().split())
    if rebuilt != published:
        sys.exit(f"ERROR: rebuilt I/L list ({len(rebuilt)}) != {args.non_canonical} "
                 f"({len(published)}); the stages would not be the pipeline's")

    aliases = run_samples.load_aliases(args.aliases)
    pools = run_samples.load_pools(args.pools)
    sample_map = run_samples.load_sample_map(args.sample_map)
    ground_truth, truth_df = ch.load_ground_truth(args.truth, aliases)
    all_truth = {(r["Gene"], r["Protein.Change"]) for _, r in truth_df.iterrows()}
    acc2gene = ch.load_accession_gene_map(args.fasta)

    df = pq.read_table(args.report, columns=[
        "Run", "Precursor.Id", "Stripped.Sequence", "Precursor.Charge", "Protein.Ids",
        "Q.Value"]).to_pandas()
    mut = df[df["Protein.Ids"].str.contains(fg.VARIANT_ANNOTATION, na=False, regex=True)].copy()
    del df
    mut["Sample"] = mut["Run"].apply(sample_map.sample)
    muts = [ch.parse_all_mutations(p, acc2gene) for p in mut["Protein.Ids"]]
    labels = [ch.parse_primary_mutation(m, s, ground_truth) for m, s in zip(muts, mut["Sample"])]
    mut["Gene"] = [g for g, _ in labels]
    mut["Protein.Change"] = [pc for _, pc in labels]
    mut["Classification"] = [ch.classify(s, [(g, pc) for g, pc, _ in m], ground_truth,
                                         all_truth, pools)
                             for s, m in zip(mut["Sample"], muts)]
    if excluded:
        mut = mut[~mut["Sample"].isin(excluded)].copy()

    # Scored from the literal list, a superset of the collapsed one, so every stage's peptides
    # carry a score from the same library.
    frac, _ = fg.peptide_fractions(nc_literal, args.fasta, args.library)
    mut["Frag_Specificity"] = [frac.get((s, int(z)), float("nan"))
                               for s, z in zip(mut["Stripped.Sequence"], mut["Precursor.Charge"])]

    c0 = aggregate(mut, args.qvalue)
    c1 = aggregate(mut[mut["Stripped.Sequence"].isin(ch.load_noncanonical_sequences(nc_literal))],
                   args.qvalue)
    r2 = mut[mut["Stripped.Sequence"].isin(ch.load_noncanonical_sequences(nc_collapsed))]
    c2 = aggregate(r2, args.qvalue)
    c3 = aggregate(r2[r2["Q.Value"] <= args.qvalue], args.qvalue)
    c4 = c3[c3["N_Runs_STRICT"] >= args.min_replicates]
    c5 = c4[c4["Frag_Specificity"] >= args.fragment_min]

    stages = [
        ("0. DIA-NN output (variant-annotated precursors)", c0),
        ("1. + canonical filter (literal match)", c1),
        ("2. + I/L collapse", c2),
        (f"3. + Q.Value <= {args.qvalue}", c3),
        (f"4. + >= {args.min_replicates} replicate injections", c4),
        (f"5. + fragment specificity >= {args.fragment_min:.0%}", c5),
    ]
    table = pd.DataFrame([tally(name, calls) for name, calls in stages])
    table.to_csv(os.path.join(args.outdir, "filter_cascade.tsv"), sep="\t", index=False)
    c2.to_csv(os.path.join(args.outdir, "calls_post_canonical.tsv"), sep="\t", index=False)
    c5.to_csv(os.path.join(args.outdir, "final_calls.tsv"), sep="\t", index=False)

    pd.set_option("display.width", 200)
    if excluded:
        print(f"Excluded before counting: {', '.join(excluded)}")
    print(table.to_string(index=False))
    final = table.iloc[-1]
    print(f"\nPrecision = true / (true + false) = {final['true']} / {final['calls']} = "
          f"{final['true'] / final['calls']:.1%}" if final["calls"] else "\nNo final calls.")
    print(f"Written to {args.outdir}", file=sys.stderr)


if __name__ == "__main__":
    main()
