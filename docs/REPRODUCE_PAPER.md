# Reproducing the paper

How to regenerate the principal results of *Detection of Hotspot Mutation-Supporting Peptides
Using a Data-Independent Acquisition-Based Proteomics Workflow* (iScience) with this repository:
the hotspot calls in the cancer cell-line and PDX cohorts, their precision against Tables 1 and 2,
and the filter cascade of Figures S2 and S4.

The repository ships no cohort data. The raw files are on jPOST; the ground truth is Tables 1
and 2 of the paper, which you write out as two small TSV files (format below).

## 1. Data

| Cohort | jPOST | Runs |
|---|---|---|
| Cancer cell lines | [JPST004855](https://repository.jpostdb.org/entry/JPST004855) | 20: seven cell lines, HeLa, and two pools (4-pool, NCI7ref), each injected twice |
| PDX tumors | [JPST004861](https://repository.jpostdb.org/entry/JPST004861) | 98: 49 PDX samples, each injected twice |

Both cohorts were searched against the same database, which is the bundled
`data/fasta/proteome.fasta` (23,608 entries; identical to Data S1 of the paper, md5
`78995ce5fbbb9d524e12e44fd43b2ec9`). The canonical filter subtracts
`data/fasta/proteome_nonmutated.fasta` (20,659 entries, md5 `a001478032085a2f210818432d2e6fc8`).

## 2. Software

| Software | Version | Needed for |
|---|---|---|
| DIA-NN | 2.0.2 Academia, Apptainer image `diann-2.0.2.img` (md5 `14e50112e22a92801a23c6e014783fcd`, 336,273,408 bytes) | the search |
| Apptainer | 1.2.4 | running the image |
| Python | 3.12.0 with pandas 2.2.2 and pyarrow 23.0.1 | every post-search stage |
| R | 4.3.2 with data.table 1.17.0, tidyverse 2.0.0 and RColorBrewer 1.1.3 | plots and peptide tables only; no count depends on R |

The DIA-NN version and image are the ones the paper's search logs record. The other versions are
those of the check in section 7. `environment.yml` installs a compatible Python/R environment (see
the README). The image is attached to this repository's v1.0 release; check its md5 against the
value above.

The paper was run on an SGE cluster (SHIROKANE, University of Tokyo). The scripts also run under
SLURM or locally; see `submit_job` in `scripts/config.sh`.

## 3. The DIA-NN commands

`scripts/generate_diann_job.sh` writes these two commands into `scripts/diann_search_job.sh`.
Below they are as DIA-NN recorded them at the top of its logs for both cohorts, with paths
shortened. Run them from `scripts/`, inside the image (`apptainer exec diann-2.0.2.img
/diann-2.0.2/diann-linux ...`).

Pass 1, predicted spectral library from the FASTA:

```bash
diann-linux --lib "" --threads 32 --verbose 1 --out Reports/report.parquet \
  --qvalue 0.01 --matrices --out-lib Library/library.parquet \
  --gen-spec-lib --predictor --fasta ../data/fasta/proteome.fasta --fasta-search \
  --min-fr-mz 200 --max-fr-mz 1800 --met-excision --min-pep-len 7 --max-pep-len 30 \
  --min-pr-mz 300 --max-pr-mz 1800 --min-pr-charge 1 --max-pr-charge 4 \
  --cut K*,R* --missed-cleavages 1 --unimod4 --mass-acc 10 --mass-acc-ms1 4 \
  --peptidoforms --reanalyse --rt-profiling --high-acc
```

Pass 2, all runs of one cohort searched together against that library (one `--f` per run, in
alphabetical order of file name):

```bash
diann-linux --f RUN_01.raw.dia --f RUN_02.raw.dia ... \
  --lib Library/library.predicted.speclib --threads 32 --verbose 1 \
  --out Reports/report_peptidoforms.tsv --qvalue 0.01 --matrices \
  --out-lib Library/library_FROM_peptidoform.parquet --fasta ../data/fasta/proteome.fasta \
  --gen-spec-lib --met-excision --cut K*,R* --missed-cleavages 1 --unimod4 \
  --mass-acc 10 --mass-acc-ms1 4.0 --peptidoforms --reanalyse --rt-profiling --high-acc
```

DIA-NN 2.0.2 writes the main report as `Reports/report_peptidoforms.parquet` despite the `.tsv`
in `--out`. The post-search stages read three DIA-NN outputs: that parquet,
`Reports/report_peptidoforms.pr_matrix.tsv` and `Library/library_FROM_peptidoform.parquet`.

The paper used 32 threads. `run.sh` defaults to 4 and `scripts/config.sh` to 8, so pass
`--threads 32` to match. On SHIROKANE with 32 threads, the library took about 3 minutes and pass 2
took about 3.6 hours for the cell lines and 8.3 hours for the PDX cohort.

## 4. Cohort files

These are the ground truth and the replicate structure. They are not in the repository; write
them from the paper and from the run names of the jPOST files.

**Truth table** (`--truth`), one row per hotspot mutation of Table 1 (cell lines, 13 rows) or
Table 2 (PDX, 67 rows):

```
Sample	Gene	Protein.Change	Detected.By.DIANN
COLO205	BRAF	p.V600E	TRUE
```

`Detected.By.DIANN` is required by the format but is only echoed in the summary; it does not
affect any call or label.

**Sample map** (`--sample-map`), one row per run; `run` is the file name without `.raw.dia`:

```
run	sample
RUN_01	COLO205
RUN_02	COLO205
```

The truth table's `Sample` values must match the sample map's `sample` values. If a cell line is
spelled differently in the two, add an **aliases** file (`--aliases`, columns `truth_name`,
`run_name`) instead of renaming.

**Pools** (`--pools`, cell lines only), the two mixtures, so their calls are reported as
`POOL_TP`/`POOL_FP` and never as a single cell line's:

```
pool	members
4pool	*
NCI7ref	*
```

`*` accepts a mutation known in any sample of the truth table, which is how the paper's run
treated both pools. HeLa is the negative control: it is an ordinary sample with no rows in the
truth table, so any call in it is a false call.

## 5. Post-search stages

The paper's settings are the defaults except for the replicate requirement:

| Setting | Paper | Default |
|---|---|---|
| `--qvalue-gate` (per-run Q.Value) | 0.001 | 0.001 |
| `--fragment-min` (mutation-supporting fragment intensity) | 0.15 | 0.15 |
| `--min-replicates` (injections a call must pass in) | **2** | 1 (off) |

**From the raw files**, which runs both DIA-NN passes and everything after:

```bash
bash run.sh --input /path/to/raw_files --diann diann-2.0.2.img --threads 32 \
  --truth truth.tsv --sample-map sample_map.tsv --min-replicates 2 \
  [--aliases aliases.tsv] [--pools pools.tsv]
```

**From the DIA-NN outputs** (no search), if you have the three files listed in section 3.
`run.sh` always starts with the search, so run the stages after it by hand from `scripts/`:

```bash
cd scripts
mkdir -p Reports Library log
cp /path/to/report_peptidoforms.parquet /path/to/report_peptidoforms.pr_matrix.tsv Reports/
cp /path/to/library_FROM_peptidoform.parquet Library/
cat > config.run.sh <<EOF
FASTA_FILE="$PWD/../data/fasta/proteome.fasta"
PROTEOME_FILE="$PWD/../data/fasta/proteome_nonmutated.fasta"
QVALUE_GATE=0.001
FRAGMENT_MIN=0.15
MIN_REPLICATES=2
TRUTH_FILE="/path/to/truth.tsv"
SAMPLE_MAP="/path/to/sample_map.tsv"
ALIASES_FILE=""        # cell lines: aliases file, if needed
POOLS_FILE=""          # cell lines: pools file
EOF
bash strict_filter.sh          # per-peptide summary, reporting only
bash Post_DIANN_pipeline.sh    # canonical filter, detection gate, then classification and plots
```

`Post_DIANN_pipeline.sh` submits the classification and plotting stages as jobs when `qsub` or
`sbatch` is on the PATH and runs them in place otherwise. On a cluster, submit it as a job itself
(8 slots x 4 GB, as `Complete_pipeline.sh` does), and submit it from inside `scripts/` with the
job's working directory there (SGE `-cwd`): inside a job the scripts find `config.sh` through the
submission directory. It took about 6 minutes per cohort on SHIROKANE, and classification and
plotting under a minute each.

**Precision and the filter cascade.** Once `hotspot_detection_classification.tsv` exists, run
`scripts/filter_cascade.py` from `scripts/` with the same cohort files, the paper's thresholds,
and the samples the paper leaves out of the precision calculation:

```bash
# cell lines: the two pools are excluded (under your sample map's names)
python3 filter_cascade.py --truth truth.tsv --sample-map sample_map.tsv \
  [--aliases aliases.tsv] --pools pools.tsv \
  -q 0.001 --fragment-min 0.15 --min-replicates 2 \
  --exclude-samples 4pool,NCI7ref -o Peptidomics_Results/filter_cascade_paper

# PDX: the seven samples without genomic data are excluded
python3 filter_cascade.py --truth truth.tsv --sample-map sample_map.tsv \
  -q 0.001 --fragment-min 0.15 --min-replicates 2 \
  --exclude-samples <the seven samples> -o Peptidomics_Results/filter_cascade_paper
```

The seven are PDX01, PDX04, PDX07, PDX15, PDX16, PDX24 and PDX25 in the paper's numbering; pass
them under the names your sample map gives them. `filter_cascade.py` reads the whole report, so
give it about 8 GB of memory; it runs in about a minute.

## 6. How precision is computed

A call is one hotspot mutation in one sample. It is **true** if Table 1 (cell lines) or Table 2
(PDX) lists that mutation, at that protein position, for that sample, and **false** otherwise.
Precision is true / (true + false), over the calls that pass all filters (`Pass_Variant_Filter`
in `hotspot_detection_classification.tsv`, or the last row of `filter_cascade.tsv`).

- A peptide shared by RAS paralogs is labelled with the paralog the truth table confirms for that
  sample, if any, so a genuine KRAS G12 call is not scored false because DIA-NN named NRAS.
- A correct peptide assigned to the wrong position is false. CTNNB1 p.S33C and p.S37C give the
  same tryptic peptide (residues 20-49) with the same composition; in PDX18, whose Table 2
  mutation is p.S37C, the call is labelled p.S33C and counts as false.
- Pooled cell-line samples (4-pool, NCI7ref) are excluded, because a call in a mixture cannot be
  assigned to one cell line, and so are the seven PDX samples without genomic data. HeLa and the
  five PDX samples with no reported hotspot stay in: every call in them is false.

## 7. Expected results

These are the paper's numbers. Running this repository's post-search stages on the paper's own
DIA-NN outputs, with the settings above, reproduces them call for call (checked 2026-12-08).

Final calls, `--min-replicates 2`, with the exclusions above:

| Cohort | Calls | True | False | Precision |
|---|---|---|---|---|
| Cell lines | 7 | 6 | 1 | 85.7% |
| PDX | 25 | 22 | 3 | 88.0% |

The filter cascade (`filter_cascade.tsv`, Figures S2 and S4), same exclusions:

| Stage | Cell lines true / false | PDX true / false |
|---|---|---|
| 1. canonical filter (literal match) | 6 / 52 | 24 / 173 |
| 2. + I/L collapse | 6 / 42 | 24 / 134 |
| 3. + Q.Value <= 0.001 | 6 / 18 | 24 / 30 |
| 4. + both replicate injections | 6 / 5 | 22 / 6 |
| 5. + fragment specificity >= 15% | 6 / 1 | 22 / 3 |

Stage 0 is every variant-annotated precursor before any filter. Variant entries in the database
are full-length proteins, so stage 0 also holds the wild-type peptides of every mutated protein;
the paper's figures start at stage 1.

Without the exclusions the same run gives 13 cell-line calls (12 true, 6 of them `POOL_TP`, and
1 false) and 26 PDX calls (22 true, 4 false). `hotspot_detection_classification_summary.txt`
reports this unexcluded view.

Other outputs, in `scripts/Peptidomics_Results/`: `hotspot_peptides.tsv`,
`hotspot_peptides_with_canonical.tsv`, `hotspot_by_gene.pdf` and `hotspot_by_mutation.pdf` (see
the README).
