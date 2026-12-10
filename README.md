<div align="center">

# Trypanosome ITS1 Amplicon Sequencing

**Length-aware molecular characterization of trypanosome DNA from paired-end Illumina reads**

[![Release](https://img.shields.io/badge/release-v2.0.0-176B9B)](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/releases/tag/v2.0.0)
[![Workflow](https://img.shields.io/badge/workflow-Snakemake-07877D)](workflow/Snakefile)
[![License](https://img.shields.io/badge/license-GPL--3.0-536678)](LICENSE)
[![Status](https://img.shields.io/badge/status-research%20use-C56A22)](#scope-and-limitations)
[![Paper](https://img.shields.io/badge/PLOS_NTD-2019-754589)](https://doi.org/10.1371/journal.pntd.0006842)

**[Start here](#quick-start) · [Workflow](#scientific-method) · [Validation](#validation-and-evidence) · [Interpret results](#interpretation) · [Cite](#citation)**

</div>

## In a nutshell

The internal transcribed spacer 1 (ITS1) varies substantially in length and sequence among trypanosomes. A workflow that requires paired reads to overlap can discard informative long amplicons. This pipeline **retains full-length merged evidence and non-overlapping forward-read evidence separately** instead of forcing them into one sequence type. It uses fastp insert-size metrics for quality control, not as a substitute for sequence-based taxonomy.

| Input | Analysis | Output |
|---|---|---|
| Demultiplexed Illumina paired FASTQ + actual PCR primers + sample roles | Quality control, primer trimming, separate denoising, local reference search | Browser-readable HTML report, candidate counts, QC tables and variant sequences |

![Workflow diagram showing paired-end FASTQ through fastp QC, insert-size assessment, separate merged and partial branches, Cutadapt and VSEARCH, local BLAST, and final report](docs/figures/workflow.svg)

*Figure 1. Graphical overview of the workflow. Blue = merged evidence; orange = partial evidence. The unmerged R2 is retained but is not counted independently. Schematic read lengths are not to scale.*

> **Research use only.** Version 2.0.0 is a pilot-tested computational workflow, not an independently validated clinical diagnostic. Candidate taxonomy is not confirmed infection status. The method builds upon the original [Gaithuma et al. (2019) publication](https://doi.org/10.1371/journal.pntd.0006842); it is a new implementation, not a reproduction of all historical AMPtk outputs.

## Why this approach?

| Challenge | Design response |
|---|---|
| Variable ITS1 lengths and insufficient paired-read overlap | Preserve non-overlapping R1 and qualifying forward orphans; never invent missing bases. |
| Similar insert sizes for different taxa | Treat insert-size distributions as QC; use sequence alignment and competing reference evidence for taxonomy. |
| PCR products, sequencing errors and chimeras | Primer verification, expected-error filtering, VSEARCH denoising and de novo chimera screening. |
| Mixed infections and closely related taxa | Retain competing assignments, divergent candidates, low-count signals and explicit control flags; no automatic taxon calls by size. |
| Inconsistent legacy tool versions or remote database results | Pinned dependencies, local accession-versioned reference, stable variant IDs and command logs. |

**For reviewers:** [scientific method, legacy code audit, validation and references](docs/SCIENCE.md) · [reference panel methods and accession provenance](references/README.md) · [version history](CHANGELOG.md).

## Quick start

No coding experience is required. You will use a terminal for installation and execution, a spreadsheet to label samples, and a web browser to examine results.

**Requirements:** Linux x86-64 workstation/HPC (tested), or an appropriate Linux environment such as WSL2 on Windows (not separately tested). macOS users can use a Linux VM; native macOS installation is not validated. Install [Miniforge](https://github.com/conda-forge/miniforge) first.

### 1. Install the released version

Open a terminal and paste the following:

```bash
git clone --branch v2.0.0 --depth 1 https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq.git
cd Trypanosome-characterization-by-ITS1-amplicon-seq
conda env create --file environment.yml
conda activate trypits
```

Install once. In a new terminal session, return to the repository directory and run `conda activate trypits`.

### 2. Prepare reads and identify your primer profile

Create a directory named `data` and place the already demultiplexed reads in it.

```text
data/
├── Sample01_R1.fastq.gz
├── Sample01_R2.fastq.gz
├── Sample02_R1.fastq.gz
├── Sample02_R2.fastq.gz
├── Negative01_R1.fastq.gz
└── Negative01_R2.fastq.gz
```

Files may also be uncompressed FASTQ, use `.fq` extensions, or end in `_R1_001.fastq.gz` / `_R2_001.fastq.gz`. The manifest uses the filename stem as the sample ID. Combine lanes from the same library before running, preserving mate synchronization; do not pool distinct biological samples or PCR replicates. The input must retain PCR primers.

**Choose the profile matching your actual sequenced oligos** (all sequences 5′→3′):

| Profile | Forward core | Reverse core | 5′ diversity bases |
|---|---|---|---:|
| `aits` | `CGAAAGTTCACCGATATTGC` | `AGGAAGCCAAGTCATCCATC` | 2 |
| `aits_table1` | `CGGAAGTTCACCGATATTGC` | `AGGAAGCCAAGTCATCCATC` | 2 |
| `zimbabwe` | `GGAAGCAAAAGTCGTAACAAGG` | `AGGAAGCCAAGTCATCCATC` | 2 |
| `custom` | Your nondegenerate forward primer | Your nondegenerate reverse primer | Specify |

The `aits` profile matches the dominant observed primer in original-study runs SRR7780684 and SRR7780713; the Table 1 forward core differs at one position. The bundled Zimbabwe reads use the alternate forward sequence. Verify your own lab oligo records and raw read starts; do not automatically assume every ITS1 experiment uses the same primers.

### 3. Create the sample sheet

For the AITS sequencing profile observed in the original study:

```bash
python workflow/scripts/manifest.py data --profile aits
```

For the bundled example, extract [Sample_Reads.rar](Sample_Reads.rar) into `data/` and replace `aits` with `zimbabwe`. For the paper Table 1 sequence, use `aits_table1`. A custom nondegenerate pair requires `--profile custom --forward YOURFORWARD --reverse YOURREVERSE --spacer 0` (change the spacer count if appropriate). When only the diversity bases have already been removed, use `--spacer 0` with the relevant profile.

Open the generated `samples.tsv` with a spreadsheet application. Keep it tab-delimited and preserve the column names:

| Column | Meaning |
|---|---|
| `sample` | Unique sample ID |
| `r1`, `r2` | Paired read paths generated automatically |
| `forward`, `reverse`, `spacer` | Actual primers and number of 5′ diversity bases in each mate |
| `role` | Set to `sample`, `negative`, `positive`, or `mock`; leave `unknown` only when metadata are unavailable |

The manifest generator deliberately refuses to overwrite an existing sheet. Use its `--output` option for a different filename and pass that sheet via `--config samples=your_sheet.tsv`.

### 4. Run and open the report

```bash
CORES=8 ./run_pipeline.sh
```

Open **`results/report.html`** in your browser. Open TSV files in a spreadsheet. The launcher supports a preview with `--dry-run` and resumes incomplete jobs when repeated. Original FASTQ inputs are not modified. To preserve an existing analysis while testing another configuration, use `--config outdir=results_new`. Adjust the core count to your available allocation.

For a small installation check before analyzing your own data:

```bash
CORES=4 ./tests/run_mock.sh mock_test
```

This deterministic synthetic challenge tests fragment accounting and taxonomic evidence, not wet-lab performance.

## Scientific method

### 1. Quality control and branch separation

Validate read IDs and pair counts; run fastp with overlap required to be at least 30 bp, at most three mismatches and a maximum mismatch percentage of 5%. Retain successful merges and unmerged pairs separately. Forward-only orphans can contribute partial R1 evidence; reverse-only orphans are recorded but not counted. No routine PCR deduplication or padded pseudo-full-length sequences.

### 2. Primer verification and variant inference

Cutadapt verifies both flanking ends of merged reads; unmerged pairs require front primers in both mates, and forward orphans require the forward primer. Read-through primers are trimmed. Expected-error filtering, full-length dereplication, UNOISE3 denoising and UCHIME3 de novo chimera removal are performed separately per sample and evidence branch using VSEARCH. Dereplicated observations map to surviving variants at a minimum global identity of 98% and 99% query/target coverage; equal best variant hits remain unassigned.

### 3. Taxonomic evidence and reporting

BLAST+ compares each variant with the local starter reference panel. The classifier evaluates query coverage, percent identity and near-best hits, rather than assuming the first hit is a definitive species match. Competing reporting taxa are ambiguous, while sufficiently similar but divergent evidence remains flagged. A fragment is counted at most once in a sample, and merged versus partial counts remain visible.

### fastp insert-size interpretation

| Metric | Meaning and action |
|---|---|
| Raw insert-size peak | Overlap-inferred insert length including primers/spacers; unexpected short peaks may indicate short products or primer dimers. |
| Unknown bin | In fastp 1.0.1 this combines unavailable estimates and estimates of at least 512 bp; not a species-specific long-read count. |
| Histogram denominator | Sum of histogram bins plus unknown; in this fastp version the statistic derives from thread 0, not every input pair when multithreaded. |
| Merged sequence length | Primer-free length, available from the variant table. |
| Partial sequence length | Length of retained R1, **not** the full ITS1 amplicon length. |

Insert size is useful for recognizing library problems and evaluating merge bias, but cannot reliably distinguish taxa with similar lengths. See [fastp source and detailed interpretation](docs/SCIENCE.md#why-fastp-is-useful-for-its1).

### Sample-specific bands and individual fragments

![Eight sample-specific pilot insert-size fingerprints, showing the 56-bp peak of five Zimbabwe libraries and unknown estimates for the original SRA samples](docs/figures/insert_size_bands.svg)

*Figure 3. Per-sample in silico length fingerprints, not experimentally measured electrophoresis bands. Each row uses the fastp histogram denominator, including the unknown bin; the color scale is nonlinear to make weak bands visible. [Source histogram bins](docs/validation/insert_size_pilot.tsv). The 56-bp band in five Zimbabwe libraries is a short-product warning, not a species call. SRR7780713 has no measurable finite histogram bins yet yielded 2,245 partial candidate fragments.*

The original publication compared gel-based bands and sequence-based detections for samples in replicate. Use matched gel/capillary data where available as an independent check, not a hard filter for rare taxa. A length band does not establish taxonomy.

**What is implemented now:** fastp performs overlap assessment per pair, Cutadapt handles primer boundaries/read-through per fragment, and retained sequence lengths may vary. A global minimum-length floor is still applied; there is no automatic sample-specific biological size gate or extrapolation of unknown insert lengths.

**Next methods gate:** [adaptive length handling and conservative LULU evaluation](docs/ADAPTIVE_LENGTH_AND_CURATION.md) defines when per-read quality/length decisions, paired-end concordance and sample-specific bands can improve the pipeline, with biological acceptance criteria. This is a proposed validation plan, not functionality claimed for v2.0.0.

### Default analytical settings

Change values in [config.yaml](config.yaml) only with scientific justification; these are pilot-tested defaults, not universal classification or detection boundaries.

| Setting | Default | Purpose |
|---|---:|---|
| `min_length` | 100 bp | Minimum retained sequence length |
| `max_ee` | 5 | Maximum expected sequencing errors |
| `min_variant_reads` | 4 | Minimum denoising support |
| `map_identity` | 0.98 | Global identity for assigning observations to variants |
| `min_identity` | 90% | Minimum BLAST candidate identity |
| `min_query_coverage` | 90% | Minimum BLAST query coverage |
| `near_best_fraction` | 0.95 | Evaluate competing hits within 5% of best bitscore |
| `min_candidate_reads` | 10 | Review threshold; not a validated analytical detection limit |

A best hit below 95% identity can be a divergent candidate. Low-count and unresolved evidence stays visible. Thresholds were tuned during the method-development challenge; independent validation is needed before changes or deployment for definitive epidemiological conclusions.

## Validation and evidence

![Two-panel bar chart: K8 Trypanosoma godfreyi 1608 merged and 3148 partial fragments, K2 T. congolense 2245 partial and zero merged fragments; four simulated taxa each recover 100 input fragments, with T. congolense recovered only in partial branch](docs/figures/validation.svg)

*Figure 2. Actual counts reproduced from the versioned validation TSVs. The real-data panel shows candidate-assigned counts, not experimental truth. The simulation uses four actual GenBank parent sequences excluded from the search panel; parameters were selected using the same challenge. The panels use different x-axis ranges.*

| Evidence | Observed result | What it establishes |
|---|---|---|
| Original-study K2, [SRR7780713](https://www.ncbi.nlm.nih.gov/sra/?term=SRR7780713) | 2,245 candidate *T. congolense* fragments, all partial; no merged denoised variant survived (5,271 input pairs). | Real-data recovery from a non-overlap-limited library; not confirmed infection or sensitivity. |
| Original-study K8, [SRR7780684](https://www.ncbi.nlm.nih.gov/sra/?term=SRR7780684) | 4,756 candidate *T. godfreyi* fragments, including 3,148 partial (5,530 input pairs). | Additional evidence from the original primer profile. |
| Six bundled Zimbabwe samples | 2,578/18,001 observations assigned to variants (14.32%); 1,112 partial and 1,466 merged. 1,969 candidate trypanosome fragments; 609 unresolved. | Substantial partial contribution but low overall recovery. Five libraries exhibited a 56-bp raw insert-size peak. |
| Synthetic reference-holdout mix | 400/400 target pairs recovered as candidate labels, including divergent evidence; 40 dimer-like fragments excluded across both mock samples. | Computational method-development challenge; not independent diagnostic accuracy. |
| Synthetic decoy negative | No trypanosome target call in Bodo-derived negative (30 decoy fragments + 20 dimers). | Narrow non-target recognition test; not a specificity estimate. |

**Download/inspect the actual evidence:** [study SRA QC](docs/validation/aits_qc.tsv) · [study SRA candidate counts](docs/validation/aits_taxon_counts.tsv) · [Zimbabwe QC](docs/validation/qc.tsv) · [Zimbabwe candidate counts](docs/validation/taxon_counts.tsv) · [mock evidence](docs/validation/mock_taxon_counts.tsv) · [all validation tables](docs/validation/) · [detailed design and scientific acceptance gates](docs/SCIENCE.md#scientific-method-and-acceptance-gates).

The figures are vector graphics generated by [build_figures.py](docs/figures/build_figures.py), using the committed validation tables for the quantitative panel. Optional figure regeneration requires Python and matplotlib; the analysis itself does not require matplotlib.

## Outputs

| Open first | What you will find |
|---|---|
| `results/report.html` | Sample QC, candidate taxa, review and control flags, links to fastp reports |
| `results/taxon_counts.tsv` | Sample × reporting taxon, merged and partial counts |
| `results/qc.tsv` | Input pairs, quality/primer losses, overlap, insert-size metrics and assignment totals |
| `results/variants.tsv` | Denoised variant support, length, identity, coverage, bitscore, competing reference accession IDs |
| `results/variants.fasta` | Stable sequence-ID merged and partial variants |
| `results/samples/<sample>/fastp.html`, `fastp.json` | Detailed library quality and raw insert-size distribution |
| `results/samples/<sample>/insert_size.tsv` | Histogram bins and counts, suitable for spreadsheet plotting |
| `results/samples/<sample>/commands.log`, `work/` | Exact executed commands, tool versions, reference checksums and processed reads/alignment evidence |

## Interpretation

1. **Check QC before taxonomy.** Low recovery, abundant short inserts and missing primers can invalidate a library interpretation. Do not equate zero assigned fragments with absence of a parasite.
2. **Review the negative and positive controls.** A target signal in a negative control requires investigation of contamination/index bleed. A labelled positive control requires comparison to its expected composition; the label alone does not demonstrate assay performance.
3. **Read the candidate status.** `candidate_review` is a signal for review, `candidate_uncontrolled` lacks labelled negative controls, `divergent_candidate_review` requires extra confirmation, and `negative_control_signal` identifies a candidate target in a labelled negative. Uncertain variants remain in the evidence tables.
4. **Separate the evidence types.** Full merged sequences can support alignment over the primer-bounded region; partial R1 evidence cannot resolve taxa sharing indistinguishable sequence in that fragment.
5. **Report conservative taxonomy.** *T. brucei*, *T. evansi* and *T. equiperdum* are grouped as Trypanozoon. ITS1 cannot establish human-infective subspecies; appropriate validated orthogonal loci are required.
6. **Do not equate read counts with parasite abundance.** Amplification length, PCR efficiency, rDNA copy number, sequencing quality and extraction efficiency affect counts. Mixed candidate taxa require independent corroboration.

## Reference database and adaptation

The starter panel contains 202 accession-versioned sequences, including original references and supplementary ITS-related GenBank records. Original publication ASVs MK131764–MK132190 are deliberately excluded from the default reference, preventing direct reuse as truth for those study reads. Taxonomy reflects source metadata and conservative reporting groups; independent phylogenetic confirmation is not established for every sequence.

- [Reference FASTA](references/its1.fasta) · [Taxonomy and provenance](references/taxonomy.tsv) · [Original source records](references/source_records.fasta) · [Reference extraction code](references/build_panel.py).
- For another trypanosome survey, use matched reference FASTA and accession/taxon TSV with unique identifiers; configure both paths in `config.yaml`. Include authenticated local lineages, target diversity, host/vector and sympatric non-target decoys. Review primer coverage and evaluate representative controls before scaling.
- This workflow supports paired-end Illumina ITS1; PacBio, Nanopore, already primer-trimmed reads and degenerate primers are not validated/supported in this release.

## Scope and limitations

The project is openly available as research software. **Analytical validation of a clinical or field diagnostic has not been completed.** Independent physical single-species positives, mixed controls across concentrations and ratios, extraction blanks, no-template negatives, index-cross-talk controls and orthogonally confirmed field samples are needed before deriving validated diagnostic sensitivity, specificity, limits of detection or prevalence. The pilot is not a formal accuracy comparison against all legacy or ASV software.

The software uses Snakemake rather than maintaining multiple workflow engines. A pinned Conda environment and single launcher are the current supported deployment. Apptainer/Singularity, Nextflow/Seqera, Galaxy and notebook interfaces are not delivered or validated in this version. They can be added when they address a demonstrated deployment need.

## Reproducibility and availability

| Component | Tested version |
|---|---:|
| Python | 3.12 |
| Snakemake | 9.27.2 |
| fastp | 1.0.1 |
| Cutadapt | 5.2 |
| VSEARCH | 2.30.0 |
| NCBI BLAST+ | 2.17.0 |

**Data availability:** original publication sequence reads [SRA SRP159480 / PRJNA489157](https://www.ncbi.nlm.nih.gov/sra/?term=SRP159480); bundled example archive [Sample_Reads.rar](Sample_Reads.rar); original published ASVs GenBank MK131764–MK132190 (SUB4757113); accession-linked reference files and pilot outputs in this repository.

**Code availability:** [versioned v2.0.0 source](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/releases/tag/v2.0.0), [workflow](workflow/Snakefile), [environment](environment.yml), [configuration](config.yaml), [validation tests](tests/) and [GPL v3 license](LICENSE). The README on the default branch may evolve separately from the release. For precise reproduction, record the release tag, input identifiers, sample sheet, configuration, reference checksums and software environment. No software DOI has been minted for this version.

**Reporting transparency:** the structure follows good reproducible-research practice, separating code, data, methods, demonstrated results and limitations (see [Nature Portfolio reporting standards](https://www.nature.com/ncomms/editorial-policies/reporting-standards)). This does not imply endorsement, review or acceptance by Nature or Science.

**Historical workflow:** [original 2019 Run.sh](Run.sh) and [original README](legacy/README.md) remain available; see the [legacy audit](docs/SCIENCE.md#audit-of-the-legacy-script-original-commit-83adf4f) for defects and design changes.

## Citation

If this project supports your work, cite both the original biological publication and the exact software version used:

- Gaithuma, A. K. et al. (2019). *A single test approach for accurate and sensitive detection and taxonomic characterization of Trypanosomes by comprehensive analysis of internal transcribed spacer 1 amplicons*. PLOS Neglected Tropical Diseases **13**, e0006842. [doi:10.1371/journal.pntd.0006842](https://doi.org/10.1371/journal.pntd.0006842).
- Gaithuma, A. K. Trypanosome ITS1 amplicon sequencing, software [v2.0.0](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/releases/tag/v2.0.0). GitHub, 2026.

Cite the analytical tools used: [fastp](https://doi.org/10.1093/bioinformatics/bty560), [Cutadapt](https://doi.org/10.14806/ej.17.1.200), [VSEARCH](https://doi.org/10.7717/peerj.2584), [Snakemake](https://doi.org/10.12688/f1000research.29032.3), and [BLAST+](https://doi.org/10.1186/1471-2105-10-421). Additional biological and methodological literature is provided in [docs/SCIENCE.md](docs/SCIENCE.md#literature).

For reproducible bug reports, include the version, primer profile, non-sensitive QC data and the relevant command log via [GitHub Issues](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/issues).
