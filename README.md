# Trypanosome ITS1 amplicon sequencing

**Length-aware detection and taxonomic characterization of African trypanosome DNA from paired-end Illumina ITS1 amplicons.**

> **v2.0.0 — research use.** The workflow has been exercised on six real example FASTQ pairs, two original study SRA runs, and a small reference-holdout challenge. It is not a validated clinical diagnostic or a replacement for independent positive/negative controls. The original 2019 AMPtk implementation is preserved in [Run.sh](Run.sh) and its [original README](legacy/README.md).

Based on Gaithuma AK et al. (2019), *A single test approach for accurate and sensitive detection and taxonomic characterization of Trypanosomes by comprehensive analysis of internal transcribed spacer 1 amplicons*, PLOS Neglected Tropical Diseases 13:e0006842. [Paper](https://doi.org/10.1371/journal.pntd.0006842).

## What makes this workflow different?

The ITS1 locus has variable lengths across trypanosomes. Requiring successful paired-end merging alone can disproportionately discard long amplicons, including *T. congolense*. Conversely, fragment length alone cannot reliably separate *T. vivax* and *T. godfreyi*. This workflow uses the **fastp insert-size distribution as library QC**, preserves non-overlapping forward reads, and makes sequence-based candidate assignments against a versioned local reference.

```mermaid
flowchart TD
    A[Paired FASTQ] --> B[fastp QC and overlap analysis]
    B --> C[Successful merges]
    B --> D[Unmerged pairs and forward orphans]
    C --> E[Cutadapt: both primer ends required]
    D --> F[Cutadapt: forward fragment]
    E --> G[VSEARCH denoise and remove chimeras]
    F --> H[VSEARCH denoise separately]
    G --> I[Local BLAST evidence]
    H --> I
    I --> J[Candidate taxonomy and fragment counts]
    B --> K[Insert size QC]
    J --> L[HTML report and TSV tables]
    K --> L
```

A fragment is counted **once**, in exactly one branch. Merged variants are full primer-bounded regions; partial variants are not full ITS1 haplotypes. No fixed-length padding, forced overlap, routine PCR deduplication, or automatic merging of biological variants by LULU.

## Quick start — no programming required

Use a Linux workstation, HPC, or Ubuntu under Windows Subsystem for Linux. macOS Intel/Apple Silicon users may install in a Linux VM or container; the pinned environment was tested on Linux x86-64. Install [Miniforge](https://github.com/conda-forge/miniforge) once, then run:

```bash
git clone https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq.git
cd Trypanosome-characterization-by-ITS1-amplicon-seq
conda env create --file environment.yml
conda activate trypits
```

For reproducible analyses, check out the versioned release rather than an evolving branch.

### 1. Put paired reads in a folder

Use already demultiplexed FASTQ or FASTQ.GZ files, e.g.:

| Sample | Forward reads | Reverse reads |
|---|---|---|
| ZW69 | ZW69_R1.fastq.gz | ZW69_R2.fastq.gz |
| Control | Control_R1.fastq.gz | Control_R2.fastq.gz |

Illumina names with `_R1_001.fastq` and `_R2_001.fastq` are also supported. Concatenate sequencing lanes for the same sample explicitly before running. Never pool different biological samples or replicate PCRs.

### 2. Select the actual PCR primer pair

**Check your laboratory primer order and sequencing design.** The two 5′ diversity bases in the published overhang primers are part of the sequencing reads, not the ITS sequence.

| Profile | Forward primer (5′→3′) | Reverse primer (5′→3′) | 5′ diversity bases |
|---|---|---|---:|
| `aits` (observed in public study reads) | CGAAAGTTCACCGATATTGC | AGGAAGCCAAGTCATCCATC | 2 |
| `aits_table1` (paper Table 1 core primer) | CGGAAGTTCACCGATATTGC | AGGAAGCCAAGTCATCCATC | 2 |
| `zimbabwe` (repository sample reads) | GGAAGCAAAAGTCGTAACAAGG | AGGAAGCCAAGTCATCCATC | 2 |
| `custom` | user supplied | user supplied | user supplied |

The legacy script specifies `CGAAAGTTCACCGATATTGC`, differing by one base from the core AITSF sequence reported in Table 1. Direct examination of public study runs SRR7780684 and SRR7780713 confirms that the legacy sequence is the dominant actual R1 primer in these two runs; it is the default AITS sequencing profile. Confirm your exact oligo; the manifest generator accepts explicit overrides. The dominant starting sequences in the repository Zimbabwe FASTQs match the alternate profile after the two diversity bases; their laboratory design should still be independently verified. If the reads have already had these diversity bases removed, supply `--spacer 0`; inputs with PCR primers removed altogether are not supported by this version.

Example for the bundled Zimbabwe dataset: extract `Sample_Reads.rar` with an archive manager into `data/`, then:

```bash
python workflow/scripts/manifest.py data --profile zimbabwe
```

For your own AITS1 data, choose `--profile aits` instead. For another nondegenerate primer pair add `--profile custom --forward YOURFORWARD --reverse YOURREVERSE --spacer 0`.

The command creates `samples.tsv`. Open it with a spreadsheet application and fill the `role` column with `sample`, `negative`, `positive`, or `mock` where known. `unknown` is intentionally not interpreted as a negative control. Editing primer fields permits distinct assays across samples, although comparing different primer sets quantitatively is not recommended.

### 3. Run

```bash
CORES=8 ./run_pipeline.sh
```

To preview the work without executing, add `--dry-run`. The same command resumes from completed sample stages after interruption. Snakemake reruns samples affected by changed inputs, scripts, references, or parameters; it does not alter original FASTQs. For a new study or parameter comparison set `--config outdir=results_new` so earlier results remain available. You may adjust the settings in `config.yaml` in a text editor.

### 4. Open results

Open `results/report.html` in any browser. It contains evidence/status tables and links to fastp reports. No R or Python programming is required to view the results.

| File | What it contains |
|---|---|
| `report.html` | Review of per-sample QC and candidate taxa |
| `qc.tsv` | Raw pairs, overlap/short/unknown sizes, primer/quality passes, variant-assigned and unassigned fragments |
| `taxon_counts.tsv` | Candidate taxon counts split into merged and partial evidence; negative-control and uncertainty flags |
| `variants.tsv` | Sequence-based taxonomy evidence, percent identity, query coverage, bitscore and competing accession IDs |
| `variants.fasta` | Unique merged and partial denoised variants with stable sequence-derived IDs |
| `samples/<sample>/fastp.html` and `fastp.json` | Base quality, insert-size distribution and filtering |
| `samples/<sample>/insert_size.tsv` | Raw fastp histogram bins for plotting or spreadsheet inspection |
| `samples/<sample>/work/` | Processed reads and alignment evidence, including non-overlapping R2; full command log next to work directory |

## Biological interpretation

- Use `candidate_review` as a signal requiring laboratory/control review, not an automatic positive diagnosis. `candidate_uncontrolled` lacks a labelled negative control; `negative_control_signal` flags target signal in a negative control (do not ignore it).
- The default minimum of 10 assigned fragments is a review threshold, **not** a validated detection limit. Low-count observations remain in the tables.
- Default BLAST filters are at least 90% identity and 90% query coverage, with alternative taxa within 5% of the best bitscore treated as ambiguous. Hits under 95% identity are explicitly graded `divergent_candidate_review` when no stronger evidence meets the read threshold. This is a conservative candidate policy tested on a small holdout panel, not a universal ITS species boundary.
- The reference panel is intentionally labelled a **starter panel**. Unknown taxa and non-target organisms may remain unresolved. Extend it with independently authenticated ITS1 sequences and relevant host/vector/other kinetoplastid decoys before making prevalence or diagnostic claims.
- *T. brucei*, *T. evansi* and *T. equiperdum* are reported as **Trypanozoon**. ITS1 is not sufficient to resolve human-infective subspecies. Use validated orthogonal assays, e.g. SRA for *T. b. rhodesiense* and appropriate *T. b. gambiense*-specific targets.
- Read counts are **sequenced fragments**, not parasite abundance or infection intensity. PCR bias, amplification length, rDNA copy counts and sequencing quality affect representation. Non-detection does not establish absence.
- Non-overlapping reads are partial evidence, even if their likely taxon is clear. R2 is retained for follow-up but not automatically used as a second counted observation. For subgroup/strain confirmation, align full primer-bounded sequences with curated reference sequences and validate independent loci; this release does not claim subgroup resolution.

**Pilot result:** 2,245 candidate T. congolense fragments were recovered from original study run SRR7780713 through the partial-read branch; no merged denoised variant survived. This is real-data evidence of the importance of length-aware recovery, not a confirmed diagnosis.

Read [scientific design, audit and validation](docs/SCIENCE.md) and [reference provenance](references/README.md) for methods, limits, and literature.

## Reproduce the validation test

```bash
CORES=4 ./tests/run_mock.sh mock_test
```

This generates a deterministic 4-taxon challenge from actual GenBank parent sequences, excludes their accessions from the search database, and adds a synthetic non-target control. It checks recovery and correct candidate labels, fragment accounting, primer-dimer rejection and no target call in that negative control. It is not a substitute for sequencing a physical mock community.

## Citation and original data

- Gaithuma et al. 2019, [doi:10.1371/journal.pntd.0006842](https://doi.org/10.1371/journal.pntd.0006842).
- Original raw data: [SRA SRP159480](https://www.ncbi.nlm.nih.gov/sra/?term=SRP159480).
- Original published ASVs: GenBank MK131764–MK132190, submission SUB4757113. Not used as the default reference or independent validation truth.
- The original repository license remains unchanged. Cite third-party tools and GenBank source records as detailed in the methods.
