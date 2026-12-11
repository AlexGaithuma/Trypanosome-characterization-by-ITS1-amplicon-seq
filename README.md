# Trypanosome ITS1 sequence analysis

**Find trypanosome DNA in your samples and understand the results.**

> Development branch: new features are not yet validated. For the tested paired-end workflow, use the [stable release](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/releases/tag/v3.0.0).

## 1. What does this software do?

Trypanosomes are microscopic parasites that can infect people and animals. ITS1 is a region of their DNA that can help distinguish different groups of trypanosomes.

This software compares DNA sequences from your samples with known reference sequences. It reports which groups have sequence evidence, how many fragments support each group, and which results need further review.

It is a research tool, not a clinical diagnostic test.

## Workflow at a glance

The diagram shows the existing paired-end analytical engine. Dashed boxes indicate planned features, not available methods.

```mermaid
flowchart TD
    A["1 · YOUR INPUTS<br/>Paired FASTQ files: R1 + R2<br/>Sample names, PCR primers and control roles"]
    B["2 · CHECK INPUTS<br/>Match read pairs and sample names<br/>Check file paths and primer settings"]
    A --> B
    B --> C["3A · CLEAN READS · fastp<br/>Check base quality and overlap<br/>Record read counts and insert-size estimates"]
    B --> D["3B · FRAGMENT EVIDENCE<br/>Read original pairs and remove primers<br/>Keep original fragment IDs"]
    C --> E["4A · REMOVE PRIMERS · Cutadapt<br/>Keep merged sequences and usable partial reads"]
    E --> F["5A · FIND VARIANTS · VSEARCH<br/>Filter expected errors; collapse identical sequences<br/>Denoise with UNOISE; screen chimeras with UCHIME3"]
    F --> G["6A · IDENTIFY VARIANTS · BLAST+<br/>Compare representative sequences with ITS1 references<br/>Map fragments back to retained variants"]
    D --> H["4B · SEARCH INFORMATIVE MATES · BLAST+<br/>Search identical queries once<br/>Preserve original fragment counts"]
    H --> I["5B · COMPARE BOTH MATES<br/>Check orientation, reference placement<br/>and competing taxonomic matches"]
    I --> J["6B · REFINE PARTIAL EVIDENCE<br/>Evaluate usable single-mate evidence<br/>Apply adaptive R2 quality policy"]
    R["REFERENCE LIBRARY<br/>ITS1 sequences + accession numbers<br/>Taxonomic labels and provenance"] --> G
    R --> H
    G --> K["7A · VARIANT CURATION · LULU<br/>Compare compatible variants within taxon,<br/>sequence length and evidence branch<br/>Keep before and after counts"]
    J --> L["7B · FRAGMENT CLASSIFICATION<br/>Target group / ambiguous / divergent / non-target<br/>Keep short rejected fragments in QC accounting"]
    L --> M["8 · REVIEW EACH SAMPLE<br/>Check target support and negative controls<br/>Flag trace evidence and uncertain calls"]
    K --> N["9 · SAVE RESULTS<br/>HTML variant and quality report<br/>FASTA sequences, TSV tables and QC"]
    M --> N
    N --> O["10 · INTERPRET RESULTS<br/>Which groups have sequence evidence?<br/>How many fragments support each group?<br/>Which samples need review?"]
    P["PLANNED · NOT YET VALIDATED<br/>Single-end, PacBio, Nanopore, Sanger<br/>Expanded primer catalogue"] -.-> B
    N -.-> Q["PLANNED · NOT YET IMPLEMENTED<br/>Interactive graphical HTML<br/>Metadata comparisons and individual sample plots"]
    classDef input fill:#56B4E9,color:#102536,stroke:#0072B2,stroke-width:2px
    classDef quality fill:#F0E442,color:#17212b,stroke:#9C8400,stroke-width:2px
    classDef variant fill:#0072B2,color:#fff,stroke:#004B78,stroke-width:2px
    classDef fragment fill:#E69F00,color:#17212b,stroke:#986600,stroke-width:2px
    classDef reference fill:#CC79A7,color:#17212b,stroke:#8B416B,stroke-width:2px
    classDef output fill:#009E73,color:#102536,stroke:#00694D,stroke-width:2px
    classDef planned fill:#EEEEEE,color:#333,stroke:#666,stroke-width:2px,stroke-dasharray:6 4
    class A,B input
    class C,E quality
    class F,G,K variant
    class D,H,I,J,L fragment
    class R reference
    class M,N,O output
    class P,Q planned
```

**How to read the colors:** sky blue = inputs; yellow = quality checks; blue = sequence variants; orange = original fragment evidence; purple = reference database; green = results; dashed grey = future features.

**Why two pathways?** The variant pathway finds representative DNA sequences. The fragment pathway evaluates evidence from the original read pairs, including useful non-overlapping reads. These are complementary summaries, not counts to add together.

**Important:** fragment percentages are not parasite abundance, and absence of target evidence does not prove absence of infection.

## 2. What do I need?

The currently tested workflow accepts paired-end Illumina FASTQ files. Each sample needs two files (R1 and R2), the PCR primer sequences and a unique sample name. Keep positive and negative controls as separate samples.

Sanger, single-end and long-read support are development objectives, not currently supported inputs.

## 3. How does it work?

| Step | What happens | Software |
|---|---|---|
| 1 | Check read quality and estimate overlapping fragment lengths | fastp |
| 2 | Remove PCR primers | Cutadapt |
| 3 | Find representative DNA sequences and remove candidate chimeras | VSEARCH |
| 4 | Compare sequences and paired fragments with known DNA | BLAST+ |
| 5 | Compare similar variants within compatible groups | LULU |
| 6 | Save results and quality information | Python, Snakemake |

Reads that do not overlap can still contain useful information. The workflow retains separate partial-fragment evidence rather than pretending that missing sequence was measured.

## 4. Install the current workflow

On Linux, with Conda installed, open a terminal in the extracted software directory:

```bash
conda env create -f environment.yml
conda activate trypits
```

R with LULU 0.1.0 is also required. Install LULU from its [source repository](https://github.com/tobiasgf/lulu) into a compatible R environment. If Rscript is not on your PATH, set ITS_RSCRIPT to its full executable path.

A fully integrated installation is under development.

## 5. Try the example

```bash
bash Run.sh --example example_test
```

Choose a new output directory if you repeat the test. The example generates simulated paired reads with known expected results and checks the analytical outputs. Open example_test/results/report.html in your browser.

This is a computational example, not an experimental infection dataset.

## 6. Prepare your own samples

Keep the original FASTQ files unchanged. Generate a sample sheet using the included manifest tool:

```bash
python workflow/scripts/manifest.py /path/to/reads --profile aits
```

Open samples.tsv in a spreadsheet editor or text editor. Confirm the sample names, R1 and R2 paths, primers, spacer length and sample roles. Roles include sample, positive, negative, mock and unknown.

### Available primer profiles

| Profile | Forward (5′–3′) | Reverse (5′–3′) | Leading spacer bases |
|---|---|---|---:|
| aits | CGAAAGTTCACCGATATTGC | AGGAAGCCAAGTCATCCATC | 2 |
| aits_table1 | CGGAAGTTCACCGATATTGC | AGGAAGCCAAGTCATCCATC | 2 |
| zimbabwe | GGAAGCAAAAGTCGTAACAAGG | AGGAAGCCAAGTCATCCATC | 2 |

The first and third profiles reflect observed read prefixes. The second reflects the published core primer. Choose the actual primers used in your experiment, not simply the closest name.

For custom non-degenerate primers, use the manifest tool's custom profile with --forward, --reverse and --spacer. Use --help for its arguments. Analyze different assay designs separately when comparing variants with LULU.

## 7. Run your samples

From the software directory:

```bash
CORES=8 bash Run.sh --samples samples.tsv
```

This uses samples.tsv and writes to results in your current directory by default. The new launcher is awaiting execution testing. The original study launcher is preserved as Reproduce_study.sh.

## 8. Open and understand your results

Open results/report.html in a browser.

| File inside results/ | What it tells you |
|---|---|
| report.html | Summary of variants and quality |
| qc.tsv | Read recovery for each sample |
| sample_detection.tsv | Candidate target evidence and review status |
| fragment_evidence_refined/taxon_evidence.tsv | Refined fragment counts by sample and taxon |
| fragment_evidence/primer_bounded_lengths.tsv | Observed primer-bounded lengths |
| variants.tsv | Representative sequences and assignments |
| variants.fasta | Representative DNA sequences |
| lulu_comparison.tsv | Exploratory comparison before and after variant curation |
| curated_asvs.fasta | Curated representative sequences |

A fragment count is not a parasite count. Variant counts and fragment counts are separate summaries. Do not add them together. Trypanozoon is reported as a group rather than an unsupported species identification. A sample with no target evidence is not necessarily free of infection. Review the controls and quality information.

## 9. Scientific methods and references

- [Original ITS1 study — Gaithuma et al. (2019)](https://doi.org/10.1371/journal.pntd.0006842)
- [fastp](https://github.com/OpenGene/fastp)
- [Cutadapt](https://cutadapt.readthedocs.io/)
- [VSEARCH](https://github.com/torognes/vsearch)
- [BLAST+](https://blast.ncbi.nlm.nih.gov/)
- [LULU](https://github.com/tobiasgf/lulu)
- [Snakemake](https://snakemake.readthedocs.io/)

See [scientific methods](docs/SCIENCE.md), [reference provenance](references/README.md) and [computational acceptance](RELEASE_STATUS.md). Historical study reproduction and upgrade procedures belong in separate documentation.

## 10. License

See [LICENSE](LICENSE).
