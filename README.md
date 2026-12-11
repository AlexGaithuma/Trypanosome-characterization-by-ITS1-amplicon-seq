# Trypanosome ITS1 sequence analysis

**Find trypanosome DNA in your samples and understand the results.**

> Development branch: new features are not yet validated. For the tested paired-end workflow, use the [stable release](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/releases/tag/v3.0.0).

## 1. What does this software do?

Trypanosomes are microscopic parasites that can infect people and animals. ITS1 is a region of their DNA that can help distinguish different groups of trypanosomes.

This software compares DNA sequences from your samples with known reference sequences. It reports which groups have sequence evidence, how many fragments support each group, and which results need further review.

It is a research tool, not a clinical diagnostic test.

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
bash tests/run_mock.sh example_test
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
CORES=8 bash run_pipeline.sh
```

This uses samples.tsv and writes to results by default. Do not use Run.sh for new samples in this development snapshot: that launcher is still specific to the original published study.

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
