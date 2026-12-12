<div align="center">

# 🧬 Trypanosome ITS1 sequence analysis

### From sequencing files to meaningful parasite DNA evidence

![Research use](https://img.shields.io/badge/Use-Research-0072B2)
![Input](https://img.shields.io/badge/Input-Paired_FASTQ-E69F00)
![Platform](https://img.shields.io/badge/Platform-Linux-009E73)
![Refined](https://img.shields.io/badge/v3.0.0-Refined-009E73)
[![Stable release](https://img.shields.io/badge/Stable-v3.0.0-0072B2)](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/releases/tag/v3.0.0)

**[Start here](#1-what-does-this-software-do) · [Computer setup](#4-install-the-current-workflow) · [Try an example](#5-try-the-example) · [Prepare samples](#6-prepare-your-own-samples) · [Understand results](#8-open-and-understand-your-results)**

</div>

| 🔵 Learn | 🟠 Prepare | 🟢 Analyze | 🟣 Understand |
|---|---|---|---|
| What ITS1 tells you | Choose files and primers | Run the example, then your samples | Review evidence and controls |

> [!TIP]
> New to bioinformatics? You do not need to write a program. Follow the numbered steps in order. Commands are intended for a Linux terminal, not an Excel cell or an R console.


> Refined v3.0.0: native computational validation completed on eight real paired-end libraries. Research use only.

## Version 3.0.0 at a glance

[**Download the stable release**](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/releases/latest) · [Scientific methods](docs/SCIENCE.md) · [Validation results](RELEASE_STATUS.md)

| Real input read pairs | Baseline candidates | Refined candidates | Additional candidates |
|---:|---:|---:|---:|
| 39,295 | 9,468 | 21,441 | 11,973 |

These are candidate DNA fragments from eight Kafue libraries, not confirmed infections or a diagnostic sensitivity estimate.

<details>
<summary>Detailed validation and reference scope</summary>


Version 3.0.0 includes two additional candidate recovery modes after baseline fragment classification. All 427 published ASVs (MK131764–MK132190) remain excluded from the production database. The frozen 205-reference panel is unchanged; the exact reference subset used by the held-out mock test is permitted. Other custom reference panels are not yet validated for this rescue implementation.

Native BLAST+ pilot on eight real Kafue libraries: 39,295 pairs, 9,468 baseline target-labelled fragments, 1,778 partial-reference rescues and 10,195 joint-mate rescues, 21,441 total. The held-out in-silico specificity challenge returned 144/144 non-target tests, 2/2 artifacts and 3/3 real regression cases passed. These are computational results, not clinical sensitivity/specificity. No target signal is not confirmed absence of infection. Single-fragment evidence is retained and reported as trace review.

The integrated Snakemake workflow passed all 15 steps on the eight Kafue libraries on 2026-12-11 (7 min 27 s reported runtime). All eight fragment summaries reproduced the pilot exactly, and the graphical HTML report was generated. The same eight-library dataset is included as the bundled example. To analyze the original reads directly with the existing trypits environment:
```bash
CORES=8 bash Run.sh --reads /path/to/Kafue/raw_reads --profile aits --out /path/to/new_results
```
The Kafue observed AITSF variant uses two spacer bases. Read other datasets with the actual laboratory primer sequences and spacer settings. Results include the unchanged baseline `fragment_evidence_refined/`, new `fragment_evidence_sensitive/summary.tsv`, `rescued_fragments.tsv` and `taxon_evidence.tsv`, and the comprehensive report in `visual_results/report.html`. ASV generation and LULU are unchanged; fragment detection and ASV counts are not summed together. The original ASV-oriented basic report remains separate.

</details>

## 1. What does this software do?

Trypanosomes are microscopic parasites that can infect people and animals. ITS1 is a region of their DNA that can help distinguish different groups of trypanosomes.

This software compares DNA sequences from your samples with known reference sequences. It reports which groups have sequence evidence, how many fragments support each group, and which results need further review.

It is a research tool, not a clinical diagnostic test.

## Workflow at a glance

**From raw reads to parasite DNA evidence — two complementary pathways, one report.**

```mermaid
flowchart TD
    A["🧬 Paired FASTQ + primers + controls"] --> B["⚡ Input checks"]
    B --> C["🔵 Discover variants<br/>fastp · Cutadapt · VSEARCH"]
    B --> D["🟠 Recover fragment evidence<br/>Primer trimming · adaptive mate analysis"]
    C --> E["BLAST+ identification<br/>Taxon-compatible LULU curation"]
    D --> F["Competitive BLAST+<br/>Baseline · partial-reference · joint-mate rescue"]
    R[("ITS1 reference library")] --> E
    R --> F
    E --> G["📊 Results & control review<br/>Taxa · fragment counts · ASVs · QC"]
    F --> G
    classDef input fill:#56B4E9,color:#102536,stroke:#0072B2
    classDef variant fill:#0072B2,color:#fff,stroke:#004B78
    classDef fragment fill:#E69F00,color:#17212b,stroke:#986600
    classDef reference fill:#CC79A7,color:#17212b,stroke:#8B416B
    classDef output fill:#009E73,color:#fff,stroke:#00694D
    class A,B input
    class C,E variant
    class D,F fragment
    class R reference
    class G output
```

| 🔵 Discover | 🟠 Recover | 🟢 Interpret |
|---|---|---|
| Representative variants, denoising and chimera screening | Original paired and informative partial reads | Taxonomic evidence, controls and uncertainty |

Variant and fragment counts are complementary, not additive. Fragment percentages are not parasite abundance. Interpret non-detection in the context of assay performance and sample quality (see Section 8).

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

### 🖥️ Choose your computer

| Computer | How to use it | Current validation |
|---|---|---|
| Linux desktop or laptop (x86-64) | Open Terminal and install Conda | Linux HPC engine tested; desktop installation not separately tested |
| Windows 10/11 | Install Ubuntu using [WSL 2](https://learn.microsoft.com/windows/wsl/install); use its Ubuntu terminal | Not yet tested |
| Mac with Intel processor | Prefer a Linux server or Linux virtual machine | Native macOS not yet tested |
| Mac with Apple silicon | Prefer a remote x86-64 Linux server | ARM installation not yet tested |
| University HPC or Linux workstation | Connect using SSH; follow local resource and job policies | Linux HPC engine tested |
| Chromebook or tablet | Use a remote Linux computer if available | Not a supported native installation |

A starting estimate for a small teaching example is 4 CPU threads, 8 GB RAM and 10–20 GB free disk space for tools and data. These are planning estimates, not measured minimum requirements. Large studies require more storage and memory. Start with the small example before processing your entire study.

### 📦 Download the software

Install [Miniforge](https://github.com/conda-forge/miniforge) for your Linux architecture using its official instructions. Close and reopen your terminal after installation. Check that `conda --version` works.

Download the [v3.0.0 release](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/releases/tag/v3.0.0) or use Git:

```bash
git clone --branch v3.0.0 https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq.git
cd Trypanosome-characterization-by-ITS1-amplicon-seq
```

If using the ZIP, extract it and open a terminal inside the extracted folder instead. Use `pwd` to see your current folder and `ls` to list files. You should see Run.sh and environment.yml.

### 🧰 Install the analytical tools

Run the following commands one at a time:

```bash
conda env create -f environment.yml
conda activate trypits
```

The environment includes R and LULU 0.1.0 from Bioconda. No separate R installation is required.

Verify the installation:

```bash
Rscript --vanilla -e 'library(lulu); stopifnot(as.character(packageVersion("lulu")) == "0.1.0")'
```

The integrated environment was successfully installed and tested on Linux x86-64 on 2026-12-11. R loaded LULU 0.1.0 successfully, and the simulated example completed all seven workflow steps, recovered 400/400 target pairs, rejected 20/20 primer dimers, and produced no target calls in simulated decoy/negative controls. This verifies integrated workflow operation, not exact equivalence of all LULU curation decisions to the previous source build. Advanced users may optionally set ITS_RSCRIPT to a compatible Rscript executable.

> [!NOTE]
> Conda creates a separate collection of software called an environment. Activate trypits each time you open a new terminal to run the pipeline.

## 5. Try the example

```bash
bash Run.sh --example
```

The example uses `Kafue_Raw_Pilot.tar` (8 real paired-end libraries from [SRP159480](https://www.ncbi.nlm.nih.gov/sra/?term=SRP159480), 16 original ENA FASTQ files, 39,295 read pairs). The launcher verifies the archive SHA256 and each ENA MD5 checksum, extracts the reads, uses the observed AITSF variant/AITSR primer profile with two spacer bases, runs the full workflow, and compares the results with `tests/kafue_expected.tsv`. Open `kafue_example/results/visual_results/report.html`. Expected recovery: 9,468 baseline, 1,778 partial-reference and 10,195 divergent paired-mate candidates (21,441 total). K44 retains a single trace candidate; K75 has no detected target evidence, not a confirmed negative. The new example wrapper has been checked for archive preparation and expected-count comparison; the archive is now included; fresh-clone execution of the wrapper has not yet been independently observed. For the simulated control test, run `bash Run.sh --mock`.

## 6. Prepare your own samples

For a directory of paired FASTQ files, run:

```bash
bash Run.sh --reads /path/to/reads
```

Enter the actual primer profile and spacer length when prompted. The launcher generates the sample sheet and runs the workflow. Samples are initially labelled unknown; for control-aware analysis use the sample-sheet procedure below. The following detailed instructions are for advanced use.

### 🔵 Step A — Organize the sequencing files

Ask your sequencing provider for demultiplexed paired-end FASTQ files. Demultiplexed means that reads have already been separated by sample. FASTQ files contain DNA letters and quality scores. The suffix .gz means the file is compressed; you do not need to decompress it.

Example folder (illustrative names):

```text
its_project/
  reads/
    Cow01_R1.fastq.gz
    Cow01_R2.fastq.gz
    Cow02_R1.fastq.gz
    Cow02_R2.fastq.gz
    Blank01_R1.fastq.gz
    Blank01_R2.fastq.gz
    Positive01_R1.fastq.gz
    Positive01_R2.fastq.gz
  samples.tsv
```

R1 and R2 are the two reads from opposite ends of the same DNA fragment. They must belong to the same sample and sequencing library. Never duplicate R1 to create a missing R2. If a sample was sequenced across multiple lanes, combine corresponding lanes correctly before generating the sheet.

### 🟠 Step B — Understand the sample sheet

A sample sheet is a small table that tells the software which files belong to which sample and which PCR primers were used. Each row represents one paired sequencing unit. The first row contains seven exact column names.

| Column | Meaning | Example |
|---|---|---|
| sample | Unique name; letters, numbers, dots, underscores or hyphens | Cow01 |
| r1 | Full path to the first FASTQ file | /home/user/its_project/reads/Cow01_R1.fastq.gz |
| r2 | Full path to the matching second FASTQ file | /home/user/its_project/reads/Cow01_R2.fastq.gz |
| forward | Forward PCR primer, written 5′ to 3′ | CGGAAGTTCACCGATATTGC |
| reverse | Reverse PCR primer, written 5′ to 3′, not reverse-complemented | AGGAAGCCAAGTCATCCATC |
| spacer | Number of leading diversity bases before each primer, 0–8 | 2 |
| role | Sample or control category | sample |

**[Download the editable sample-sheet example](examples/samples.example.tsv)** — contains four illustrative rows. Replace every example path and confirm the primer settings before running. The example does not contain actual sequencing files.

| Sample | R1 filename | R2 filename | Role |
|---|---|---|---|
| Cow01 | Cow01_R1.fastq.gz | Cow01_R2.fastq.gz | sample |
| Cow02 | Cow02_R1.fastq.gz | Cow02_R2.fastq.gz | sample |
| Blank01 | Blank01_R1.fastq.gz | Blank01_R2.fastq.gz | negative |
| Positive01 | Positive01_R1.fastq.gz | Positive01_R2.fastq.gz | positive |

This shortened table is for explanation only. The actual TSV must include all seven columns and absolute file paths.

### 🟢 Step C — Generate the sheet automatically

Keep the original FASTQ files unchanged. From the software folder, generate a sample sheet using the included manifest tool:

```bash
python workflow/scripts/manifest.py /path/to/reads --profile AITSF_AITSR
```

Replace /path/to/reads with the real folder containing your FASTQ files. The command writes samples.tsv and automatically pairs supported R1/R2 filenames. It refuses to overwrite an existing sheet.

### 🟣 Step D — Edit and save the sheet

Open samples.tsv in Excel, LibreOffice Calc or a plain text editor. Select **Tab** as the delimiter when importing. Keep the header unchanged, use one row per sequencing unit, and save as tab-separated text (.tsv), not .xlsx or comma-separated CSV. If Excel adds .txt, rename the saved file to samples.tsv. Avoid automatic conversion of sample identifiers to dates or numbers.

| Role | Use it for |
|---|---|
| sample | Your biological specimen |
| negative | Extraction blank or no-template control |
| positive | Known positive control |
| mock | Artificial mixture with known contents |
| unknown | Role not yet known; review before analysis |

The manifest initially labels samples unknown. Edit the roles to reflect your experiment. Do not label a sample negative merely because you expect no infection.

For metadata-based reporting, keep a separate tab-separated table with a unique `sample` column and actual host, location, date, treatment or other attributes. The graphical report supports supplied metadata; do not invent missing values. See the report script's `--help` for supported options.

> [!IMPORTANT]
> Check that all seven columns are present, sample IDs are unique, paths exist, every R1 has the correct R2, and primer sequences match your experiment. Use absolute paths in the current launcher.

### 🧬 Published trypanosome ITS primers

Use the primer names from your laboratory records and the original publication. All sequences below are written 5′–3′. The forward and reverse columns in samples.tsv contain sequences, not primer names.

| Published forward / reverse names | Forward sequence | Reverse sequence | Source and assay |
|---|---|---|---|
| AITSF / AITSR | CGGAAGTTCACCGATATTGC | AGGAAGCCAAGTCATCCATC | [Gaithuma et al. 2019, Table 1](https://doi.org/10.1371/journal.pntd.0006842.t001); ITS1 |
| ITS1 CF / ITS1 BR | CCGGAAGTTCACCGATATTG | TTGCTGCGTTCTTCAACGAA | Njiru et al. 2005; [sequence confirmation](https://pmc.ncbi.nlm.nih.gov/articles/PMC2615751/); ITS1 |
| ITS1 / ITS2 | GATTACGTCCCTGCCATTTG | TTGTTCGCTATCGGTCTTCC | Cox et al. 2005; outer nested ITS assay |
| ITS3 / ITS4 | GGAAGCAAAAGTCGTAACAAGG | TGTTTTCTTTTCCTCCGCTG | Cox et al. 2005; inner nested ITS assay |
| ITS1-OutF / ITS1-OutR | TGCAATTATTGGTCGCGC | CTTTGCTGCGTTCTT | [Adams et al. 2006](https://doi.org/10.1016/j.actatropica.2006.10.002); outer nested ITS1, names as reported in subsequent studies |
| ITS1-InF / ITS1-InR | TAGAGGAAGCAAAAG | AAGCCAAGTCATCCATCG | Adams et al. 2006; inner nested ITS1, names as reported in subsequent studies |

Cox primer sequences and nesting order are independently documented in [Ahmed et al. 2008](https://pmc.ncbi.nlm.nih.gov/articles/PMC2615751/). The Adams sequences and aliases above are documented in [Weber et al. 2019, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6792248/) (ITS1-out1/out2 and ITS1-in1/in2). Primer names can differ between papers: always compare the actual sequences.

### Select your primer pair

For the published AITSF and AITSR primers, select `AITSF_AITSR`. The other published pairs in the literature table can be entered using the custom option; they require assay-specific validation.

<details>
<summary>Historical sequencing configurations — only for reproducing older datasets</summary>

| Profile | Forward sequence (5′–3′) | Reverse sequence (5′–3′) |
|---|---|---|
| AITSF_variant_AITSR | CGAAAGTTCACCGATATTGC | AGGAAGCCAAGTCATCCATC |
| ITS3_AITSR | GGAAGCAAAAGTCGTAACAAGG | AGGAAGCCAAGTCATCCATC |

These are observed historical read configurations, not additional published primer pairs. The first differs from published AITSF at base 3; the second combines Cox ITS3 with AITSR rather than ITS4. Both default to two leading spacer bases. Older command aliases remain accepted for reproducibility.

</details>

For a new library made with the published AITSF/AITSR pair and two leading diversity bases, use:

```bash
python workflow/scripts/manifest.py /path/to/reads --profile AITSF_AITSR
```

For ITS1 CF/ITS1 BR, for example, if reads start directly at the primers with no leading spacer:

```bash
python workflow/scripts/manifest.py /path/to/reads --profile custom --forward CCGGAAGTTCACCGATATTG --reverse TTGCTGCGTTCTTCAACGAA --spacer 0
```

The spacer is a sequencing-library property, not an intrinsic property of the published primer. Check your actual reads and library design. For nested PCR, enter the pair that produced the sequenced amplicon, not automatically the outer pair.

> [!IMPORTANT]
> The literature catalogue documents published assays, not validated pipeline compatibility. Cox outer/inner ITS assays may span regions beyond ITS1; reference coverage and trimming must be checked before use. The Adams and CF/BR pairs have not yet passed assay-specific pipeline acceptance. Custom non-degenerate sequences can be entered, but successful input parsing does not establish biological accuracy. Analyze distinct assays separately and test known controls before scaling.


## 7. Run your samples

From the software directory:

```bash
CORES=8 bash Run.sh --samples samples.tsv
```

This uses samples.tsv and writes to results in your current directory by default. The simplified real-read launcher passed the eight-library Kafue end-to-end test. Historical study reproduction and RC6 upgrade utilities are preserved in the [original release source](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/tree/2aaaab5f67fa325bdd842917b34837993f3c1b94). They are not current entry points.

## 8. Open and understand your results

Automatic graphical reporting passed the eight-library Kafue end-to-end workflow on 2026-12-11. To generate the enhanced report from completed results without rerunning analysis, use `bash Run.sh --report-only kafue_example/results`. Use this only when the enhanced report does not already exist.

Open `results/visual_results/report.html` in a browser. The original basic report remains at `results/report.html`.

| File inside results/ | What it tells you |
|---|---|
| visual_results/report.html | Comprehensive graphical results explorer and downloadable tables |
| report.html | Original basic summary of variants and quality |
| qc.tsv | Read recovery for each sample |
| sample_detection.tsv | Candidate target evidence and review status |
| fragment_evidence_refined/taxon_evidence.tsv | Baseline refined fragment counts by sample and taxon |
| fragment_evidence_sensitive/summary.tsv | Baseline, partial-reference and joint-mate recovery counts |
| fragment_evidence_sensitive/taxon_evidence.tsv | Integrated candidate evidence by taxon and mode |
| fragment_evidence/primer_bounded_lengths.tsv | Observed primer-bounded lengths |
| variants.tsv | Representative sequences and assignments |
| variants.fasta | Representative DNA sequences |
| lulu_comparison.tsv | Exploratory comparison before and after variant curation |
| curated_asvs.fasta | Curated representative sequences |

A fragment count is not a parasite count. Variant counts and fragment counts are separate summaries. Do not add them together. Trypanozoon is reported as a group rather than an unsupported species identification. Interpret non-detection using the published assay sensitivity, sample quality and controls described below. Review the controls and quality information.

### Read your results in the right order

| First check | Then ask |
|---|---|
| qc.tsv | Did the sample provide enough usable sequence evidence? |
| sample_detection.tsv | Which target groups have candidate or trace evidence? |
| Negative controls | Could contamination explain any candidate signal? |
| variants.tsv and variants.fasta | Which representative sequences support the assignments? |

The current candidate-review threshold is 10 fragments, not an experimentally established detection limit. A negative control with target evidence triggers review of that taxon. Positive controls should be checked against their expected contents; the software does not automatically establish that every positive control passed.

### Published experimental sensitivity

The AITSF/AITSR assay builds on experimental validation by [Gaithuma et al. (2019)](https://doi.org/10.1371/journal.pntd.0006842). Serial dilutions of cloned ITS1 targets were tested by PCR and agarose gel visualization.

| Species | AITSF/AITSR (copies/reaction) | CF/BR (copies/reaction) | Improvement |
|---|---:|---:|---:|
| *T. brucei* | 1,000 | 100,000 | 100-fold |
| *T. simiae* | 1,000 | 10,000 | 10-fold |
| *T. congolense* | 1,000 | 10,000 | 10-fold |
| *T. vivax* | 1,000 | 1,000 | Equivalent |
| *T. godfreyi* | 1,000 | 1,000 | Equivalent |

See [Supplementary Figure S1](https://doi.org/10.1371/journal.pntd.0006842.s001) for the experimental comparison. The original two-step PCR and sequencing approach also confirmed weak amplification signals, distinguished similarly sized *T. vivax* and *T. godfreyi* amplicons, and supported mixed-taxon detection ([Figure 4](https://doi.org/10.1371/journal.pntd.0006842.g004)).

These observed plasmid-PCR thresholds are not a formal 95% detection limit, a whole-parasite detection limit, or a clinical sensitivity estimate. They establish the experimental foundation of the published assay, distinct from computational validation of the updated software.

### Interpretation of non-detection

No supported target DNA evidence means the target was not detected under the applied assay and analytical conditions. Interpretation depends on sample quality, controls, primer compatibility, sequencing coverage and assay performance. Low-level trace evidence and inadequate-quality samples require separate review.

### Further scientific validation objectives

Build on the published assay and stable v3 engine by evaluating correct fragment recovery, minority-taxon detection, length-dependent recovery bias and control-based interpretation. Validate each additional primer assay and sequencing platform independently before claiming equivalent sensitivity. Use small representative real datasets and known controls before scaling; retain the existing engine unless comparative evidence demonstrates improvement.

### What has been tested?

The original v3.0.0 computational benchmark recovered 150/150 simulated held-out target fragments across four taxonomic groups, recovered 400/400 fragments in an equal-abundance challenge, rejected 20/20 primer-dimer-like fragments, and returned no target assignments for the simulated negative control. Five minority fragments were retained as trace evidence. These results apply to the original v3.0.0 engine; refined acceptance results are described above. See [release acceptance](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/blob/v3.0.0/RELEASE_STATUS.md).

## 9. Scientific methods and references

- [Original ITS1 study — Gaithuma et al. (2019)](https://doi.org/10.1371/journal.pntd.0006842)
- Chen et al. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. [Bioinformatics](https://doi.org/10.1093/bioinformatics/bty560) · [Software](https://github.com/OpenGene/fastp)
- Martin (2011). Cutadapt removes adapter sequences from high-throughput sequencing reads. [EMBnet.journal](https://doi.org/10.14806/ej.17.1.200) · [Software](https://cutadapt.readthedocs.io/)
- Rognes et al. (2016). VSEARCH: a versatile open source tool for metagenomics. [PeerJ](https://doi.org/10.7717/peerj.2584) · [Software](https://github.com/torognes/vsearch)
- Camacho et al. (2009). BLAST+: architecture and applications. [BMC Bioinformatics](https://doi.org/10.1186/1471-2105-10-421) · [Software](https://blast.ncbi.nlm.nih.gov/)
- Frøslev et al. (2017). Algorithm for post-clustering curation of DNA amplicon data yields reliable biodiversity estimates. [Nature Communications](https://doi.org/10.1038/s41467-017-01312-x) · [Software](https://github.com/tobiasgf/lulu)
- Mölder et al. (2021). Sustainable data analysis with Snakemake. [F1000Research](https://doi.org/10.12688/f1000research.29032.2) · [Software](https://snakemake.readthedocs.io/)

See [scientific methods](docs/SCIENCE.md), [reference provenance](references/README.md) and [computational acceptance](RELEASE_STATUS.md). Earlier development experiments, figures, original scripts and migration utilities are preserved in the [immutable release source](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/tree/2aaaab5f67fa325bdd842917b34837993f3c1b94) for reproducibility. Use `Run.sh` for new analyses.

## 10. Troubleshooting and glossary

| What you see | What to check |
|---|---|
| conda: command not found | Install Miniforge and reopen your terminal |
| Missing required tool | Activate trypits and check installation |
| No complete pairs or missing mates | Confirm matching filenames and both files exist |
| Sample sheet already exists | Edit the existing sheet or choose a new output name |
| Missing or reused FASTQ | Correct paths; do not assign one file to multiple samples |
| No target evidence | Review quality, primers, reference coverage and controls; interpret non-detection in the context of assay performance |
| Interrupted analysis | Repeat the same command with the same paths and settings; Snakemake can reuse completed jobs |

| Term | Simple meaning |
|---|---|
| ITS1 | A DNA region used to help distinguish organisms |
| Amplicon | DNA copied by PCR |
| Primer | Short DNA sequence used to start PCR |
| Insert size | Length of the sequenced DNA fragment; overlap-based estimates are not available for every fragment |
| Variant | A representative DNA sequence found in the reads |
| Chimera | A possible artificial sequence made from different templates |
| Taxon | A named biological group |
| Metadata | Information describing a sample |
| TSV | A text table with columns separated by tabs |
| FASTA | DNA sequences with names, without per-base quality scores |

## 11. Citation, support and license

### How to cite this software

If you use this software in research, please cite the original study (APA 7th edition):

Gaithuma, A. K., Yamagishi, J., Martinelli, A., Hayashida, K., Kawai, N., Marsela, M., & Sugimoto, C. (2019). A single test approach for accurate and sensitive detection and taxonomic characterization of trypanosomes by comprehensive analysis of internal transcribed spacer 1 amplicons. *PLOS Neglected Tropical Diseases, 13*(2), Article e0006842. https://doi.org/10.1371/journal.pntd.0006842

Also cite the analytical tools above and the exact software release or Git commit you used. Record the primer sequences, reference version and analysis settings.

For questions or reproducible errors, use [GitHub Issues](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/issues). Include your operating system, software version, command and error message. Do not upload confidential sample metadata.

See [LICENSE](LICENSE).

[↑ Return to the top](#-trypanosome-its1-sequence-analysis)

