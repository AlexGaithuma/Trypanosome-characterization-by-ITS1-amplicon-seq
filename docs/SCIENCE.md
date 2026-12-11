# Scientific design and verification

## Objective

Recover as much **taxonomically informative, authentic ITS1 sequence evidence** as permitted by variable amplicon lengths and sequencing quality, correctly detect mixed trypanosome DNA signals where supported, and retain uncertainty rather than forcing species or strain labels.

This is an independent modernization of the published 2019 method, not a recreation of AMPtk's historical outputs. The original script and archive remain unchanged. The current scope is demultiplexed paired-end Illumina FASTQ; Nanopore and PacBio amplicon sequencing require separate chemistry-specific validation and have not been implemented.

## Audit of the legacy script (original commit 83adf4f)

| Original location | Finding | v2 response |
|---|---|---|
| Line 2 | Blank line before shebang; placeholders and unquoted path expansions | Explicit sample sheet, Bash strict mode and Snakemake-managed outputs |
| Line 16 | The supplied Zimbabwe FASTQ R1 starts predominantly with the alternate GGAAGCAAAAGTCGTAACAAGG primer after two diversity bases, not the hardcoded CGAAAGTTCACCGATATTGC | Separate observed Zimbabwe primer profile; explicit AITS and custom profiles. The legacy AITS primer itself is supported by two public Kafue runs (see below), so this is a dataset-specific mismatch, not a universal error. The reads are evidence of sequenced primer sequence, not a substitute for original oligo records. |
| Lines 16–20 | Relaxed historical overlap settings, fixed 600-bp setting and edited AMPtk source; nonportable old tool versions | Pinned stock fastp/Cutadapt; overlap criteria 30 bp, at most 3 mismatches and 5% mismatch rate; preserve separate partial branch |
| Line 20 | maxEE 8 regardless of read length and quality profile | Configurable default maxEE 5; count losses by branch, evaluate locally with mocks |
| Line 25 | Fixed index-bleed filter 0.005 | Retain variant counts, review negative controls and low counts; no universal automatic subtraction. A run-specific index misassignment threshold needs suitable physical controls. |
| Line 31 | LULU co-occurrence/abundance may remove genuine closely related co-infections | No routine LULU; explicit denoising and chimera removal. Validate rare variants against physical mocks. |
| Line 37 | 85% identity with single hit forces an arbitrary species label; remote nt results may change over time | Versioned local panel, multiple near-best hits, explicit unresolved/divergent/ambiguous calls |
| Lines 39–48 | Fragile remote RID parsing, invalid `scomOUTs` output field and glob concatenation that can pick up previous output | A single local BLAST command with explicit supported TSV columns; no remote RID |
| Line 52 | `NR>1` drops the first genuine record in headerless BLAST tabular output; 60% coverage inconsistent with earlier 95% filter | Parse all rows, evaluate coverage and identity in one place |
| Lines 55–69 | Hard-coded historical accession/subtype relabeling can misrepresent taxonomy; Tsavo naming is particularly problematic | Accession-versioned conservative taxonomy, separate Trypanozoon and Tsavo reporting groups; no subtype claims based on top hits |
| Lines 73–87 | Removing spaces and concatenating accession/name fields destroys structure; discarding no-hit sequences hides unresolved diversity; duplicate -o option | Structured TSV with status and best-hit evidence, retain unresolved and non-targets |
| Lines 91–96 | Species FASTA extraction by substring misses taxa beyond the hard-coded list | Stable sequence-derived identifiers and complete variant table; users can filter by evidence rather than header substring |

Legacy methodological parameters were appropriate to the 2019 implementation context; not every design choice is a software bug. Changes above are proposed safeguards for the updated scientific objective.

## Why fastp is useful for ITS1

1. Reports overlap-inferred insert-size distributions, candidate primer dimers/short fragments, base quality and raw retention without separate heavy QC tooling.
2. Merges trustworthy overlaps while keeping unmerged mates and orphan reads separately. Do **not** enable `--include_unmerged` because it can emit both mates independently and mix full/partial evidence.
3. In fastp **1.0.1** source, insert-size statistics are accumulated by thread 0, not every read pair when multithreading. The histogram index is the size in bases; the `unknown` bin combines non-overlapping pairs and estimated inserts at least 512 bp (see [source](https://github.com/OpenGene/fastp/blob/v1.0.1/src/peprocessor.cpp) and [options.cpp](https://github.com/OpenGene/fastp/blob/v1.0.1/src/options.cpp)). The histogram denominator is its own sum plus unknown, not raw read pairs. Therefore unknown is **not** the number of all nonmerged pairs.
4. The raw peak is not necessarily the ITS1 sequence length; it includes primer and spacer bases. The QC short bin is calculated below the chosen primer-free minimum plus both primer/spacer lengths. A 56-bp peak in a library designed for >100-bp ITS sequences is evidence of short products, not taxonomic identification.
5. Exact sequence lengths are reported after primer removal for merged variants; partial R1 lengths are not estimates of full amplicon length. Never rank species from fastp peaks.

## Scientific method and acceptance gates

- Validate mate IDs and counts before processing and retain all original FASTQ inputs.
- fastp overlap QC + mutually exclusive merged/unmerged/orphan streams; no deduplication. Cutadapt requires both primer ends on merged reads; unmerged read pairs both have their front primer required, and reverse primer read-through is removed. Forward orphans require their forward primer. Reverse-only orphans are recorded but not counted as R1 evidence.
- Expected-error filtering is followed by VSEARCH full-length dereplication, UNOISE3 denoising and UCHIME3 de novo chimera removal per sample and per branch. This keeps low-quality and low-abundance errors from becoming unrestricted variants, without treating full and partial sequences as interchangeable ASVs.
- Map dereplicated observations to surviving denoised variants at ≥98% global identity and ≥99% query and target coverage. Assign only one unique top hit; tied variants remain unassigned. This is an analytical support estimate (not raw exact-match-only abundance), and could still merge genuine close variants; thresholds need physical validation.
- Local BLAST compares each variant to the versioned panel, retaining evidence of near-best taxa. Default candidate rules are ≥90% query coverage, ≥90% identity and consideration of hits within 5% of the best bitscore. Different taxa in this window are ambiguous. A top match below 95% identity is a divergent candidate. No universal species cutoff is claimed.
- A sample's candidate counts are the sum of the disjoint merged and partial branch assignments. Candidates below 10 assigned fragments and negative-control signals remain visible. The study must use labelled independent controls and define a run-specific detection threshold before calling prevalence.

### Validation gate A — reference-holdout mixed challenge

The exact four parent accessions (U22315.1, AF306774.1, JN673394.1, JN673385.1) are excluded from the BLAST panel. Synthetic Illumina-like reads are constructed from their actual GenBank sequences, with 100 fragments/taxon, 2×300 bp where sufficient length, three introduced single-base errors per mate across each taxon's 100 pairs, and 20 short dimer-like fragments. This tests computational discrimination and length recovery, **not** experimental PCR bias or diagnostic sensitivity. A separate simulated negative sample contains 30 fragments derived from Bodo caudatus plus 20 dimers; its exact reference is retained (a non-target recognition test, not holdout).

| Truth | Input pairs | Assigned merged | Assigned partial | Result |
|---|---:|---:|---:|---|
| T. congolense | 100 | 0 | 100 | Candidate recovered |
| T. godfreyi | 100 | 100 | 0 | Divergent candidate recovered |
| T. vivax | 100 | 100 | 0 | Divergent candidate recovered |
| Trypanozoon | 100 | 100 | 0 | Candidate recovered |
| Dimer-like artifacts in mixed sample | 20 | 0 | 0 | Excluded |
| Bodo caudatus control | 30 | 30 | 0 | Correctly non-target |
| Dimer-like artifacts in negative sample | 20 | 0 | 0 | Excluded |

**Observed 400/400 assigned target pairs and no target calls in simulated negative.** Merge-only would have recovered 300/400 and missed the long taxon entirely. The initial 95% identity gate rejected both held-out T. vivax and T. godfreyi; the revised evidence policy preserves these as divergent, explicitly requiring confirmation. This is a narrowly scoped, method-development challenge, not an independent performance estimate: thresholds were selected in response to these same results. Reproduction: `tests/run_mock.sh`. Actual outputs: [mock QC](validation/mock_qc.tsv), [mock taxon counts](validation/mock_taxon_counts.tsv), [mock variant evidence](validation/mock_variants.tsv).

### Validation gate B — real repository FASTQ pilot

Six samples selected to span higher and very low read depths: ZW13, ZW46, ZW69, ZW77, ZW102 and ZW151. No sample-specific true labels or sequence-confirmed controls were present in the archive.

| Measure | Observed |
|---|---:|
| Input pairs | 18,001 |
| Successful fastp merges | 1,846 |
| Retained unmerged pairs | 2,065 |
| Forward orphans | 241 |
| Reverse orphans | 1 |
| Pairs discarded in fastp | 13,848 |
| Merged reads passing primer and EE | 1,677 |
| Partial R1 reads passing primer and EE | 1,919 |
| Assigned merged fragments | 1,466 |
| Assigned partial fragments | 1,112 |
| Total assigned fragments | 2,578 (14.32% raw) |
| Assigned to trypanosome candidate labels | 1,969 |
| Assigned but unresolved | 609 |

Five of six libraries had a 56-bp raw fastp insert peak; ZW151 had four input pairs, none with supported primer evidence. The large loss is consistent with very short raw reads and stringent informative-sequence requirements, not evidence of parasite absence. Non-overlapping R1 evidence contributed 43.1% of all assigned fragments and recovered the only T. congolense candidate in ZW102. Mixed candidate signals for Trypanozoon and divergent T. vivax were observed in ZW69 and ZW77. These are provisional, not ground-truth infection calls.

[QC data](validation/qc.tsv) · [Taxon data](validation/taxon_counts.tsv) · [Variant evidence](validation/variants.tsv). Verified on Linux x86-64 with fastp 1.0.1, Cutadapt 5.2, VSEARCH 2.30.0, BLAST+ 2.17.0 and Snakemake 9.27.2. The pinned versions are those actually used, not an untested newest-release claim.

### Additional AITS-profile validation — original SRA study

Two small paired-end runs from SRP159480/PRJNA489157 were downloaded directly from the ENA FASTQ archive: SRR7780684 (K8) and SRR7780713 (K2). Inspection verified dominant forward primer CGAAAGTTCACCGATATTGC and reverse primer AGGAAGCCAAGTCATCCATC after two diversity bases. This establishes that the original script's AITS forward sequence is correct for these runs, while the repository's Zimbabwe sample uses a different forward primer. It also motivates selecting primers from actual sequencing evidence rather than treating publication or code strings as universal.

| Run | Input pairs | Assigned fragments | Candidate evidence | Partial candidate fragments |
|---|---:|---:|---|---:|
| SRR7780684 / K8 | 5,530 | 4,885 (88.34%) | T. godfreyi: 4,756 | 3,148 |
| SRR7780713 / K2 | 5,271 | 2,245 (42.59%) | T. congolense: 2,245 | 2,245 |

These are real data and demonstrate that non-overlap rescue is useful on the original assay, not just simulation. In K2, a merge-only analysis would have retained only one primer-passing fragment before variant inference; the partial branch recovered 2,245 candidate T. congolense fragments. These run-specific labels are still candidates: independently confirmed infection truth and laboratory controls were not identifiable from the retrieved run metadata.

[QC](validation/aits_qc.tsv) · [Taxon counts](validation/aits_taxon_counts.tsv) · [Variant evidence](validation/aits_variants.tsv). Public data: [SRR7780684](https://www.ncbi.nlm.nih.gov/sra/?term=SRR7780684), [SRR7780713](https://www.ncbi.nlm.nih.gov/sra/?term=SRR7780713).

### Gate C — production validation (NOT yet passed)

Do not infer diagnostic sensitivity/specificity or publish epidemiological prevalence from the two pilot gates. Before release as a validated production assay, test independent physical single-species controls (including sparse/divergent taxa), mixed controls at different ratios, true negatives, batch-specific index cross-talk and independently validated field samples. Compare against the original AMPtk approach where reproducible and against orthogonal species-specific PCR/sequence evidence; report sensitivity, specificity, analytical limit of detection, replicate reproducibility, false positives and length-stratified recovery. Do not change thresholds simply to maximize positivity. None of those lab outcomes is established here.

## Deployment decision

**One workflow engine: Snakemake with a pinned Conda environment and a minimal Bash launcher.** It is reproducible, resumes failed/incomplete jobs, supports HPC parallelism and does not require users to learn Python. The spreadsheet-driven input and browser HTML results are the primary interfaces. Nextflow is also excellent for distributed workloads, especially nf-core and Seqera deployments, but a second implementation would add maintenance without improving biological accuracy. General-purpose nf-core/ampliseq is valuable for conventional amplicons but its standard paired-end path must be adapted to preserve ITS1 long fragments; do not use it out of the box as a substitute for this length-aware flow. Apptainer/Singularity is a deployment/container technology, not a workflow engine. Add a pinned image or Galaxy wrapper only after the scientific workflow stabilizes; a Jupyter notebook is valuable for downstream exploration but not for running the core pipeline. No container image or GUI deployment is claimed yet.

## Literature

1. Gaithuma AK et al. 2019. Comprehensive ITS1 amplicon analysis of trypanosomes. *PLoS Negl Trop Dis* 13:e0006842. [DOI](https://doi.org/10.1371/journal.pntd.0006842). Original method/primer rationale, mixed infections, overlapping lengths, partial-read rescue, Trypanozoon limits.
2. Chen S et al. 2018. fastp. *Bioinformatics* 34:i884–i890. [DOI](https://doi.org/10.1093/bioinformatics/bty560). [Tool documentation](https://github.com/OpenGene/fastp).
3. Martin M. 2011. Cutadapt. *EMBnet.journal* 17:10–12. [DOI](https://doi.org/10.14806/ej.17.1.200). [Linked adapters](https://cutadapt.readthedocs.io/en/stable/guide.html#linked-adapters).
4. Rognes T et al. 2016. VSEARCH. *PeerJ* 4:e2584. [DOI](https://doi.org/10.7717/peerj.2584). [Tool documentation](https://github.com/torognes/vsearch).
5. Callahan BJ et al. 2016. DADA2. *Nat Methods* 13:581–583. [DOI](https://doi.org/10.1038/nmeth.3869). Strong error modelling approach; a validation comparator, not presumed inferior.
6. Palmer JM et al. 2018. Non-biological synthetic spike-in controls and AMPtk. *PeerJ* 6:e4925. [DOI](https://doi.org/10.7717/peerj.4925). Variable-length artefacts, index bleed, mock-based optimization and PCR abundance bias.
7. Mölder F et al. 2021. Sustainable data analysis with Snakemake. *F1000Research* 10:33. [DOI](https://doi.org/10.12688/f1000research.29032.3).
8. Marsela M et al. 2020. Molecular identification of trypanosomes in cattle in Malawi using PCR and nanopore sequencing. *Parasite* 27:46. [DOI](https://doi.org/10.1051/parasite/2020043). ITS sequencing and separate SRA confirmation.
9. Squarre D et al. 2020. Diversity of trypanosomes in wildlife of the Kafue ecosystem, Zambia. *Int J Parasitol Parasites Wildl* 12:34–41. [DOI](https://doi.org/10.1016/j.ijppaw.2020.04.005). Expanded application to wildlife and orthogonal SRA evidence.
10. [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/Blast.cgi), [NCBI GenBank](https://www.ncbi.nlm.nih.gov/genbank/), and [nf-core/ampliseq documentation](https://nf-co.re/ampliseq/).

## RC5 end-to-end execution
The production study launcher does not execute separate benchmarks. Paired
fragment classification uses local indexed BLAST+ with multithreading,
dereplication and cached pair classifications. The database backend has not
yet been compared on all real reads. Existing provisional thresholds and
distinct full/partial evidence remain; fixed overlap settings are not proof of
adaptive insert-size processing. Evaluate actual recovery, ambiguous taxa,
minority infections, LULU changes and independent controls after execution.

## RC6 refinement

A stricter expected-error cap is applied only to exclusively R2-supported
fragment assignments, not to merged/paired evidence. Retain the longest
prefix of the previously aligned, primer-trimmed sequence with cumulative
Phred-derived expected errors <=2. New prefixes of at least 100 nt are
dereplicated and classified using native BLAST+; require consistent taxon,
>=95% identity, >=90% query coverage, appropriate reference orientation, and
competitive near-best agreement. Inadequate or changed labels remain
unresolved with explicit reasons. Weak-mate veto is relaxed only when the
informative mate meets the same strong alignment requirements and the other
mate lacks a credible near-best alignment. Same-taxon incompatible placement
is not forced. Counts are fragment-level, one per original pair. The original
calls and ASV/LULU outputs are preserved separately. See RELEASE_STATUS.md.
