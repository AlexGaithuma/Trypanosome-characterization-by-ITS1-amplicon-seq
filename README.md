# Trypanosome ITS1 amplicon sequencing — v3.0.0


## Computational acceptance — v3.0.0

![Release](https://img.shields.io/badge/release-v3.0.0-blue)
![Acceptance](https://img.shields.io/badge/computational_acceptance-passed-brightgreen)
![Research use](https://img.shields.io/badge/intended_use-research_only-orange)

The RC7 implementation passed fresh-install native workflow
acceptance testing on a Linux HPC system.

| Simulated held-out taxon | Expected fragments | Recovered fragments |
|---|---:|---:|
| *T. congolense* | 100 | 100 |
| Trypanozoon | 30 | 30 |
| *T. vivax* | 15 | 15 |
| *T. godfreyi* | 5 | 5 |
| **Total** | **150** | **150** |

Additional acceptance results:

- Equal-abundance challenge: 400/400 target fragments recovered.
- Primer-dimer-like fragments: 20/20 rejected.
- Simulated negative control: no target assignments.
- Minority-taxon evidence: five fragments retained as trace evidence.
- Python tests: 22/22 passed.
- Snakemake steps: 8/8 completed.
- Native benchmark runtime: approximately seven seconds.

These are computational benchmark results, not estimates of
field diagnostic sensitivity, specificity or detection limits.
Fragment counts must not be interpreted directly as parasite abundance.

See [release acceptance](RELEASE_STATUS.md) for provenance.



Research-use workflow for paired-end Illumina ITS1 sequencing, based on
[Gaithuma et al. (2019), PLOS Neglected Tropical Diseases](https://doi.org/10.1371/journal.pntd.0006842).
Full and partial representative sequences, conservative taxonomic evidence,
fragment counts, quality/insert-size summaries and metadata-linked results.

## Analyze the original available study

From the existing HPC project, with the trypits environment active:

```bash
unzip ITS1_v3.0.0.zip
CORES=16 bash ITS1_v3.0.0/Run.sh
```

No background execution, pilot, simulated control run, or separate diagnostic
benchmark. This command refreshes the deposited study listing, checks every
available original FASTQ against its documented size/MD5 where available,
downloads missing traceable pairs, retrieves available sample metadata,
runs all cohorts, and writes the final results. Re-run the same command after
an interruption (do not unzip again); Snakemake reuses completed jobs.

Expected project layout:
- data/ZW*_R1_001.fastq and matching R2 (compressed files supported);
- data/SRP159480/SRR*_1.fastq.gz and matching _2 (downloaded if absent).
- SRP159480_runs.tsv, SRP159480_metadata_full.tsv, SRP159480_samples.xml
  (generated/reused by launcher).

The paper and thesis identify SRA study SRP159480. The bundled verified
archive snapshot has 85 Kafue runs. The known local dataset has 130 of the
188 original Hurungwe specimens. Rufunsa comprised 200 flies with two
PCR replicate runs, but the current archive snapshot does not contain them.
A refreshed archive query and a separate SRA discovery query attempt to locate
any additional deposit. Only identifiable records from the original study
are automatically analyzed; unverified hits are listed, not misrepresented as
the study. Missing Rufunsa FASTQs are skipped, not simulated. Biological sample
counts and sequencing units are not interchangeable in a replicate design.

## Analyze new samples

Install the pinned environment in environment.yml and supply a separate R
installation with LULU 0.1.0 (e.g. R 4.4.1, tobiasgf/lulu commit 50187ba).
Set ITS_RSCRIPT to the absolute executable if Rscript is not on PATH.
The project launcher uses the existing HPC R environment by default.
For arbitrary paired reads, generate a manifest:

```bash
python workflow/scripts/manifest.py /path/to/reads --profile aits
CORES=16 bash run_pipeline.sh
```

Edit samples.tsv to specify actual primer profiles and known control roles.
Use `--profile zimbabwe` only for the alternate ZW primer design. For a custom
primer pair use `--profile custom --forward ... --reverse ... --spacer 2`.
Keep different assay designs in separate result roots when applying LULU.
No need to activate a second conda environment if ITS_RSCRIPT is set.

| Profile | Forward | Reverse | 5′ diversity bases |
|---|---|---|---:|
| aits (observed public reads) | CGAAAGTTCACCGATATTGC | AGGAAGCCAAGTCATCCATC | 2 |
| aits_table1 (published core) | CGGAAGTTCACCGATATTGC | AGGAAGCCAAGTCATCCATC | 2 |
| zimbabwe (observed local reads) | GGAAGCAAAAGTCGTAACAAGG | AGGAAGCCAAGTCATCCATC | 2 |

## Workflow and interpretation

1. fastp quality processing, overlap merging and insert-size QC.
2. Cutadapt primer removal; full merged vs partial evidence.
3. VSEARCH expected-error filtering, exact dereplication with abundance,
   UNOISE and UCHIME3, then mapping to surviving variants.
4. Local BLAST+ variant taxonomy; a second evidence layer classifies each
   original paired fragment based on informative mates, compatible orientation
   and reference placement, including usable single-end evidence.
   Identical trimmed mate sequences are searched once per cohort using
   makeblastdb and threaded blastn. Repeated paired calls are cached; read
   abundance and individual IDs remain intact.
5. Native LULU comparison within taxon, length and evidence branch. This is
   exploratory; variant counts before/after are kept separately and raw
   fragment counts are unchanged.
6. Sample metadata is joined by exact accession/sample ID and published cohort
   information. Missing metadata are not inferred.

No PCR deduplication without UMIs; dereplication reduces redundant computation,
not read abundance. Unknown insert sizes are not treated as exact measurements.
Trypanozoon stays unresolved at species/subspecies level. A candidate threshold
of 10 fragments is not a validated diagnostic limit. Low read counts, ambiguous
or divergent assignments and non-target evidence remain visible.

## Main outputs

Open **available_study_results/scientific_report.html** after the study run.

| File | Purpose |
|---|---|
| available_study_results/summary.tsv | Cohort-level processing summary |
| available_study_results/sample_taxon_fragments_metadata.tsv | Sample × taxon fragment counts and metadata |
| available_study_results/sample_metadata.tsv | Available raw ENA/BioSample and cohort metadata |
| available_study_results/sample_detection.tsv | Candidate evidence and review flags |
| available_study_results/computational_efficiency.tsv | Observed dereplication and alignment timing |
| available_study_results/lulu_comparison.tsv | LULU group comparison |
| data_availability.tsv | Deposited and missing data |
| results_<cohort>/variants.tsv and variants.fasta | Representative sequences and full/partial labels |
| results_<cohort>/qc.tsv | Sample read recovery |
| results_<cohort>/samples/*/insert_size.tsv | Observed fastp size bins |
| results_<cohort>/fragment_evidence/ | Per-fragment pair calls, counts and primer-bounded lengths |

Variant counts and raw-fragment counts are different evidence summaries and
must not be added together. Temporary per-sample processing files are cleaned
on successful completion; original reads and permanent evidence are retained.

See docs/SCIENCE.md, references/README.md and RELEASE_STATUS.md for scientific
limitations and reference provenance. Historical AMPtk commands remain in
docs/legacy_AMPTk_Run.sh. Development tests are included but not executed by
the production launcher. This is a stable research-use release based on the computationally accepted RC7 implementation. Field diagnostic validation and journal review are not established.

## Reference extension and migration from RC6

Existing completed RC6 outputs: run `bash ITS1_v3.0.0/Upgrade.sh` from the
project directory. The launcher reuses the original query sequences and
alignments, adds searches against three new independently sourced T. vivax
records, recomputes adaptive fragment evidence, retaxonomizes denoised variants
and reruns only the relevant LULU curation. QC and sequence-generation stages
are preserved. `available_study_results/reference_comparison.tsv` compares RC6
and RC7 sample-by-taxon fragment counts. Keep RC5 and RC6 available (linked
provenance). Fresh inputs: normal `Run.sh`. See RELEASE_STATUS.md.
