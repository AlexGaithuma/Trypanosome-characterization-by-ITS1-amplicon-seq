# Changelog

## 3.0.0 — refined revision, 2026-12-11

- Partial-reference and joint-mate divergent recovery with retained trace evidence and unchanged production references.
- Integrated R/LULU environment, graphical report and eight checksum-verified Kafue example libraries.
- Native workflow: 15/15 steps; 39,295 input pairs; 9,468 baseline and 11,973 additional candidates (21,441 total).
- In-silico specificity panel: 144/144 non-target, 2/2 artifact and 3/3 real regression cases passed. Not laboratory diagnostic validation.

## 3.0.0 — original revision, 2026-12-11

Stable research-use release based on the accepted RC7 implementation.

### Added and improved

- Adaptive paired-fragment refinement using primer-bounded
  sequence evidence and observed insert-size information.
- Competitive taxonomic assignment with explicit ambiguous,
  divergent, non-target and trace evidence.
- Expanded reference coverage, including three independently
  sourced T. vivax accessions.
- Cohort-level dereplication and cached repeated paired calls
  without changing original fragment abundance.
- Exploratory native LULU comparisons within compatible
  taxonomic, length and evidence groups.
- Exact accession-based metadata integration.
- Incremental reference upgrade from completed RC6 results,
  preserving unaffected QC and sequence-generation stages.
- Expanded reproducible computational acceptance tests.

### Computational acceptance

- Held-out challenge: 150/150 target fragments recovered.
- Equal-abundance challenge: 400/400 target fragments recovered.
- Primer-dimer-like fragments: 20/20 rejected.
- Simulated negative control: zero target assignments.
- Five-fragment minority evidence retained as trace evidence.
- 22 Python tests and eight Snakemake steps passed.
- Native benchmark runtime approximately seven seconds.

### Limitations

Research use only. Computational acceptance does not establish
field diagnostic performance, quantitative parasite abundance
or independent biological validation.


## 2.0.0 — 2026-12-09

Major research-use update to the 2019 ITS1 amplicon workflow.

- Replace the legacy execution path with a pinned Snakemake workflow, fastp QC and insert-size histograms, Cutadapt primer handling, VSEARCH denoising, and local BLAST evidence.
- Preserve non-overlapping forward fragments separately from merged ITS1 variants, count each input fragment at most once, and flag ambiguous results and negative-control signals.
- Include a versioned starter reference panel (202 accession-versioned sequences), provenance, configurable primer profiles, a manifest generator, browser-readable HTML results, and TSV evidence.
- Preserve the original Run.sh, sample archive, license, and legacy README; document the legacy script defects and migration in docs/SCIENCE.md.
- Verify the original sequencing primer profile against public study SRA data and provide reproducible synthetic challenge and real-data pilot evidence.

Validation: 400/400 simulated held-out target fragments recovered, 40 synthetic dimers rejected, and no target calls from the simulated decoy negative. These settings were tuned using the challenge; this is not independent experimental validation. Six Zimbabwe samples and two original study SRA runs were exercised. In SRR7780713, 2,245 T. congolense candidate fragments were recovered through partial-read evidence; no merged denoised variant survived. This is not independently confirmed diagnostic sensitivity or specificity.

Limitations: research use only; candidate taxonomy, not a clinical diagnosis. Reference coverage, PCR bias, ITS copy number, and non-overlapping fragments constrain interpretation. See README.md and docs/SCIENCE.md.
