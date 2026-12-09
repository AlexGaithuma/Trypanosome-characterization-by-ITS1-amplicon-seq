# Changelog

## 2.0.0 — 2026-12-09

Major research-use update to the 2019 ITS1 amplicon workflow.

- Replace the legacy execution path with a pinned Snakemake workflow, fastp QC and insert-size histograms, Cutadapt primer handling, VSEARCH denoising, and local BLAST evidence.
- Preserve non-overlapping forward fragments separately from merged ITS1 variants, count each input fragment at most once, and flag ambiguous results and negative-control signals.
- Include a versioned starter reference panel (202 accession-versioned sequences), provenance, configurable primer profiles, a manifest generator, browser-readable HTML results, and TSV evidence.
- Preserve the original Run.sh, sample archive, license, and legacy README; document the legacy script defects and migration in docs/SCIENCE.md.
- Verify the original sequencing primer profile against public study SRA data and provide reproducible synthetic challenge and real-data pilot evidence.

Validation: 400/400 simulated held-out target fragments recovered, 40 synthetic dimers rejected, and no target calls from the simulated decoy negative. These settings were tuned using the challenge; this is not independent experimental validation. Six Zimbabwe samples and two original study SRA runs were exercised. In SRR7780713, 2,245 T. congolense candidate fragments were recovered through partial-read evidence; no merged denoised variant survived. This is not independently confirmed diagnostic sensitivity or specificity.

Limitations: research use only; candidate taxonomy, not a clinical diagnosis. Reference coverage, PCR bias, ITS copy number, and non-overlapping fragments constrain interpretation. See README.md and docs/SCIENCE.md.
