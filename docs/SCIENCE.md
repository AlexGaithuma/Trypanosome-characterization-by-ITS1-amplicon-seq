# Scientific methods — v3.0.0

The published v3.0.0 release is a paired-end ITS1 amplicon research workflow. This document describes the actual release implementation, not a proposed future method. See [acceptance results](../RELEASE_STATUS.md) and the [reference panel](../references/README.md).

## Two complementary analytical pathways

1. **ASV characterization:** fastp read processing and observed insert-size information; Cutadapt primer removal; VSEARCH representative variants, denoising and chimera screening; competitive BLAST+ classification; LULU curation restricted to compatible taxon, length and evidence groups. Counts from this pathway are not added to raw-fragment detection counts.
2. **Fragment evidence:** independent analysis of original paired reads, baseline competitive classification, adaptive mate refinement and additional candidate recovery for unresolved, ambiguous and previously short-rejected fragments. Existing named target assignments are preserved. Every input pair is counted at most once in the sensitive fragment summary.

The supported input is demultiplexed paired-end Illumina FASTQ plus the actual forward/reverse primers, leading spacer length and recorded sample/control role. Other assays and sequencing platforms require separate validation.

## Additional rescue rules

The implementation is in [rescue_policy.py](../workflow/scripts/rescue_policy.py), orchestrated by [sensitive_rescue.py](../workflow/scripts/sensitive_rescue.py). The extra rescue pass is distinct from baseline trimming and ASV processing.

| Rule | Requirements |
|---|---|
| Primer evidence | Full expected primer at the configured spacer position, up to two substitutions, no indels; per mate, not necessarily both mates. Opposite-primer trimming when detected. |
| Informative sequence | At least 100 retained bases; cumulative expected errors limited to 5 for R1 and 2 for R2, stopping at an ambiguous base. Both mates bounded below 30 bp are not queried. |
| Partial-reference candidate | Annotated partial 5-prime reference, expected orientation, at least 98% identity, 120 aligned bases, 95% reference coverage and 60% query coverage; competing evidence checked. |
| Joint divergent candidate | Compatible opposite-orientation mate alignments to the same full-region reference; each at least 85% identity, 150 aligned bases and 90% query coverage; at least 250 distinct reference bases covered. |
| Competition | BLAST E-value at most 1e-10; near-best joint evidence within 95% of the best combined score must agree; conflicting comparable hits and credible conflicting mate/segment evidence can veto recovery. |

The frozen 205-reference panel is checked by SHA-256. Exact subsets are supported for reference-holdout testing; arbitrary new reference panels have not passed this rescue validation. Published study-derived accessions MK131764–MK132190 are excluded. A reference-supported candidate is not a confirmed infection.

## Evaluation

Eight real Kafue libraries (study SRP159480) yielded 39,295 original read pairs, 9,468 baseline target-labelled fragments, 1,778 partial-reference additions and 10,195 joint-mate additions (21,441 total). The native full workflow completed 15/15 steps and generated its graphical report. All eight expected per-library counts are in [tests/kafue_expected.tsv](../tests/kafue_expected.tsv).

The held-out in-silico challenge comprised 144 non-target cases derived from eight distinct ITS-containing sequences, two technical artifact cases and three real regression candidates. All passed; this is not a clinical diagnostic specificity estimate. The eight Kafue samples were used during method refinement, not as a fully blind independent accuracy cohort. The published ASVs served as historical comparison evidence, not production references.

A ten-fragment candidate-review threshold is a reporting policy, not an experimental detection limit. Single-fragment evidence is preserved for review. Non-detection is not proof of absence. PCR efficiency, ITS copy number, sequencing, taxonomic reference coverage, contamination and control quality constrain interpretation. Report variant and fragment counts separately.

## Reproducibility and history

- [Fixed release source (commit 2aaaab5)](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/tree/2aaaab5f67fa325bdd842917b34837993f3c1b94)
- [Historical scientific design and earlier validation](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/blob/2aaaab5f67fa325bdd842917b34837993f3c1b94/docs/SCIENCE.md)
- [Earlier length handling and LULU design](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/blob/2aaaab5f67fa325bdd842917b34837993f3c1b94/docs/ADAPTIVE_LENGTH_AND_CURATION.md)
- [Development primer and rescue investigations](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/blob/2aaaab5f67fa325bdd842917b34837993f3c1b94/docs/REFINED_V3_VALIDATION.md)
- [Historical validation tables](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/tree/2aaaab5f67fa325bdd842917b34837993f3c1b94/docs/validation)
- [Original study launcher](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/blob/2aaaab5f67fa325bdd842917b34837993f3c1b94/Reproduce_study.sh), [RC6 upgrade utility](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/blob/2aaaab5f67fa325bdd842917b34837993f3c1b94/Upgrade.sh) and [legacy AMPtk script](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/blob/2aaaab5f67fa325bdd842917b34837993f3c1b94/docs/legacy_AMPTk_Run.sh): archived, not recommended for new analyses.
- [Original v3.0.0 implementation](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/tree/archive/v3.0.0-original)

For new work use the current release's Run.sh. For old RC6 or RC7 projects, use the corresponding historical source and preserve their completed outputs.

## References

- Gaithuma AK et al. (2019). [Original ITS1 method](https://doi.org/10.1371/journal.pntd.0006842). PLOS Neglected Tropical Diseases.
- Chen S et al. (2018). [fastp](https://doi.org/10.1093/bioinformatics/bty560).
- Martin M. (2011). [Cutadapt](https://doi.org/10.14806/ej.17.1.200).
- Rognes T et al. (2016). [VSEARCH](https://doi.org/10.7717/peerj.2584).
- Camacho C et al. (2009). [BLAST+](https://doi.org/10.1186/1471-2105-10-421).
- Frøslev TG et al. (2017). [LULU](https://doi.org/10.1038/s41467-017-01312-x).
- Mölder F et al. (2021). [Snakemake](https://doi.org/10.12688/f1000research.29032.2).
