# Refined v3.0 — development validation gate

Status: pilot only, not a release. Published v3.0.0 and its assets are unchanged.

Objective: recover credible ITS1 evidence in low-abundance and mixed-marker libraries independently of the ASV curation pathway, preserving specificity and existing graphical reports. No confirmed-infection claim without adequate controls.

## Real-read audit, 2026-12-11

The bundled archive was extracted locally and all 130 paired libraries were scanned without rerunning the analytical pipeline. Sample outcomes were joined to the completed example's sample_detection.tsv. The audit uses the actual primer sequences from the sample sheet and exact 515F/806R motifs (original/updated variants) in the first 36 bases. The counts describe marker signatures, not organism identities.

| Metric | All libraries | No target-labelled fragments |
|---|---:|---:|
| Libraries | 130 | 37 |
| Raw pairs | 106479 | 5112 |
| Both expected ITS1 primers | 80610 | 38 |
| Both 16S V4 primer motifs | 2594 | 1054 |
| Neither complete primer pair | 23275 | 4020 |
| ITS1 paired motifs, bounded insert <100 bp | 68485 | 36 |
| ITS1 paired motifs, bounded insert >=100 bp | 3118 | 1 |
| ITS1 paired motifs, neither mate bounded | 9007 | 1 |

All 36 short bounded products in the zero-target libraries had inserts of 6–11 bases on manual inspection. The 172-base bounded insert in ZW14 had only short local matches in the existing 205-reference panel (best alignment 27 identities, 3 mismatches, 2 gap bases); it is not a credible species call. The remaining non-short primer-associated fragments inspected in ZW15 had short primer-trimmed sequences (21–31 bases) and insufficient evidence for a specific ITS1 assignment. This does not establish that other reads lack ITS1, nor does it prove the absence of infection.

Reproduce on the existing results and extracted reads (from the repository root):

```bash
python workflow/scripts/primer_audit.py example_results/results/samples.tsv marker_audit.tsv
```

For relocated FASTQs, append `--reads-dir /path/to/reads`. The script refuses to overwrite a prior audit and checks paired read IDs and fragment accounting. Tested script blob f5eee27112c37b9dee02533fd4cba8e878d529fc. Output SHA256 for the bundled run: 29928470d15c30028efc5128e1cb5f6eac9722b04ae0016e6748b5d60be2b2ad.

## Next acceptance gate

Use published, sample-linked positive controls, mixed controls, replicate and faint-band observations from Gaithuma et al. (2019), DOI 10.1371/journal.pntd.0006842. Gel excision was performed on pooled indexed libraries; do not treat every library as a confirmed positive. The original study used a broad nt search and retained forward reads when pairs could not merge. Compare baseline calls with independent sequence evidence on a small real panel, including non-target reads and negative controls. Do not broaden production thresholds, force species calls, or scale a method that has not shown credible biological improvement. Do not reuse the study-derived ASVs as independent held-out reference truth. Direct non-gel sequencing remains a separate application requiring experimental validation.

16S primer reference: Walters et al. (2016), DOI 10.1128/mSystems.00009-15. Marker signatures alone cannot establish the origin of these reads.

## Mandatory ITS1 primer gate (user-confirmed scope)

This is a targeted ITS1 amplicon pipeline, not a general metagenomics classifier. Only a mate carrying the configured ITS1 primer at its expected end and spacer position may contribute sequence evidence. Do not require both mates to have detectable primers: a single primer-bearing, taxonomically informative mate may support detection. Merged products must retain appropriate ITS1 primer boundaries. No-primer reads are excluded from taxonomic searching and retained only in QC accounting. The 16S motif scan above was a one-time investigation of the bundled data, not a new production requirement. Primer-containing dimers and other nonspecific products must still be rejected by sequence evidence. Preserve existing controls and calibration; any change to primer mismatch tolerance or minimum informative sequence length requires real-data validation.

Direct execution of the existing diagnostic.trim function on the 130 bundled libraries (configured spacer and primer, exact front matching, existing length and quality policy) produced the following mutually exclusive primer categories:

| Prior detection outcome | Pairs | Both mates primer-positive | One mate primer-positive | Neither mate primer-positive | At least one alignable mate under existing diagnostic policy |
|---|---:|---:|---:|---:|---:|
| Target-labelled (93 libraries) | 101367 | 79791 | 11732 | 9844 | 12306 |
| No target-labelled fragments (37 libraries) | 5112 | 38 | 5 | 5069 | 1 |

Every nonempty trimmed query was checked to originate from a mate with the expected front primer. Of the 43 primer-bearing pairs in the no-target group, 38 triggered the existing short-product rule. The remaining five include one pair with at least one alignable mate. These counts establish operation of the existing exact-primer gate, not the validity of all downstream taxonomic assignments or the optimality of the existing 100-bp and expected-error requirements. No analysis threshold or stable release was changed. The next pilot should examine the primer-bearing reads rejected by the current diagnostic length and quality policy, and evaluate biologically informative recovery without forcing a positive result.

## Primer mismatch pilot (2026-12-11)

AMPtk, the software used in the original 2019 publication, documents a default primer mismatch allowance of two. Cutadapt documents a 10% default adapter error rate. The characterization path currently invokes Cutadapt with `-e 0.1 --no-indels`; the raw diagnostic path instead requires an exact front primer. These policies should be reconciled. Exact-only exclusion is not the intended production standard.

A lightweight comparison on the 130 existing bundled libraries used the configured spacer, full-length front primer, 0–3 substitutions (no indels), and unchanged diagnostic quality/length and exact trailing-primer checks. No full analytical rerun was performed.

| Allowed front substitutions | Primer-bearing pairs, prior target-labelled group (101367 total) | Primer-bearing pairs, prior zero-target group (5112 total) | Pairs passing current short-product/quality/length policy, target-labelled group | Pairs passing current policy, zero-target group |
|---|---:|---:|---:|---:|
| 0 | 91523 | 43 | 12306 | 1 |
| 1 | 91979 | 44 | 12286 | 2 |
| 2 | 92011 | 44 | 12288 | 2 |
| 3 | 92026 | 44 | 12288 | 2 |

The additional eligible pair in the zero-target group is in ZW137_S267_L001, with one forward-primer substitution. After the existing quality/length policy, its 182-base query had a best local alignment of only 18 exact bases across the bundled reference panel (Biopython PairwiseAligner, local, match 2, mismatch -3, gap open -5, extend -2, expected orientation). The 18 bases match a truncated reverse-complement primer motif. This is not evidence of a missed trypanosome detection. Additional primer matches can also activate the existing short-product veto, explaining why usable-pair counts do not increase monotonically.

Candidate production policy: mandatory full-length anchored ITS1 primer evidence with up to two substitutions per typical assay primer, independent mate recovery, and consistent front and trailing primer handling. Evaluate correct sample-specific primer sequences, known variants and spacer structure; do not infer an assay from short motifs. Validate a shared policy on real target and negative controls before changing production. No diagnostic sensitivity improvement has yet been established. The pilot tested substitutions at the configured offset, not indels or displaced primers. PCR oligos themselves become incorporated into amplicons; genomic primer-binding variation is primarily a PCR amplification issue, not a direct justification for arbitrary sequence mismatch tolerance.

Sources: AMPtk commands (https://amptk.readthedocs.io/en/stable/commands.html); Cutadapt guide (https://cutadapt.readthedocs.io/en/stable/guide.html); Gaithuma et al. 2019 (https://doi.org/10.1371/journal.pntd.0006842).
