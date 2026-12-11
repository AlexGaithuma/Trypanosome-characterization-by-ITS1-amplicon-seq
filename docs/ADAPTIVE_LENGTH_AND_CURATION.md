> **Historical document:** This proposal describes the v2.0.0 development stage. Consult the current README and SCIENCE.md for the v3.0.0 implementation.

# Adaptive ITS1 length handling and conservative variant curation

**Status: proposed next-method validation; not enabled in v2.0.0.** Current released analysis is unchanged. The per-sample computational length fingerprints on the README are observed fastp pilot QC, not new diagnostic data.

## Scientific objective

Maximize authentic, taxonomically informative fragments across highly variable ITS1 lengths and mixed infections, while avoiding artificial sequences, false species calls and loss of rare genuine taxa. Optimize against known truth and held-out laboratory controls, not maximum read count or maximum number of positive samples.

The original [Gaithuma et al. 2019](https://doi.org/10.1371/journal.pntd.0006842) protocol retained forward reads when merge failed, compared gels to sequencing calls, used DADA2 in AMPtk and performed LULU curation. The length-aware branch in v2 retains that important forward-read principle. Length and taxonomy are separate evidence layers.

## A. Sample-specific size bands: QC, never a universal size cutoff

1. Extract the entire available fastp raw overlap-inferred histogram and its unknown bin for each library; show estimated counts and the denominator. In fastp 1.0.1 this is thread-0 sampling and the unknown bin includes estimates at least 512 bp. Do not scale these counts to the entire library or treat every unknown as a long molecule.
2. Display a fixed-scale cross-sample fingerprint, individual histogram, short-product fraction, merge success and the separate distribution of primer-free, fully merged lengths. For physical gels or capillary electrophoresis associate actual sample/library IDs and ladder-calibrated band lengths. Raw overlap size (with primers/spacers), primer-free length and physical gel migration are distinct quantities.
3. Label candidate bands as QC observations: broad distributions, very short products, multiple peaks, shifts relative to positive controls, and absent/unmeasurable bands. Multiple biological taxa can share a band; one taxon can have multiple ITS alleles. Mixed or low-abundance peaks must not be excluded merely for departing from the dominant band.
4. Establish plausible assay-specific lengths using verified primer-bounded references and independent positive controls. Use this for annotated size ranges and review flags; an automated exclusion range must first demonstrate that true lineages are not lost. Reference records without both flanks cannot establish full expected size.

The pilot illustrates why: five Zimbabwe samples show a 56-bp raw peak, but SRR7780713 has all 1,431 evaluated inserts unknown and nonetheless retains 2,245 T. congolense candidate fragments via R1. Do not use the histogram to discard this sample.

## B. Per-fragment adaptive processing: observe, don't manufacture

| Situation | Defensible treatment | Do not |
|---|---|---|
| Both mates overlap convincingly | Use actual overlap and base qualities; verify both flanking primers; retain exact primer-free merged length. | Pad to a nominal taxon length or force uncertain overlap. |
| Short template/read-through | Identify and remove opposite primer/adapters per mate; retain sufficiently informative sequence; confirm that exceptionally short reference targets are not excluded. | Apply uniform truncation or automatically identify a short peak as one species. |
| Long or poor-quality non-overlap | Preserve pairing. Evaluate primer-supported R1 and R2 separately against orientation-aware references. Use concordant evidence to strengthen a candidate; conflicting taxa remain unresolved. Report observed retained lengths and unknown full insert size. | Claim exact molecule length from R1 + R2, bridge an unsequenced gap with invented bases, or count two mates as two fragments. |
| A single surviving mate | Preserve qualified information as partial evidence, record the mate direction and reduced evidential strength. Validate a future R2-only rescue path separately. | Call a full ITS1 haplotype. |
| Failed primer match, poor expected-error score or inconsistent sequence | Keep counts and reason for loss/unresolved evidence in QC; inspect quality and controls. | Loosen standards just to maximize retention or force a positive call. |

The merge threshold in v2 already depends on individual overlap evidence, but the expected-error and minimum length settings are fixed. A candidate extension should benchmark read-specific quality trimming (fastp or Cutadapt) alongside current behavior and DADA2 error modeling, preserving raw observations. An expected-error rule can account for variable observed length through a validated per-base error rate plus a maximum absolute error constraint; do not choose arbitrary new cutoffs on the same study data used to report gains. If there is no confident overlap or unique sufficiently informative reference-supported pair, full insert length remains unknown.

**Pair-aware candidate evidence:** compare the two mates independently and constrain compatible hits by orientation/order and the corresponding primer targets on a reference; use their intersection only when each mate independently meets calibrated coverage/identity requirements. Retain ambiguity when multiple taxa remain, and keep conflicting/no-hit pairs visible. A reference's length may suggest a plausible interval conditional on that reference, not establish the sample molecule's physical length. Full-length and partial variant matrices stay separate.

## C. LULU: post-denoising sensitivity analysis, not unconditional merging

LULU was developed to identify artefactual OTUs from their similarity and repeated co-occurrence with more abundant sequences ([Frøslev et al. 2017](https://doi.org/10.1038/s41467-017-01312-x)). It can reduce artefactual diversity in an appropriate community dataset. A critical difference here is that authentic trypanosome taxa and intragenomic rDNA alleles may repeatedly occur alongside a dominant taxon, particularly in mixed infections. Co-occurrence is therefore evidence of possible artefact, not proof.

- Continue denoising and de novo chimera screening first; preserve their uncurated variant FASTA, sample × variant table and exact branch IDs.
- Compare the native LULU implementation on the **same homologous region and evidence branch**, with sample-by-variant counts across independent libraries and all-vs-all alignment evidence with both query and target coverage. Do not compare partial R1 sequences with full ITS1 as though equivalent.
- For a pilot, run published LULU settings as a sensitivity comparator, not the primary result. Explicitly record similarity, co-occurrence and abundance ratio choices. The [LULU documentation](https://github.com/tobiasgf/lulu) describes default 84% similarity, 95% daughter co-occurrence and a minimum parent/daughter abundance ratio of 1 with the minimum-across-samples rule; these broad defaults are **not** evidence of appropriateness for ITS1 parasite discrimination.
- Prefer a conservative **audit** of candidate parent–daughter relationships. A merge cannot proceed across different confidently supported taxa, incompatible full lengths/primer coordinates, conflicting mate evidence, independent positive control observations, or replicated support of a genuine low-frequency variant. Ambiguous or novel sequences remain unresolved rather than merged to improve neatness.
- Require independent evidence of error (e.g. known truth in a mock, calibrated denoising or error pattern) before accepting a merge. Maintain raw and curated matrices, a mapping of proposed child-to-parent actions with rationale, before/after counts, and unresolved conflicts. Test for cascading merges that cross protected evidence groups. Preserve total accepted fragment support per sample, and compare candidate taxonomic detections rather than only ASV reduction.
- If insufficient independent samples or controls exist, co-occurrence is uninformative: retain the uncurated table and report that LULU was not used for primary inference. Where appropriate, compare error-model-based DADA2 with the present UNOISE3/UCHIME3 path on physical mocks. Different inference units must be reported accurately.

No validated LULU parameter set for this particular assay is established by the current pilot. The original paper used LULU, but its inclusion does not prove that every possible parent–daughter merge is correct. Avoid automatic deletion or merging.

## D. Acceptance criteria before implementation is promoted

Evaluate a compact, representative blinded dataset with independent single-species positives, true negatives, closely related mixed targets with unequal concentrations, short/long amplicons, replicates and independently confirmed field samples; use disjoint truth materials for tuning and validation. Include genuine rare co-infections, same-size different taxa, long non-overlap, poor reads, primer dimers, off-target amplification, index cross-talk, chimeras and real intragenomic variants.

Compare three evidence layers on identical inputs: current v2 baseline; proposed adaptive pair-aware processing; then optional conservative LULU audit (including untouched baseline results). Assess recovery by observed/known length class, true target and rare co-infection recall, false or ambiguous calls, negative-control signals, sequence correctness, replicate reproducibility and conservation of fragment counts. Report denominators, paired changes and uncertainty; do not declare improved detection from read recovery without ground truth. Promote only if independent true-target recovery improves without new false calls, confirmed rare targets are preserved and fragment accounting remains correct. If results are inconclusive, keep v2 primary. A single compact benchmark is preferable to a large unlabelled sequencing run.

## Evidence and references

- Gaithuma AK et al. 2019. *PLoS Neglected Tropical Diseases* 13:e0006842. https://doi.org/10.1371/journal.pntd.0006842 — trypanosome ITS1, forward-read rescue, gel/sequence comparison and LULU.
- Chen S et al. 2018. *Bioinformatics* 34:i884–i890. https://doi.org/10.1093/bioinformatics/bty560 — fastp; also [v1.0.1 source](https://github.com/OpenGene/fastp/tree/v1.0.1/src) for histogram details.
- Frøslev TG et al. 2017. *Nature Communications* 8:1188. https://doi.org/10.1038/s41467-017-01312-x — LULU method; [implementation and parameters](https://github.com/tobiasgf/lulu).
- Callahan BJ et al. 2016. *Nature Methods* 13:581–583. https://doi.org/10.1038/nmeth.3869 — model-based denoising.
- Palmer JM et al. 2018. *PeerJ* 6:e4925. https://doi.org/10.7717/peerj.4925 — amplicon processing and synthetic controls; length and abundance bias.
- "Untrimmed ITS2 metabarcode sequences cause artificially reduced abundances of specific fungal taxa." *Applied and Environmental Microbiology* (2025). https://doi.org/10.1128/aem.01537-24 — evidence for variable-length, read-quality-aware trimming in fungal ITS2; extrapolation to trypanosomes requires testing.
- [Dadaist2 variable-length workflow](https://pmc.ncbi.nlm.nih.gov/articles/PMC8157834/) — another published paired-end strategy; its N-joined representation is not a full observed molecule and is not adopted here.
