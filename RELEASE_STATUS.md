# v3.0.0 release acceptance

**Status: PASSED — computational acceptance for research use**

Acceptance date: 2026-12-11

Validated implementation: ITS1_v3.0.0-rc7.zip

Original RC7 archive SHA-256:ec8d4ad4a1715e859a2197ab96760f3e660e87aa0a383bceabbfde6015723133

## Final native HPC acceptance results

| Criterion | Result |
|---|---|
| Fresh-install native execution | Passed |
| Held-out target fragments | 150/150 |
| Equal-abundance target fragments | 400/400 |
| Primer-dimer rejection | 20/20 |
| Simulated negative control | Zero target assignments |
| Minority-taxon trace evidence | 5/5 |
| Python tests | 22/22 |
| Snakemake steps | 8/8 |
| Native benchmark runtime | Approximately 7 seconds |

The stable release preserves the accepted analytical implementation.
Release preparation changes documentation and packaging only.

## Scientific limitations

The computational benchmarks do not establish diagnostic
sensitivity, specificity, field detection limits or unbiased
quantitative parasite abundance.

## Historical release-candidate documentation

The following section preserves the original development-stage
status and provenance. Its candidate-status statements are
historical and are superseded by the acceptance results above.

---

# v3.0.0-rc7 — research-use release candidate

RC6 completed on 215 sequencing units (130 Hurungwe, 85 Kafue), exactly
reproducing the adaptive R2 quality benchmark. Rufunsa and 58 Hurungwe sample
records remain unavailable. RC7 adds three independently sourced T. vivax
references, retaining the original 202 sequences unchanged.

The expanded panel was tested on existing representatives from both cohorts.
51 Hurungwe variant–sample records (1,806 assigned fragments) became stronger
T. vivax candidates; two records (23 fragments) became divergent. Eleven
previously unresolved records (417 fragments) became divergent T. vivax
candidates, not confirmed species detections. No previously named taxon
changed to a different named taxon in this comparison.

The recurring 118 bp ZW69/ZW77 variant had only 68% query coverage to independent
T. congolense references and remains unresolved. The 182 bp ZW69 variant had
97.25% identity over 100% of its query to a G. pallidipes chromosome Y record
(OZ575132.1); this supports likely host amplification, but is not made a
general host decoy without validated reference boundaries.

Existing RC6: use Upgrade.sh. It searches only the three added records against
the saved query set, combines these hits with the original alignments, then
recalculates fragment classifications, adaptive R2 evidence, ASV annotations
and LULU. New-reference search uses the expanded panel length for E-value
calculation; old BLAST hits are retained, so this is an incremental replay,
not a claim of byte-for-byte equivalence to a fresh full-panel BLAST.
The new ASV panel was tested using full-panel native BLAST. Fresh analysis:
use Run.sh. Do not run Run.sh in a migrated directory or delete RC5/RC6 as
they contain linked provenance. Native HPC execution of integrated RC7 is
pending. No clinical accuracy, limit of detection, or independent laboratory
validation is established; scientific review precedes publication.
