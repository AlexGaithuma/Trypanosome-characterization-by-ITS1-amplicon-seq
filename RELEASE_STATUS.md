# v3.0.0 — refined research workflow acceptance

Date: 2026-12-11. Computational acceptance on eight real Kafue libraries.

| Measure | Observed result |
|---|---:|
| Real paired-end libraries | 8 |
| Input read pairs | 39,295 |
| Baseline target-labelled fragments | 9,468 |
| Partial-reference candidates added | 1,778 |
| Joint-mate divergent candidates added | 10,195 |
| Total target-labelled fragments | 21,441 |
| Previous target assignments | Preserved |
| Complete native workflow | 15/15 steps |
| Reported elapsed runtime | 7 min 26.9 s |
| Graphical HTML report | Generated |
| Held-out simulated non-target challenges | 144/144, zero false rescues |
| Simulated artifact controls | 2/2 |
| Real regression candidate controls | 3/3 |

The non-target challenges derive from eight distinct ITS-containing biological sequences, not 144 independent biological controls. All 427 historical ASVs are excluded from production references; the 205-sequence reference panel is unchanged.

The full workflow passed via Run.sh --reads with the observed AITSF variant/AITSR profile. The example wrapper was separately tested for archive preparation and count comparison. The exact archive is included in the source tree; fresh-clone execution of the wrapper has not been independently observed. Release preparation changes documentation only.

Single-fragment trace evidence requires review, not a confirmed infection. These results demonstrate computational recovery on the tested data, not laboratory diagnostic sensitivity, specificity, contamination rates, experimental detection limits or unbiased parasite abundance. ASV and fragment-evidence counts remain separate.

The previous source is preserved at commit 10da675918e2e5d9741609fc7eadb9f9f0b8c310 and branch archive/v3.0.0-original.

## Historical acceptance records

Earlier release-candidate evidence and the original validation record remain available in the [fixed release document](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/blob/2aaaab5f67fa325bdd842917b34837993f3c1b94/RELEASE_STATUS.md). They are not presented as new validation results.

Published source: `2aaaab5f67fa325bdd842917b34837993f3c1b94`. The released package and tag are unchanged by subsequent repository documentation cleanup.
