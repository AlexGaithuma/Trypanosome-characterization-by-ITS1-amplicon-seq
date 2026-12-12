# Accession-versioned starter ITS1 panel

**This is a limited reference panel, not a complete or fully expert-curated taxonomic database.** It contains original GenBank accession sequences from the 2019 primer design and legacy reference list, plus additional NCBI ITS1 records retrieved in December 2026 (selected by organism, ITS1-related title and sequence length; records attributed to Gaithuma excluded from the supplementary species-specific query). The original paper's MK131764–MK132190 ASVs are deliberately not included, avoiding circular evaluation on the publication's reads.

- `source_records.fasta`: original downloaded records with GenBank accession versions and source descriptions.
- `its1.fasta`: derived starter panel.
- `taxonomy.tsv`: accession, conservative reporting taxon, original header, coordinate interval, orientation and region class.
- `build_panel.py`: deterministic extraction of primer-flanked regions where present. Records lacking complete flanks are preserved and flagged; these are not treated as full length amplicon size standards.

The builder documents how the panel was derived from saved records. To inspect a reconstruction without overwriting the frozen released files, use a new output directory:

```bash
mkdir -p reference_reconstruction
python references/build_panel.py references/source_records.fasta --out reference_reconstruction
```

A reconstructed library is not authorized for production unless both files match the released checksums. Use the supplied files for routine runs; byte-for-byte reconstruction was not re-tested during this documentation review. Each accession can be inspected at NCBI Nucleotide by searching the accession version. Taxonomy is based on submitter metadata, not independently confirmed by phylogenetics. *T. brucei*, *T. evansi* and *T. equiperdum* intentionally share a Trypanozoon reporting group. Historical U22318.1 (Tsavo-type) is kept as a separate unresolved complex rather than relabelled as a definitive subspecies.

Panel broadening included *T. vivax*, *T. godfreyi*, *T. congolense*, *T. simiae*, *T. brucei*, *T. theileri*, *T. equiperdum*, *T. rangeli*, *T. cruzi*, *Bodo caudatus* and *Leishmania donovani*. The NCBI search for *T. suis* returned no targeted ITS1 sequences under the applied criteria, so its coverage was not demonstrated.

The released sensitive-rescue engine verifies the frozen 205-record FASTA and taxonomy table. Do not replace these files for routine production runs. Exact subsets are permitted for controlled reference-holdout tests. New regions or reference panels require separate biological validation and explicit software development before integration. Include independently authenticated species, within-species variants, sympatric non-targets and any known assay cross-amplification products. Do not relabel a sequence solely on one top hit or on insert length. If the reference includes other genera, their identities are retained as non-target results. Re-evaluate the classifier with held-out lineages and laboratory controls.

RC7 includes three independent T. vivax accessions (KM391825.1, KM391821.1,
MW689621.1) selected based on full-query matches to previously divergent
Hurungwe variants. The 202 earlier reference sequences remain byte-identical.
The two Ethiopian isolates are from a study of rDNA heterogeneity (Fikru et
al., 2016, doi:10.1016/j.vetpar.2016.02.013). The panel excludes the original
publication's MK131764–MK132190 accessions. This extension was selected using
the study data, so the improved assignment tiers are not an independent
held-out accuracy estimate. See the [historical RC6 reference extension summary](https://github.com/AlexGaithuma/Trypanosome-characterization-by-ITS1-amplicon-seq/blob/2aaaab5f67fa325bdd842917b34837993f3c1b94/docs/validation/rc6_reference_extension_summary.tsv).

## Released panel inventory

Counts were obtained directly from the released taxonomy TSV and checked against the 205 unique FASTA accessions.

| Reporting taxon | Records |
|---|---:|
| Trypanozoon | 54 |
| Trypanosoma congolense | 50 |
| Trypanosoma vivax | 47 |
| Trypanosoma simiae | 24 |
| Trypanosoma godfreyi | 6 |
| Leishmania donovani | 5 |
| Trypanosoma cruzi | 5 |
| Trypanosoma rangeli | 5 |
| Trypanosoma theileri | 5 |
| Bodo caudatus | 1 |
| Trypanosoma grosi | 1 |
| Trypanosoma otospermophili | 1 |
| Trypanosoma Tsavo complex | 1 |
| **Total** | **205** |

| Reference region class | Records |
|---|---:|
| `untrimmed_reference` | 70 |
| `partial_5prime` | 60 |
| `alternate_forward_flank` | 39 |
| `AITS_flanks` | 36 |

The 199 target-labelled records and six non-target records are sequences, not 205 independent isolates or 205 species. Region labels describe extraction rules rather than verified complete ITS1 coverage. The partial-reference and joint-divergent rescue rules explicitly use these region classes; the full panel is used for competing BLAST evidence.
