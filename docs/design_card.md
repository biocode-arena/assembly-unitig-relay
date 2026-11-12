# Design card: unitig-relay (assembly)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| metamdbg | 0.419 | 0.667 |
| metaflye | 0.283 | 0.417 |
| metaspades | 0.575 | 0.750 |
| myloasm | 0.336 | 0.667 |
| megahit | 0.895 | 0.917 |

megahit explains the largest share of this tool's components alone (0.917).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.225.

The reference tools score 0.125 to 0.533 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: metamdbg 0.528, metaflye 0.429, metaspades 0.533, myloasm 0.398, megahit 0.125. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| read_error_handling | After the current stage's retained k-mer count table has been built, reads are rewritten by uniquely supported, look-ahead k-mer-spectrum substitutions without recounting that table. | No method fits literally: kmer_spectrum_correction requires correction before any graph is built, whereas the extraction places it after graph.make and repeats it across graph stages. assembly_guided_read_correction instead describes correction against graph paths or confident contigs, which the supplied evidence does not establish for this count-table substitution procedure. The spectrum family fits, but no method matches its stated timing and mechanism together. |
| read_error_handling | Intermediate synthetic reads receive zero-quality positions at selected original high-depth graph junctions so that larger-k windows spanning those positions are initially excluded from the next graph. | No family/method fits this graph-informed masking of synthetic carry reads: it neither substitutes a graph path into reads nor filters k-mers by their own abundance, and the avoidance methods cover only homopolymers and chimeric reads. This is an internal construction safeguard, not ordinary input-quality trimming. |
| repeat_and_path_resolution | A final isolated 1-in/1-out graph cycle is recognized on return to its start and its spelled sequence is shortened by k bases. | No method fits the full literal definition: circular_contig_detection requires a closing path supported by reads or read overlaps and output as a circular contig. The extraction establishes graph-cycle closure and trimming, but edges are inferred from retained k-mer extensions without observed read transitions, and it does not establish read-supported closure or explicit circular-contig output. |

Slots in which the mapping found no component: sequence_overlap_detection, coverage_model, strain_and_variant_handling, consensus_and_polishing, scaffolding.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 174 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 cc7de9fb3df4.
- Reference library: assembly_sota_v1 (metamdbg, metaflye, metaspades, myloasm, megahit).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
