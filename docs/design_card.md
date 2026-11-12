# Design card: orchid-orf (genecalling)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pyrodigal-gv | 0.000 | 0.000 |
| metagenemark2 | 0.451 | 0.600 |
| pyrodigal-meta | 0.522 | 0.700 |
| pyrodigal | 0.490 | 0.800 |
| fraggenescan | 0.267 | 0.400 |
| prodigal | 0.444 | 0.700 |
| phanotate | 0.308 | 0.400 |
| glimmer3 | 0.408 | 0.400 |
| balrog | 0.279 | 0.400 |

pyrodigal explains the largest share of this tool's components alone (0.800).

## Outside the library

RUS is 0.200: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 6 unmapped items as explained gives RUS 0.167; counting them as unexplained gives 0.569.

The reference tools score 0.000 to 0.500 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pyrodigal-gv 0.000, metagenemark2 0.056, pyrodigal-meta 0.000, pyrodigal 0.000, fraggenescan 0.000, prodigal 0.000, phanotate 0.333, glimmer3 0.250, balrog 0.500. Each reference is scored against the other 8 references and this tool against all 9, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.200, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| gene_selection | `gene_selection/local_selection/greedy_overlap_resolution/length_score_rules` | published_in_field | Glimmer2 resolves overlaps with rules on ORF lengths, scores and the IMM score of the overlap (as quoted in the Glimmer3 paper), and Orphelia selects genes greedily with a maximal overlap of 60 bp. | orchid.cpp:218-218; orchid.cpp:227-227; orchid.cpp:232-232; orchid.cpp:233-233; orchid.cpp:235-235; orchid.cpp:243-243; orchid.cpp:245-245; orchid.cpp:249-249; orchid.cpp:254-254; orchid.cpp:256-256; orchid.cpp:258-258; orchid.cpp:263-263; orchid.cpp:265-265 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| model_training | A single pass trains the input codon table from long ORFs selected in descending length order while allowing summed overlap up to one fifth of each candidate's length. | No method fits literally: long_orf_training_set requires non-overlapping ORFs, whereas these seeds explicitly permit overlap. Its length_only variant cannot relax the parent method's requirement, and unlisted cannot repair a method-level mismatch. No bootstrap score, heuristic initial prediction, homology selection or iterative re-estimation is established. |
| model_training | When an automatic input-composition condition holds, the caller trains separate codon tables for six contig-GC bins and retains the global model where a bin has too few coding observations. | No method fits the training operation literally: cluster_then_retrain specifies fragments grouped by likely source organism, but the extraction establishes only GC intervals, not organism assignments. The bins are trained at runtime rather than supplied as pretrained parameters. GC-based model choice is mapped separately because it is a different role. |
| model_training | The caller uses compiled per-codon prior values and fixed start-scoring coefficients whose fitting source is not established by the extraction. | No family/method fits the established provenance: the pretrained family requires offline fitting on reference genomes, and single_universal_model additionally specifies many genomes. Fixed constants and comments with unverified fitting claims do not establish those requirements; neither a fitted GC function nor a model library is shown. |
| translation_initiation | Start refinement scores the best upstream six-base window by positional matches to AGGAGG plus an initial-GG bonus across a permitted spacer range, using fixed coefficients. | The upstream-motif family fits, but no method does: motif_bins_with_spacer requires motif/spacer classes with log-likelihood weights learned from the input; this is a fixed match-count heuristic. No learned PWM and spacer distribution, competing learned signal classes, or wide-window composition matrix is established. A matching motif name alone does not justify shine_dalgarno_bins. |
| translation_initiation | Start refinement penalizes downstream displacement from the original start, favoring retention of a longer gene among alternative starts. | No translation_initiation family/method fits a fixed start-displacement penalty. Its role is choosing a start, so the coding_model length-prior node would put the mechanism in the wrong slot; no trained or unsupervised learned start classifier is established. |
| genetic_code_and_errors | The caller chooses one input-wide stop mask by comparing greedily accumulated ORF coverage under three masks, requiring an improvement margin over the standard mask and overriding the result for many short contigs. | The translation-table-choice family fits, but no method fits literally: score_selected_table specifies running models for several tables and selecting the best model score, whereas this decision uses ORF-coverage support before codon-model training, with a margin and override. The stop mask is inferred rather than declared and is shared across the input rather than detected block by block. |

Slots in which the mapping found no component: genetic_code_and_errors, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 175 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 2992184645c8.
- Reference library: genecalling_sota_v1 (pyrodigal-gv, metagenemark2, pyrodigal-meta, pyrodigal, fraggenescan, prodigal, phanotate, glimmer3, balrog).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
