# Design card: mosaictree (phylo)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| fasttree | 0.416 | 0.667 |
| raxml-ng-fast | 0.598 | 0.667 |
| veryfasttree | 0.416 | 0.667 |
| iqtree-fast | 0.810 | 1.000 |
| veryfasttree-cuda | 0.416 | 0.667 |

iqtree-fast explains the largest share of this tool's components alone (1.000).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 6 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.369.

The reference tools score 0.000 to 0.139 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: fasttree 0.000, raxml-ng-fast 0.083, veryfasttree 0.000, iqtree-fast 0.139, veryfasttree-cuda 0.000. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| distance_estimation | Starting-tree distances combine a frequency-dependent nonlinear mismatch correction, including a size-dependent blend of two corrections, with conditional sampled pairwise-likelihood grid refinement and averaging of the initial and refined lengths. | No family/method fits literally: pairwise_distance requires a distance computed from the two sequences alone, whereas even the initial correction uses alignment-wide state frequencies, and nucleotide refinement uses exchangeabilities estimated from other taxa. These are not subtree-profile or learned distances. The custom correction would otherwise call for pairwise_sequence_distance/unlisted, but unlisted cannot repair a family-definition mismatch. |
| likelihood_evaluation | The search objective is a likelihood restricted to a fixed deterministic stratified subset of columns, whose size can be reduced by alignment size and message-memory limits. | No family/method fits this approximation to the full-alignment objective: the approximate methods cover local branch optimization and sparse reference differences, not sampled-column scoring. This is an internal objective choice that can change the selected tree, not an exact memory-layout optimization or a separate alignment-trimming stage. Pruning on the retained columns is mapped separately. |
| topology_search | After the initial hill climb, the program performs one deterministic hash-filtered perturbation from cached low-gain NNI proposals, runs a recovery hill climb with temporary reversal blocking, and restores the prior tree if recovery makes the score worse. | No family/method fits the complete mechanism: iterated_perturbation_search requires repeated perturbation and hill climbing until a no-improvement iteration criterion, whereas this program calls one escape pass. Its hash-filtered cached moves also differ from freely drawn random NNI perturbations. It is not an independent multistart, a population search, or an additional improving local hill climb. |
| parameter_optimisation | Conditional pairwise-distance refinement uses adjacent-score binary search over a logarithmic length grid before blending the chosen length with the initial distance. | No family/method fits: this is univariate discrete grid optimization, but the available univariate methods are Newton-Raphson and Brent, neither of which describes adjacent-score binary search. This records the numerical solver role of the distance mechanism separately from its distance-estimation role. |
| parameter_optimisation | Gamma-shape fitting compares a finite set of shape values by sampled-tree likelihood with current branch lengths held fixed. | No family/method fits: enumerating a discrete shape grid is neither Newton-Raphson nor Brent, and it is not multivariate quasi-Newton optimization or expectation maximisation. This is the fitting algorithm for the mapped gamma rate model, not information-criterion model selection. |
| parameter_optimisation | Branch updates accompany topology rounds, gamma shape is fitted only at designated initial-search rounds if reached, and recovery rounds keep shape fixed while empirical frequencies and exchangeabilities remain fixed throughout tree search. | No family/method fits the schedule literally: alternating_rounds requires repeated branch/model-parameter block optimization until a score-gain threshold, while model fitting here occurs only at preset rounds and is disabled in recovery. The optimization order is in scope; the numerical round indices and stopping thresholds are not separate components. |

Slots in which the mapping found no component: distance_estimation, model_selection, branch_support.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 151 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 01774f69d309.
- Reference library: phylo_sota_v1 (fasttree, raxml-ng-fast, veryfasttree, iqtree-fast, veryfasttree-cuda).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
