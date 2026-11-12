# Tree builder

`build.sh` compiles the C++17/OpenMP implementation with g++; `run.sh` takes an aligned FASTA, a Newick output path, and a thread count. The program uses no GPU. All inference code is in `tree.cpp` and `likelihood.hpp`. `lg.dat` is the published LG amino-acid exchangeability matrix, not program code.

The starting tree is neighbor joining. Pairwise distances use observed differences, a correction for multiple substitutions and rate variation, and pairwise deletion of missing states. For up to 2,500 sequences, or when the alignment has at most 1,500 columns, they are blended with pairwise maximum-likelihood distances under the model below, using up to 8,192 sites, or 32,768 for sparse alignments. For more than 2,000 active clusters, neighbor joining examines a maintained list of nearby candidates for each cluster; the final 2,000 clusters use an exhaustive neighbor-joining criterion. Negative inferred starting lengths are floored.

The nucleotide likelihood uses a reversible four-state GTR model: equilibrium frequencies are measured from the alignment, and exchangeabilities are estimated from differences among nearby sequences with pseudocount regularization. The amino-acid likelihood uses the LG exchangeabilities and alignment frequencies (LG+F). Site rates follow a four-category discrete gamma distribution, using the mean rate in each equal-probability category. The shape is selected by tree likelihood from 0.125, 0.25, 0.5, 1, 2, 4 and 8. Gaps and unknown characters are missing observations; DNA and protein ambiguity codes are integrated over their possible states.

The search uses scaled, directional Felsenstein pruning and likelihood-based nearest-neighbor interchanges. For each internal edge it compares the current configuration and both alternative quartet configurations, optimizing the central branch under each; terminal and remaining internal branches are also optimized. Nonadjacent beneficial changes are applied in batches. Full sampled-site likelihood is evaluated throughout and the best tree and model are retained. A further search from selected near-neutral NNI perturbations is retained only if it improves likelihood. The likelihood uses all columns up to 16,384 sites for fewer than 3,000 taxa (subject to a 28 GiB partial-likelihood memory target, reduced when process memory limits are lower), and up to 800 for larger inputs subject to the same memory target; larger alignments are deterministically stratified across their length. The model, topology search and branch lengths therefore fit the sampled columns, rather than the full alignment when it exceeds these limits. Pairwise distances use a separate, potentially larger site sample. This is a heuristic maximum-likelihood search, not an exhaustive tree-space search.

LG model data: https://giphy.pasteur.fr/empirical-models-of-amino-acid-substitution/LG.dat ; model reference: Le and Gascuel (2008), https://doi.org/10.1093/molbev/msn067 . The model's reversible rate-matrix construction and gamma rate categories are described, for example, in https://academic.oup.com/mbe/article/29/10/2921/1027701 .

## Development commands

The following commands were run from the workspace. The synthetic test FASTAs and the small independent split-checking script were generated in the workspace, outside `treebuild/`; none of the development truth is used by the program.

```sh
./treebuild/build.sh
./treebuild/run.sh ../dev/mini/msa.fasta mini-optimized.nwk 8 > mini-optimized.log 2>&1
python check.py ../dev/mini/true.nwk mini-optimized.nwk
./treebuild/run.sh ../dev/mini/msa.fasta mini-final-build.nwk 8 > mini-final-build.log 2>&1
python check.py ../dev/mini/true.nwk mini-final-build.nwk
./treebuild/run.sh mini-gap25.fasta mini-gap25.nwk 8 > mini-gap25.log 2>&1
python check.py ../dev/mini/true.nwk mini-gap25.nwk
./treebuild/run.sh mini-gap50.fasta mini-gap50.nwk 8 > mini-gap50.log 2>&1
python check.py ../dev/mini/true.nwk mini-gap50.nwk
./treebuild/run.sh mini-gap80.fasta mini-gap80.nwk 8 > mini-gap80.log 2>&1
python check.py ../dev/mini/true.nwk mini-gap80.nwk
/usr/bin/time -v treebuild/run.sh test10000.fasta test10000-final.nwk 8 > test10000-final.log 2>&1
python check.py test10000-final.nwk test10000-final.nwk
/usr/bin/time -v treebuild/run.sh testprotein.fasta testprotein-final.nwk 8 > testprotein-final.log 2>&1
python check.py testprotein-final.nwk testprotein-final.nwk
/usr/bin/time -v treebuild/run.sh testprotein.fasta testprotein-simd.nwk 8 > testprotein-simd.log 2>&1
python check.py testprotein-final.nwk testprotein-simd.nwk
python make_sparse.py
/usr/bin/time -v treebuild/run.sh testlong.fasta testlong.nwk 8 > testlong.log 2>&1
python check.py testlong.nwk testlong.nwk
python make_protein10k.py
/usr/bin/time -v treebuild/run.sh testprotein10000.fasta testprotein10000.nwk 8 > testprotein10000.log 2>&1
python check.py testprotein10000.nwk testprotein10000.nwk
/usr/bin/time -v bash -c 'ulimit -m 3145728; exec treebuild/run.sh testlong.fasta lowmem.nwk 8' > lowmem.log 2>&1
python check.py lowmem.nwk lowmem.nwk
cp -a treebuild fresh-tool
./fresh-tool/run.sh ../dev/mini/msa.fasta fresh-mini.nwk 8 > fresh-mini.log 2>&1
python check.py ../dev/mini/true.nwk fresh-mini.nwk
./treebuild/run.sh edge.fasta edge.nwk 8
./treebuild/run.sh two.fasta two.nwk 8
./treebuild/run.sh three.fasta three.nwk 8
./treebuild/run.sh gapsprotein.fasta gapsprotein.nwk 8
```

The supplied 60-sequence development alignment yielded 54 of its 57 true nontrivial splits (normalized RF 3/57). Randomly replacing 25%, 50%, and 80% of the characters with gaps yielded 51, 36, and 8 shared splits, respectively; these tests demonstrate the effect of sparse observations in a short alignment. A 10,000-sequence synthetic DNA stress test produced 10,000 distinct leaves and 9,997 nontrivial splits; a prior build completed it in 77 seconds with approximately 2.6 GiB peak RSS. This timing is illustrative, not a benchmark prediction.

A 1,000-taxon, 41,000-column synthetic protein alignment with 80% independently simulated gaps finished in 8 minutes 42 seconds at approximately 19.6 GiB peak RSS; the output had 997 nontrivial splits. A 10,000-taxon, 800-column synthetic protein stress test finished in 3 minutes 8 seconds at approximately 10.9 GiB peak RSS; it retained 10,000 distinct labels and 9,997 nontrivial splits. The synthetic sequences include repeated or replicated patterns, so neither result is a prediction of accuracy or timing on the hidden alignments.

A simulated 3 GiB process limit reduced the long protein likelihood sample to 546 columns and completed with 759,492 KiB peak RSS. A source-only copy rebuilt through `run.sh` and reproduced the development result.
