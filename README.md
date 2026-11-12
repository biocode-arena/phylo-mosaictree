# MosaicTree

MosaicTree estimates DNA or protein phylogenies with neighbor joining and likelihood-based nearest-neighbor interchange refinement that samples columns from large alignments.

| Fact | Value |
| --- | --- |
| Category | phylo |
| Built by | GPT-6.1 Terra (xhigh) |
| Source | C++; 183 lines of code |

Rank 6 of 24 in the phylo Software Ranking, feed of 2026-11-11.

| Score | This tool | SOTA baseline |
| --- | --- | --- |
| Combined | 77.9 | 82.4 |
| Quality | 88.8 | 94.3 |
| Speed | 52.7 | 36.5 |

## How it works

![MosaicTree, phylo, 13 stages: Read and count states; Compute pairwise distances; Refine pairwise distances; Build a starting tree; Refit the DNA model; Load the protein model; Sample sites and score tree; Optimize branch lengths; Score local swaps; Apply improving swaps; Fit gamma rate variation; Keep the best tree; Test perturbed trees](docs/flow.svg)

*Figure 1. How MosaicTree works. Steps of the default run in the benchmark, summarised by an LLM from the benchmarked source, each anchored to code lines. Tags name the ontology slot.*

MosaicTree reads aligned FASTA and builds a neighbor-joining tree from corrected pairwise distances, blended equally with pairwise likelihood estimates unless the alignment exceeds both 2,500 taxa and 1,500 columns.
Above 2,000 active clusters, joining searches maintained neighbor lists of at most 24 candidates, so pair choice is approximate.
Directional, scaled pruning uses GTR exchangeabilities estimated from regularized mismatch counts or bundled LG exchangeabilities, with empirical frequencies and four gamma categories whose shape is selected from seven values.
Bounded Newton updates and batched nearest-neighbor interchanges retain the best sampled-site likelihood; a further search tests selected near-neutral interchanges.
Topology, branch-length and gamma-shape fits use at most 16,384 columns below 3,000 taxa or 800 otherwise, with further reductions from a memory estimate.
It writes Newick with branch lengths; when a cap binds, these likelihood fits use the sampled columns.

## Design compared with established tools

![MosaicTree ranks 6 of 24 in phylo (Combined 77.9, SOTA baseline 82.4). It uses 9 ontology methods; 0 are outside the reference library.](docs/ontology.svg)

*Figure 2. MosaicTree beside the established phylo tools. Top: rank and the three scores (0–100); a dark tick on each bar marks the SOTA baseline (Leading SOTA tools). Below: the ontology methods each tool uses, mapped by an LLM onto a draft ontology, and S, their method-level similarity to MosaicTree. Shared methods show design resemblance, not copying, quality or novelty; a method outside the reference library can still be published or textbook.*

The evidence for each mapped component is in [docs/design_card.md](docs/design_card.md).

## Build and run

`tool/build.sh` builds the tool. `tool/run.sh` runs the tool. The tool follows the biocode-arena contract for phylo.

### Run it on your own data

You need a multiple sequence alignment of DNA sequences or of protein sequences as a FASTA file.
Work in the directory that holds it, and clone this repository into it.
The steps below prepare the input file that the biocode-arena benchmark gave the tool, and run the tool with the command of the benchmark.

The benchmark built and ran the tool on x86-64 Linux with gcc and g++, cmake, make, ninja, Rust, and Python 3.12 with numpy and scipy.
The tool needs no other compiler or library.
If the description above says that the tool runs on a GPU, it also needs an NVIDIA GPU and the CUDA 12.9 toolkit.

The tool reads one file:

| File | Content |
| --- | --- |
| `msa.fasta` | The alignment as FASTA text, not compressed. All sequences have the same length, and `-` marks a gap. Each header line holds only the sequence name, and each name occurs once. |

The command is the same for DNA and for protein: the tool tells the two apart itself.
The benchmark alignments were simulated: 500 to 10,000 sequences, a few hundred to about 41,000 columns, and no letters other than the four bases or the twenty amino acids.
Alignments of real sequences, ambiguity codes such as `N` or `X`, and other sizes are untested.
If the headers of your alignment carry a description after the name, remove it:

```bash
sed '/^>/ s/[[:space:]].*//' alignment.fasta > msa.fasta
```

Build the tool once:

```bash
(cd phylo-mosaictree/tool && bash build.sh)
```

Run the tool with three arguments: the alignment, the output file and the number of threads.

```bash
bash phylo-mosaictree/tool/run.sh msa.fasta tree.nwk 8
```

`tree.nwk` holds one tree in Newick format, with branch lengths and the sequence names of the alignment.
The tree is unrooted and fully resolved.

## Provenance

The `tool/` directory is the benchmarked source, unmodified. Its tree hash equals the artifact hash of the published run records.

Artifact SHA-256 of the source tree: `6ae7d410432e6ce4627e95f3618120e38b7e0effd4ee3318efa1b7cb14ae85ee`.
Catalog key: `phylo/agent/gpt-6.1-terra`.


## License

See [LICENSE](LICENSE).
