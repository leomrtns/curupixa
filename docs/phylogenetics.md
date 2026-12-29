# General phylogenetics

[Capability map](README.md) · [First program](README.md#first-program)

Include [`<curupixa/phylogenetics.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetics.h) and link `curupixa::phylogenetics`. This gives access to tree operations, sequence data and evolutionary models as well as [Core](core.md) and [Runtime](runtime.md). Use `crpx_tree` for one tree or `crpx_tree_space` for a weighted sample.

## Tree structure and rearrangement

| Topic | Methods |
| --- | --- |
| [Trees and collections](trees.md) | Read Newick or NEXUS, check rooting and branch lengths, visit nodes by ID and manage weighted samples. |
| [Roots and branch lengths](rooting.md) | Place a root by midpoint, minimum variance or minimal ancestor deviation (MAD). Normalise lengths, measure diversity loss, average lengths by split or fit them by ordinary (OLS) or non-negative least squares (NNLS). |
| [Sampling, tree moves and trial likelihoods](moves.md) | Generate histories, resolve polytomies, interchange neighbouring subtrees (NNI), prune and regraft (SPR), calculate proposal probabilities, undo moves and update likelihoods. |

## Comparison and summary

| Topic | Methods |
| --- | --- |
| [Tree distances and reconstruction](distances.md) | Compare splits by Robinson–Foulds (RF), assignment or branch score. Compare paths, shared ancestry, triplets or quartets. Calculate tip silhouettes and diversity shares. Estimate subtree prune and regraft distance (dSPR). Build trees by single, complete or average linkage (UPGMA), neighbour joining (NJ and BioNJ) or balanced minimum evolution. |
| [Tanglegrams and rogue taxa](tanglegrams.md) | Order tips on two trees to reduce crossings between linked tips. Rank taxa or find the fewest tips to remove, including for many-to-one matches. |
| [Taxon scores and diversity](taxon-scores.md) | Identify taxa that contribute to disagreement, select diverse subsets, identify tied optima and measure successive diversity losses. |
| [Consensus and representative trees](summaries.md) | Estimate an extended consensus, a high-credibility topology (MCC or HIPSTR), the most probable tree (empirical or CCD1 MAP) or a topology with high quartet agreement. Select medoids, construct credible sets, identify agreement subtrees (MAST and KAST) or prune taxa with MAPminer. |

## Data and models

| Topic | Methods |
| --- | --- |
| [Sequences, annotations and files](sequences.md) | Read FASTA, FASTQ, NEXUS and GFF3. Translate with NCBI genetic codes, read and write PAML matrices, compare ambiguous bases (IUPAC) and alignments, score protein, codon and indel models or enumerate k-mers and calculate rolling hashes. |
| [Discrete character models](characters.md) | Score nominal and ordered traits, copy counts and hidden classes by likelihood or parsimony. Calculate derivatives and specify branch rates, [length grids and independent gamma lengths](characters.md#branch-length-grids-and-independent-gamma-lengths), site mixtures and ascertainment corrections. |
| [Ancestral states and comparative methods](traits.md) | Reconstruct ancestral states and sample histories. Fit Brownian motion, use Ornstein–Uhlenbeck covariances, calculate independent contrasts and study associations by phylogenetic regression. Fit mixed models to repeated measurements, binary outcomes or counts on related species. |
| [Duplication, transfer and loss](dtl.md) | Map a gene family onto a species tree, choose a root and calculate event costs or a partition function. See [Gene and species trees](gene_species.md) for incomplete lineage sorting. |

For [assignment, spanning trees and clustering](graphs.md), [files](files.md) or [hash tables](containers.md) use the Core interfaces included by this header.

For time conversion and particle resampling, see [Dates and rates](priors.md#dates-rates-and-likelihood) and [Particle weights](priors.md#numerical-smc-primitives) in the inference guide. Both operations use `curupixa::phylogenetics`.
