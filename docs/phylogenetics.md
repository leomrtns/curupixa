# General phylogenetics

[Capability map](README.md) · [First program](README.md#first-program)

Include [`<curupixa/phylogenetics.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetics.h) and link `curupixa::phylogenetics`. This component also includes [Core](core.md) and [Runtime](runtime.md).

## Tree structure and rearrangement

| Topic | Methods |
| --- | --- |
| [Trees and collections](trees.md) | Newick, NEXUS, rooting declarations, validation, traversal, node IDs, weighted samples |
| [Roots and branch lengths](rooting.md) | Rerooting, midpoint, minimum variance, MAD, normalisation, tip diversity loss, split means, OLS and NNLS |
| [Sampling, tree moves and trial likelihoods](moves.md) | Random histories, resolution, NNI, SPR, proposal probabilities, rollback and incremental likelihood |

## Comparison and summary

| Topic | Methods |
| --- | --- |
| [Tree distances and reconstruction](distances.md) | RF, dSPR, assignment, branch scores, path and cophenetic distances (rooted and unrooted), triplets, quartets, single and complete linkage, UPGMA, NJ, BioNJ and balanced minimum evolution |
| [Tanglegrams and rogue taxa](tanglegrams.md) | Order linked tips, count crossings, rank taxa and find minimum removals, including many-to-one maps |
| [Taxon scores and diversity](taxon-scores.md) | Rank rogue taxa by distance or agreement, select diverse subsets, identify tied optima and measure successive diversity losses |
| [Consensus and representative trees](summaries.md) | Extended consensus, empirical and CCD1 MAP, MCC, HIPSTR, quartet search, medoid distances, credible sets, MAST, KAST and MAPminer |

## Data and models

| Topic | Methods |
| --- | --- |
| [Sequences, annotations and files](sequences.md) | Streaming FASTA and FASTQ, NEXUS, GFF3, CDS extraction, translation, IUPAC comparisons, alignment distances, protein and codon models, gap blocks, the Poisson indel process, k-mers, rolling hashes and substring queries |
| [Discrete character models](characters.md) | Nominal and ordered traits, copy counts, hidden classes, branch-specific rates, derivatives, [length grids and independent gamma lengths](characters.md#branch-length-grids-and-independent-gamma-lengths), site mixtures, ascertainment and parsimony |
| [Ancestral states and comparative methods](traits.md) | ASR, stochastic mapping, univariate and multivariate Brownian models, OU, PIC, PGLS, logistic mixed models and trait association |
| [Duplication, transfer and loss](dtl.md) | Costs, mappings, root search and partition function. [DL and ILS](gene_species.md) also use gene-to-species maps. |

For [assignment, spanning trees and clustering](graphs.md), [files](files.md) or [hash tables and statistics](containers.md) use the Core interfaces included by this header.

For time conversion and particle resampling, see [Dates and rates](priors.md#dates-rates-and-likelihood) and [Particle weights](priors.md#numerical-smc-primitives) in the inference guide. Both operations use `curupixa::phylogenetics`.
