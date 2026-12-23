# General phylogenetics

[Capability map](README.md) · [First program](README.md#first-program)

Include [`<curupixa/phylogenetics.h>`](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetics.h) and link `curupixa::phylogenetics`. This component also includes [Core](core.md) and [Runtime](runtime.md).

## Tree structure and comparison

| Topic | Methods |
| --- | --- |
| [Trees and collections](trees.md) | Newick, NEXUS, rooting declarations, validation, traversal, node IDs, weighted samples |
| [Roots and branch lengths](rooting.md) | Rerooting, midpoint, minimum variance, MAD, normalisation, split means and least squares |
| [Tree distances and reconstruction](distances.md) | RF, dSPR, assignment, branch scores, path and Kendall–Colijn distances, triplets, quartets, tanglegrams, UPGMA, NJ and BioNJ |
| [Consensus and representative trees](summaries.md) | Consensus, MAP, MCC, HIPSTR, quartet search, medoids, credible sets, MAST, KAST and MAPminer |
| [Sampling, tree moves and trial likelihoods](moves.md) | Random histories, resolution, NNI, SPR, proposal probabilities, rollback and incremental likelihood |

## Data and models

| Topic | Methods |
| --- | --- |
| [Sequences, annotations and files](sequences.md) | Compression, FASTA, NEXUS, GFF3, alignment distances, k-mers, rolling hashes and substring queries |
| [Discrete character models](characters.md) | Data matrices, substitution models, likelihood, site patterns and parsimony |
| [Ancestral states and comparative methods](traits.md) | ASR, stochastic mapping, Brownian and OU models, PIC, PGLS, logistic mixed models and trait association |
| [Duplication, transfer and loss](dtl.md) | Costs, mappings, root search and partition function. [DL and ILS](gene_species.md) also use gene-to-species maps. |

## Shared algorithms

| Topic | Methods |
| --- | --- |
| [Hash tables, containers and statistics](containers.md) | Hash tables, HyperLogLog, string vectors, frequencies, ranks, quantiles, permutations, simplex minimisation and quasi-random points |
| [Graphs, assignment and clustering](graphs.md) | Assignment, cached distances, shortest paths, spanning forests, OPTICS, HDBSCAN* and k-medoids |

For time conversion and particle resampling, see [Dates and rates](priors.md#dates-rates-and-likelihood) and [Particle weights](priors.md#numerical-smc-primitives) in the inference guide. Both operations use `curupixa::phylogenetics`.
