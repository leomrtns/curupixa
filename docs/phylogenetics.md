# General phylogenetics

[Capability map](README.md) · [phylogenetics.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetics.h) · [First program](README.md#first-program)

Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics` for every topic below. This header also includes [numerics and random streams](core.md) and the [logger and hash functions](runtime.md). The first table on each topic page links the narrower headers and shows which calls to try.

## Tree structure and comparison

| Topic | Methods |
| --- | --- |
| [Trees and collections](trees.md) | Newick, NEXUS, rooting declarations, validation, traversal, node IDs, weighted samples |
| [Roots and branch lengths](rooting.md) | Rerooting, midpoint, minimum variance, MAD, normalisation, split means and least squares |
| [Distances and construction](distances.md) | RF, dSPR, assignment, branch scores, path and Kendall–Colijn distances, triplets, quartets, tanglegrams, UPGMA, NJ and BioNJ |
| [Summaries and representatives](summaries.md) | Consensus, MAP, MCC, HIPSTR, quartet search, medoids, credible sets, MAST, KAST and MAPminer |
| [Sampling and tree edits](moves.md) | Random histories, resolution, NNI, SPR, proposal probabilities, rollback and incremental likelihood |

## Data and models

| Topic | Methods |
| --- | --- |
| [Files and sequences](sequences.md) | Compression, FASTA, NEXUS, GFF3, alignment distances, k-mers, rolling hashes and substring queries |
| [Discrete characters](characters.md) | Data matrices, substitution models, likelihood, site patterns and parsimony |
| [Ancestral states and comparative methods](traits.md) | ASR, stochastic mapping, Brownian and OU models, PIC, PGLS, logistic mixed models and trait association |
| [Duplication, transfer and loss](dtl.md) | Costs, mappings, root search and partition function. [DL and ILS](gene_species.md) also use gene-to-species maps. |

## Shared algorithms

| Topic | Methods |
| --- | --- |
| [Containers and statistics](containers.md) | Hash tables, HyperLogLog, string vectors, frequencies, ranks, quantiles, permutations, simplex minimisation and quasi-random points |
| [Graphs and clustering](graphs.md) | Assignment, cached distances, shortest paths, spanning forests, OPTICS, HDBSCAN* and k-medoids |
| [Dates and particle weights](priors.md#dates-rates-and-likelihood) | Time conversion, normalisation, temperature and resampling. [Clock distributions and priors](priors.md) use `curupixa::inference`. |
