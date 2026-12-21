# Public headers by component
Choose an umbrella header for a complete component or follow an individual header below. Higher-level umbrellas include their public prerequisites. Linking the corresponding CMake target supplies implementation dependencies; including a header supplies declarations.

[All components](headers/curupixa.md) · [Numerical foundation](headers/core.md) · [General phylogenetics](headers/phylogenetics.md) · [Gene/species](headers/gene_species.md) · [Inference](headers/inference.md)

Logging and context support remains available under `global/`. Ordinary tree objects need no separately initialised logging context. Its functions are also included by the general phylogenetics umbrella.
## Numerical foundation
| Public header | Interface |
| --- | --- |
| [`core.h`](headers/core.md) | Portable numerical foundation, independent of trees and runtime contexts. |
| [`empirical_statistics.h`](headers/empirical_statistics.md) | Optional tail extrapolation and empirical-Bayes shrinkage for supplied numerical estimates. |
| [`gaussian.h`](headers/gaussian.md) | Reuse a positive-definite covariance factor across generalised least-squares fits. |
| [`numerics.h`](headers/numerics.md) | Array-based dense linear algebra, independent of phylogenetics and runtime contexts. |
| [`prob_distribution.h`](headers/prob_distribution.md) | Evaluate probability distributions and draw variates with an explicit random stream. |
| [`random_stream.h`](headers/random_stream.md) | Portable caller-owned random streams, without a logging context or OS entropy. |
| [`status.h`](headers/status.md) | Describe recoverable C API errors so applications and language bindings can report failed calculations. |
| [`svd.h`](headers/svd.md) | Owned matrices and thin SVD; link only curupixa::core. |
## Logging and context support
| Public header | Interface |
| --- | --- |
| [`global/context_types.h`](headers/global_context_types.md) | Declare the shared runtime context type without importing logging or random-number implementations. |
| [`global/global_variable.h`](headers/global_global_variable.md) | Create and release contexts used by logging, allocation helpers and context-based random generators. |
| [`global/hash_functions.h`](headers/global_hash_functions.md) | Hash scientific data using deterministic keys and explicit context where required. |
| [`global/hash_functions_generators.h`](headers/global_hash_functions_generators.md) | Provide individual hash transformations for use by higher-level hashing functions. |
| [`global/lowlevel.h`](headers/global_lowlevel.md) | Provide platform definitions, allocation helpers and logging used by the runtime context. |
| [`global/maths_and_bits.h`](headers/global_maths_and_bits.md) | Provide numerical and bit-manipulation primitives shared by other modules. |
| [`global/random_number.h`](headers/global_random_number.md) | Draw random values from a context or a separately seeded stream for each concurrent calculation. |
| [`global/random_number_generators.h`](headers/global_random_number_generators.md) | Implement individual random-number generators independently of the context interface. |
## General phylogenetics
| Public header | Interface |
| --- | --- |
| [`alignment.h`](headers/alignment.md) | Read sequence alignments and count repeated site patterns for distance and likelihood calculations. |
| [`ancestry_index.h`](headers/ancestry_index.md) | Prepare a tree for repeated ancestor and least-common-ancestor queries without storing an all-pairs table. |
| [`assignment.h`](headers/assignment.md) | Rectangular Jonker-Volgenant assignment alongside the Hungarian solver in lowlevel_algorithms.h. |
| [`bipartition.h`](headers/bipartition.md) | Store taxon sets as bit vectors for extracting, comparing and restricting tree splits. |
| [`char_vector.h`](headers/char_vector.md) | Own and resize collections of strings, including taxon names and sequences. |
| [`character_analysis.h`](headers/character_analysis.md) | Calculate likelihood or Sankoff parsimony from the same discrete-character observations. |
| [`character_data.h`](headers/character_data.md) | Prepare named discrete observations and repeated patterns for likelihood, parsimony and ancestral states. |
| [`clock.h`](headers/clock.md) | Convert dated nodes and branch rates to lengths without changing a tree. |
| [`clustering_goptics.h`](headers/clustering_goptics.md) | Cluster objects from supplied distances using the generalised OPTICS calculation. |
| [`continuous_traits.h`](headers/continuous_traits.md) | Fit Brownian trait models, reconstruct ancestral traits and calculate independent contrasts. |
| [`distance_generator.h`](headers/distance_generator.md) | Evaluate distances through a supplied callback and reuse results in clustering calculations. |
| [`distance_matrix.h`](headers/distance_matrix.md) | Store symmetric pairwise distances and summarise observations from gene copies by species. |
| [`dtl.h`](headers/dtl.md) | Calculate dated or undated finite-history DTL reconciliation costs with explicit tip correspondence. |
| [`empirical_frequency.h`](headers/empirical_frequency.md) | Summarise observed frequencies for statistical calculations. |
| [`file_compression.h`](headers/file_compression.md) | Read and write raw or optionally compressed streams through a common interface. |
| [`gff3_format.h`](headers/gff3_format.md) | Read GFF3 feature annotations alongside their associated sequence data. |
| [`graph.h`](headers/graph.md) | Shortest paths and minimum spanning forests for arbitrary weighted graphs and supplied pairwise weights. |
| [`hashtable.h`](headers/hashtable.md) | Index byte or string keys by integer values; copied keys can represent taxa or tree splits. |
| [`hdbscan.h`](headers/hdbscan.md) | HDBSCAN* from general dissimilarities or a supplied mutual-reachability minimum spanning tree. |
| [`hll.h`](headers/hll.md) | Estimate the number of distinct hashed observations with HyperLogLog sketches. |
| [`index_arrangement.h`](headers/index_arrangement.md) | Enumerate and manipulate combinations and permutations of indices. |
| [`kmedoids.h`](headers/kmedoids.md) | PAM medoids for arbitrary finite non-negative dissimilarities, using FastPAM1 swap evaluation. |
| [`kmerhash.h`](headers/kmerhash.md) | Hash fixed-length sequence words for repeated sequence comparisons. |
| [`likelihood.h`](headers/likelihood.md) | Evaluate discrete-state tree likelihoods with reusable numerical storage and optional prepared tip mapping. |
| [`likelihood_session.h`](headers/likelihood_session.md) | Optional incremental pruning with proposal commit and rejection. |
| [`lowlevel_algorithms.h`](headers/lowlevel_algorithms.md) | Solve assignment and edit-distance problems used by tree and sequence comparisons. |
| [`minimiser_simplex.h`](headers/minimiser_simplex.md) | Minimise a supplied numerical objective using a simplex; parameters and stopping rules are explicit. |
| [`newick_space.h`](headers/newick_space.md) | Store collections of trees parsed from Newick data. |
| [`nexus_common.h`](headers/nexus_common.md) | Read NEXUS tokens and shared syntax for alignment and tree readers. |
| [`parsimony.h`](headers/parsimony.md) | Calculate discrete-character parsimony scores on a supplied tree. |
| [`particle_weights.h`](headers/particle_weights.md) | Normalise importance weights, choose temperatures and resample particle indices. |
| [`phylogenetic_regression.h`](headers/phylogenetic_regression.md) | Construct Brownian/OU trait covariances for the shared Gaussian regression API. |
| [`phylogenetics.h`](headers/phylogenetics.md) | Collect general tree, sequence and numerical interfaces, usable on gene trees as well as species trees. |
| [`quartet_distance.h`](headers/quartet_distance.md) | Compare induced quartet topologies using explicitly corresponding tips, including unresolved quartets. |
| [`quasi_random.h`](headers/quasi_random.md) | Generate low-discrepancy sequences for numerical exploration. |
| [`quasi_sequence.h`](headers/quasi_sequence.md) | Context-free, seekable low-discrepancy sequences with deterministic reset. |
| [`quickselect_quantile.h`](headers/quickselect_quantile.md) | Select order statistics and calculate sample summaries without fully sorting every input. |
| [`reconstruction.h`](headers/reconstruction.md) | Reconstruct marginal, joint or sampled ancestral states from discrete observations. |
| [`rolling_hash.h`](headers/rolling_hash.md) | Update sequence hashes as a window moves through a sequence. |
| [`rooting.h`](headers/rooting.md) | Locate midpoint, minimum-variance and minimal ancestor deviation roots without changing a tree. |
| [`sampling.h`](headers/sampling.md) | Reusable draws and tree construction, independent of biological prior models. |
| [`sequence_hash.h`](headers/sequence_hash.md) | Split-rotation rolling hashes for DNA, protein and byte windows, complementing rolling_hash.h. |
| [`splitset_distances.h`](headers/splitset_distances.md) | Extract comparable unrooted splits and calculate RF or split-assignment costs. |
| [`spr_distance.h`](headers/spr_distance.md) | Calculate the historical greedy dSPR approximation from ordinary or previously prepared splitsets. |
| [`stochastic_mapping.h`](headers/stochastic_mapping.md) | Sample CTMC branch histories conditional on endpoint states by uniformisation. |
| [`substitution_model.h`](headers/substitution_model.md) | Construct finite-state substitution models used by likelihood and ancestral reconstruction. |
| [`suffix_tree.h`](headers/suffix_tree.md) | Index sequence suffixes for repeated substring queries. |
| [`tanglegram.h`](headers/tanglegram.md) | Minimise crossings between explicit tip links by reordering both trees, including unequal tree sizes. |
| [`tip_correspondence.h`](headers/tip_correspondence.md) | Match complete sets of unique tip names once for ordinary tree comparisons. |
| [`topology_distance.h`](headers/topology_distance.md) | Calculate ancestor queries, path lengths and rooted or unrooted RF distances. |
| [`topology_randomise.h`](headers/topology_randomise.md) | Generate or rearrange tree topologies using an explicit random stream. |
| [`trait_association.h`](headers/trait_association.md) | Reusable binary-trait pairing and phylogenetic signal calculations. |
| [`tree.h`](headers/tree.md) | Construct, traverse and rearrange trees with optional labels and branch lengths; analyses use separate workspaces. |
| [`tree_comparison.h`](headers/tree_comparison.md) | Prepare explicit tip correspondences for repeated split, length and rooted-vector comparisons. |
| [`tree_edit.h`](headers/tree_edit.md) | Optional sparse undo journals for exclusive edits of canonical trees. |
| [`tree_representatives.h`](headers/tree_representatives.md) | Weighted representative trees, agreement kernels and posterior-supported taxon pruning. |
| [`tree_summary.h`](headers/tree_summary.md) | Weighted consensus and credibility summaries of a single common-taxon treespace. |
| [`treespace_rooting.h`](headers/treespace_rooting.md) | Choose a shared computational root for trees with the same named taxa. |
| [`triplet_distance.h`](headers/triplet_distance.md) | Compare rooted triplets with the same count and unresolved conventions as quartets. |
| [`upgma.h`](headers/upgma.md) | Construct trees from pairwise distances using UPGMA or neighbour-joining methods. |
## Gene/species interfaces
| Public header | Interface |
| --- | --- |
| [`gene_species.h`](headers/gene_species.md) | Collect interfaces that interpret explicit gene-copy-to-species mappings. |
| [`gene_species_distances.h`](headers/gene_species_distances.md) | Prepare mapped tree comparisons, then call the shared split, dSPR and tanglegram calculations. |
| [`paralog_quartets.h`](headers/paralog_quartets.md) | Prepare and score ASTRAL-Pro quartet classes from rooted, tagged multi-copy gene trees. |
| [`reconciliation.h`](headers/reconciliation.md) | Map a fixed rooted gene tree onto a rooted species tree and count duplications, losses and extra lineages. |
| [`reconciliation_roots.h`](headers/reconciliation_roots.md) | Score alternative gene roots and extract their mappings using reusable directional messages. |
| [`taxon_map.h`](headers/taxon_map.md) | Match gene labels to species labels and return an explicit node-indexed correspondence. |
## Inference and tree distributions
| Public header | Interface |
| --- | --- |
| [`amalgamation.h`](headers/amalgamation.md) | Build a conditional-clade distribution from sampled trees; evaluate and sample amalgamated gene trees. |
| [`inference.h`](headers/inference.md) | Evaluate clock and conditional-history probabilities; include sampling and tree-search APIs. |
| [`molecular_clock.h`](headers/molecular_clock.md) | Sample and evaluate branch-rate models independently of an inference algorithm. |
| [`tree_prior.h`](headers/tree_prior.md) | Sample and evaluate tree priors with explicit conditioning and random state. |
| [`tree_search.h`](headers/tree_search.md) | Search tree topologies by NNI using an objective supplied by the application. |
| [`treespace_sampling.h`](headers/treespace_sampling.md) | Empirical and generative sampling from one common-taxon tree distribution. |
## All components
| Public header | Interface |
| --- | --- |
| [`curupixa.h`](headers/curupixa.md) | Include every enabled public component through the downstream inference umbrella. |

This inventory is generated by `python3 tools/dependency_graph.py` and includes every maintained public header. The [source map](source-map.md) identifies implementing files; the [complete inclusion graphs](dependencies.md) include public and private files, tests and examples.
