# `<curupixa/phylogenetics.h>`
The general phylogenetics umbrella includes the numerical foundation and the tree, sequence, comparison, character-analysis and tree-collection interfaces below. Gene copies and species tips are both ordinary labelled leaves at this level. The tree storage root is a traversal device; use the explicit logical-rootedness flag to give it biological meaning.

Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/phylogenetics.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`alignment.h`](alignment.md) | Included automatically. |
| [`ancestry_index.h`](ancestry_index.md) | Included automatically. |
| [`assignment.h`](assignment.md) | Included automatically. |
| [`bipartition.h`](bipartition.md) | Included automatically. |
| [`char_vector.h`](char_vector.md) | Included automatically. |
| [`character_analysis.h`](character_analysis.md) | Included automatically. |
| [`character_data.h`](character_data.md) | Included automatically. |
| [`clock.h`](clock.md) | Included automatically. |
| [`clustering_goptics.h`](clustering_goptics.md) | Included automatically. |
| [`continuous_traits.h`](continuous_traits.md) | Included automatically. |
| [`core.h`](core.md) | Included automatically. |
| [`distance_generator.h`](distance_generator.md) | Included automatically. |
| [`distance_matrix.h`](distance_matrix.md) | Included automatically. |
| [`dtl.h`](dtl.md) | Included automatically. |
| [`empirical_frequency.h`](empirical_frequency.md) | Included automatically. |
| [`file_compression.h`](file_compression.md) | Included automatically. |
| [`gaussian.h`](gaussian.md) | Included automatically. |
| [`gff3_format.h`](gff3_format.md) | Included automatically. |
| [`global/global_variable.h`](global_global_variable.md) | Included automatically. |
| [`graph.h`](graph.md) | Included automatically. |
| [`hashtable.h`](hashtable.md) | Included automatically. |
| [`hdbscan.h`](hdbscan.md) | Included automatically. |
| [`hll.h`](hll.md) | Included automatically. |
| [`index_arrangement.h`](index_arrangement.md) | Included automatically. |
| [`kmedoids.h`](kmedoids.md) | Included automatically. |
| [`kmerhash.h`](kmerhash.md) | Included automatically. |
| [`likelihood.h`](likelihood.md) | Included automatically. |
| [`likelihood_session.h`](likelihood_session.md) | Included automatically. |
| [`lowlevel_algorithms.h`](lowlevel_algorithms.md) | Included automatically. |
| [`minimiser_simplex.h`](minimiser_simplex.md) | Included automatically. |
| [`newick_space.h`](newick_space.md) | Included automatically. |
| [`nexus_common.h`](nexus_common.md) | Included automatically. |
| [`parsimony.h`](parsimony.md) | Included automatically. |
| [`particle_weights.h`](particle_weights.md) | Included automatically. |
| [`phylogenetic_regression.h`](phylogenetic_regression.md) | Included automatically. |
| [`prob_distribution.h`](prob_distribution.md) | Included automatically. |
| [`quartet_distance.h`](quartet_distance.md) | Included automatically. |
| [`quasi_random.h`](quasi_random.md) | Included automatically. |
| [`quasi_sequence.h`](quasi_sequence.md) | Included automatically. |
| [`quickselect_quantile.h`](quickselect_quantile.md) | Included automatically. |
| [`reconstruction.h`](reconstruction.md) | Included automatically. |
| [`rolling_hash.h`](rolling_hash.md) | Included automatically. |
| [`rooting.h`](rooting.md) | Included automatically. |
| [`sampling.h`](sampling.md) | Included automatically. |
| [`sequence_hash.h`](sequence_hash.md) | Included automatically. |
| [`splitset_distances.h`](splitset_distances.md) | Included automatically. |
| [`spr_distance.h`](spr_distance.md) | Included automatically. |
| [`status.h`](status.md) | Included automatically. |
| [`stochastic_mapping.h`](stochastic_mapping.md) | Included automatically. |
| [`substitution_model.h`](substitution_model.md) | Included automatically. |
| [`suffix_tree.h`](suffix_tree.md) | Included automatically. |
| [`svd.h`](svd.md) | Included automatically. |
| [`tanglegram.h`](tanglegram.md) | Included automatically. |
| [`tip_correspondence.h`](tip_correspondence.md) | Included automatically. |
| [`topology_distance.h`](topology_distance.md) | Included automatically. |
| [`topology_randomise.h`](topology_randomise.md) | Included automatically. |
| [`trait_association.h`](trait_association.md) | Included automatically. |
| [`tree.h`](tree.md) | Included automatically. |
| [`tree_comparison.h`](tree_comparison.md) | Included automatically. |
| [`tree_edit.h`](tree_edit.md) | Included automatically. |
| [`tree_representatives.h`](tree_representatives.md) | Included automatically. |
| [`tree_summary.h`](tree_summary.md) | Included automatically. |
| [`treespace_rooting.h`](treespace_rooting.md) | Included automatically. |
| [`triplet_distance.h`](triplet_distance.md) | Included automatically. |
| [`upgma.h`](upgma.md) | Included automatically. |
## Public functions
This header collects other interfaces or declares public types, constants and macros. Follow the included interfaces above for their functions.
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

This umbrella declares its public interface through the included headers above.

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
