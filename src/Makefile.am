# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT
# Compile and install retained Autotools library components and headers.
SUBDIRS =
if BUILD_PHYLOGENETICS
SUBDIRS += global
endif
AM_CPPFLAGS = -DCRPX_MATRIX_DIR='"$(datadir)/curupixa/matrices"' -I$(top_builddir)/src/global -I$(top_srcdir)/include/curupixa -I$(top_srcdir)/include/curupixa/global
AM_CFLAGS = @AM_CFLAGS@ @OPENMP_CFLAGS@

phylogenetics_headers = $(top_srcdir)/include/curupixa/rooting.h $(top_srcdir)/include/curupixa/index_arrangement.h \
  $(top_srcdir)/include/curupixa/quasi_random.h $(top_srcdir)/include/curupixa/tree.h \
  $(top_srcdir)/include/curupixa/sequence_io.h $(top_srcdir)/include/curupixa/dna.h $(top_srcdir)/include/curupixa/minimum_evolution.h $(top_srcdir)/include/curupixa/kmerhash.h \
  $(top_srcdir)/include/curupixa/sequence_hash.h $(top_srcdir)/include/curupixa/topology_distance.h \
  $(top_srcdir)/include/curupixa/topology_randomise.h $(top_srcdir)/include/curupixa/alignment.h \
  $(top_srcdir)/include/curupixa/nexus_common.h $(top_srcdir)/include/curupixa/gff3_format.h \
  $(top_srcdir)/include/curupixa/parsimony.h $(top_srcdir)/include/curupixa/upgma.h \
  $(top_srcdir)/include/curupixa/newick_space.h $(top_srcdir)/include/curupixa/splitset_distances.h \
  $(top_srcdir)/include/curupixa/spr_distance.h $(top_srcdir)/include/curupixa/ancestry_index.h \
  $(top_srcdir)/include/curupixa/character_data.h $(top_srcdir)/include/curupixa/character_analysis.h \
  $(top_srcdir)/include/curupixa/substitution_model.h $(top_srcdir)/include/curupixa/sequence_models.h $(top_srcdir)/include/curupixa/site_models.h $(top_srcdir)/include/curupixa/length_grid.h $(top_srcdir)/include/curupixa/likelihood.h \
  $(top_srcdir)/include/curupixa/continuous_traits.h $(top_srcdir)/include/curupixa/reconstruction.h \
  $(top_srcdir)/include/curupixa/quartet_distance.h $(top_srcdir)/include/curupixa/tanglegram.h \
  $(top_srcdir)/include/curupixa/dtl.h $(top_srcdir)/include/curupixa/phylogenetics.h \
  $(top_srcdir)/include/curupixa/clock.h $(top_srcdir)/include/curupixa/particle_weights.h \
  $(top_srcdir)/include/curupixa/sampling.h $(top_srcdir)/include/curupixa/tree_comparison.h \
  $(top_srcdir)/include/curupixa/triplet_distance.h $(top_srcdir)/include/curupixa/phylogenetic_regression.h \
  $(top_srcdir)/include/curupixa/trait_association.h $(top_srcdir)/include/curupixa/stochastic_mapping.h \
  $(top_srcdir)/include/curupixa/tip_correspondence.h
phylogenetics_sources = rooting.c tree.c sequence_io.c dna.c minimum_evolution.c kmerhash.c sequence_hash.c \
  topology_distance.c tree_groups.c topology_randomise.c alignment.c nexus_common.c gff3_format.c parsimony.c upgma.c newick_space.c \
  splitset_distances.c spr_distance.c ancestry_index.c character_data.c character_analysis.c substitution_model.c sequence_models.c indel_process.c site_models.c length_grid.c transition_grid.c \
  likelihood.c likelihood_kernel_internal.c continuous_traits.c reconstruction.c quartet_distance.c quartet_weights.c tanglegram.c tanglegram_rogues.c dtl.c \
  clock.c particle_weights.c sampling.c tree_comparison.c triplet_distance.c phylogenetic_regression.c \
  trait_association.c stochastic_mapping.c tip_correspondence.c
phylogenetics_sources += tree_lengths.c taxon_scores.c tree_summary.c tree_representatives.c treespace_rooting.c
phylogenetics_headers += $(top_srcdir)/include/curupixa/taxon_scores.h $(top_srcdir)/include/curupixa/tree_lengths.h $(top_srcdir)/include/curupixa/tree_summary.h $(top_srcdir)/include/curupixa/tree_representatives.h $(top_srcdir)/include/curupixa/treespace_rooting.h
phylogenetics_headers += $(top_srcdir)/include/curupixa/tree_edit.h $(top_srcdir)/include/curupixa/likelihood_session.h
gene_species_headers = $(top_srcdir)/include/curupixa/reconciliation.h $(top_srcdir)/include/curupixa/taxon_map.h $(top_srcdir)/include/curupixa/gene_species_distances.h $(top_srcdir)/include/curupixa/species_projection.h $(top_srcdir)/include/curupixa/paralog_quartets.h $(top_srcdir)/include/curupixa/gene_species.h
gene_species_sources = reconciliation.c reconciliation_dli.c taxon_map.c gene_species_distances.c species_projection.c paralog_quartets.c
inference_headers = $(top_srcdir)/include/curupixa/inference.h $(top_srcdir)/include/curupixa/tree_search.h $(top_srcdir)/include/curupixa/tree_prior.h $(top_srcdir)/include/curupixa/molecular_clock.h
inference_headers += $(top_srcdir)/include/curupixa/tree_distribution.h
inference_sources = tree_distribution.c  inference.c tree_search.c tree_prior.c coalescent.c molecular_clock.c
noinst_HEADERS = matrix_io_internal.h execution_internal.h dna_internal.h priority_queue_internal.h union_find_internal.h clustering_internal.h probability_special_internal.h probability_coefficients_internal.h parsimony_internal.h substitution_model_internal.h likelihood_kernel_internal.h \
  topology_counts_internal.h gaussian_internal.h regression_internal.h numerics_internal.h

otherincludedir = $(includedir)/curupixa
otherinclude_HEADERS = $(top_srcdir)/include/curupixa/bipartition.h \
  $(top_srcdir)/include/curupixa/centroids.h \
  $(top_srcdir)/include/curupixa/reduction.h \
  $(top_srcdir)/include/curupixa/transforms.h \
  $(top_srcdir)/include/curupixa/affine.h \
  $(top_srcdir)/include/curupixa/core.h $(top_srcdir)/include/curupixa/status.h $(top_srcdir)/include/curupixa/execution.h $(top_srcdir)/include/curupixa/ctmc.h \
  $(top_srcdir)/include/curupixa/numerics.h $(top_srcdir)/include/curupixa/random_stream.h \
  $(top_srcdir)/include/curupixa/svd.h $(top_srcdir)/include/curupixa/gaussian.h $(top_srcdir)/include/curupixa/regression.h \
  $(top_srcdir)/include/curupixa/prob_distribution.h $(top_srcdir)/include/curupixa/empirical_statistics.h \
  $(top_srcdir)/include/curupixa/char_vector.h $(top_srcdir)/include/curupixa/hashtable.h \
  $(top_srcdir)/include/curupixa/hll.h $(top_srcdir)/include/curupixa/rolling_hash.h \
  $(top_srcdir)/include/curupixa/suffix_tree.h $(top_srcdir)/include/curupixa/lowlevel_algorithms.h \
  $(top_srcdir)/include/curupixa/file_compression.h $(top_srcdir)/include/curupixa/quickselect_quantile.h \
  $(top_srcdir)/include/curupixa/empirical_frequency.h $(top_srcdir)/include/curupixa/minimiser_simplex.h \
  $(top_srcdir)/include/curupixa/quasi_sequence.h $(top_srcdir)/include/curupixa/distance_matrix.h \
  $(top_srcdir)/include/curupixa/distance_generator.h $(top_srcdir)/include/curupixa/assignment.h \
  $(top_srcdir)/include/curupixa/graph.h $(top_srcdir)/include/curupixa/kmedoids.h \
  $(top_srcdir)/include/curupixa/hdbscan.h $(top_srcdir)/include/curupixa/outliers.h $(top_srcdir)/include/curupixa/clustering_goptics.h \
  $(top_srcdir)/include/curupixa/neighbours.h $(top_srcdir)/include/curupixa/diversity.h $(top_srcdir)/include/curupixa/partition.h $(top_srcdir)/include/curupixa/sketch.h $(top_srcdir)/include/curupixa/dendrogram.h
hashincludedir = $(includedir)/curupixa/global
hashinclude_HEADERS = $(top_srcdir)/include/curupixa/global/hash_functions_generators.h
if BUILD_PHYLOGENETICS
otherinclude_HEADERS += $(phylogenetics_headers)
endif

lib_LTLIBRARIES = libcurupixa_core.la
libcurupixa_core_la_SOURCES = bipartition.c centroids.c reduction.c transforms.c affine.c score_matrix.c \
  status.c execution.c ctmc.c numerics_qr.c numerics_svd.c random_stream.c svd.c prob_distribution.c \
  probability_sampling.c probability_extra.c probability_special_internal.c gaussian.c regression.c mixed_regression.c empirical_statistics.c \
  char_vector.c hashtable.c hll.c rolling_hash.c suffix_tree.c lowlevel_algorithms.c file_compression.c \
  quickselect_quantile.c empirical_frequency.c minimiser_simplex.c quasi_sequence.c distance_matrix.c \
  distance_generator.c assignment.c graph.c kmedoids.c hdbscan.c clustering_goptics.c neighbours.c neighbour_scores.c \
  partition_scores.c outliers.c isolation.c diversity.c volume.c partition.c sketch.c dendrogram.c global/hash_bytes.c \
  global/hash_metro.c global/hash_functions_generators.c
libcurupixa_core_la_LDFLAGS = -version-info 0:0:0 @OPENMP_CFLAGS@
if BUILD_PHYLOGENETICS
lib_LTLIBRARIES += libcurupixa_runtime.la libcurupixa_phylogenetics.la
libcurupixa_runtime_la_SOURCES = index_arrangement.c quasi_random.c
libcurupixa_runtime_la_LIBADD = global/libcrpxglobal.la libcurupixa_core.la
libcurupixa_runtime_la_LDFLAGS = -version-info 2:0:0
libcurupixa_phylogenetics_la_SOURCES = $(phylogenetics_sources) $(phylogenetics_headers)
libcurupixa_phylogenetics_la_LIBADD = libcurupixa_core.la libcurupixa_runtime.la
libcurupixa_phylogenetics_la_LDFLAGS = -version-info 3:0:0 @OPENMP_CFLAGS@
endif

if BUILD_GENE_SPECIES
lib_LTLIBRARIES += libcurupixa_gene_species.la
libcurupixa_gene_species_la_SOURCES = $(gene_species_sources) $(gene_species_headers)
libcurupixa_gene_species_la_LIBADD = libcurupixa_phylogenetics.la
libcurupixa_gene_species_la_LDFLAGS = -version-info 3:0:0 @OPENMP_CFLAGS@
endif
if BUILD_INFERENCE
lib_LTLIBRARIES += libcurupixa_inference.la
libcurupixa_inference_la_SOURCES = $(inference_sources) $(inference_headers)
libcurupixa_inference_la_LIBADD = libcurupixa_gene_species.la
libcurupixa_inference_la_LDFLAGS = -version-info 3:0:0 @OPENMP_CFLAGS@
endif

# Install an all-available-components umbrella for full and component-limited builds.
nodist_otherinclude_HEADERS = $(top_srcdir)/include/curupixa/bipartition.h \
  curupixa.h
if BUILD_GENE_SPECIES
otherinclude_HEADERS += $(gene_species_headers)
endif
if BUILD_INFERENCE
otherinclude_HEADERS += $(inference_headers)
endif

EXTRA_DIST = reconciliation_graph_internal.h tree_paths_internal.h
