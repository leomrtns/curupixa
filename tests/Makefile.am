# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT
# Build and run regression suites for the retained Autotools workflow.
AM_CPPFLAGS = -I$(top_srcdir)/include -I$(top_srcdir)/include/curupixa -I$(top_srcdir)/include/curupixa/global -I$(top_srcdir)/src -I$(top_builddir)/src/global
AM_CFLAGS = @AM_CFLAGS@ @OPENMP_CFLAGS@ -UNDEBUG
# Tests call foundation/runtime entry points directly as well as tree APIs;
# shared ELF linking must name each directly used library, not rely on DT_NEEDED.
LDADD = ../src/libcurupixa_phylogenetics.la ../src/libcurupixa_runtime.la ../src/libcurupixa_core.la @OPENMP_CFLAGS@
test_execution_LDADD = ../src/libcurupixa_core.la
test_ctmc_LDADD = ../src/libcurupixa_core.la
check_PROGRAMS = test_regression test_centroids test_reduction test_transforms test_affine test_ctmc test_execution test_numerics test_empirical_statistics test_dendrogram test_diversity test_density_clustering test_neighbour_scores test_partition_scores test_outliers test_suffix_index test_minimiser test_compression
test_compression_LDADD = ../src/libcurupixa_core.la
test_dendrogram_LDADD = ../src/libcurupixa_core.la
test_diversity_LDADD = ../src/libcurupixa_core.la
test_outliers_LDADD = ../src/libcurupixa_core.la
test_partition_scores_LDADD = ../src/libcurupixa_core.la
test_neighbour_scores_LDADD = ../src/libcurupixa_core.la
test_density_clustering_LDADD = ../src/libcurupixa_core.la
test_suffix_index_LDADD = ../src/libcurupixa_core.la
test_minimiser_LDADD = ../src/libcurupixa_core.la
test_numerics_LDADD = ../src/libcurupixa_core.la
test_regression_LDADD = ../src/libcurupixa_core.la
test_centroids_LDADD = ../src/libcurupixa_core.la
test_reduction_LDADD = ../src/libcurupixa_core.la
test_transforms_LDADD = ../src/libcurupixa_core.la
test_affine_LDADD = ../src/libcurupixa_core.la
test_empirical_statistics_LDADD = ../src/libcurupixa_core.la
if BUILD_PHYLOGENETICS
check_PROGRAMS += test_tree_groups test_tree_lengths test_taxon_scores test_rootedness test_tree_summary test_tree_representatives test_agreement_reference test_rootedness_phylo test_rooting test_core test_tree test_runtime test_concurrency test_statistics test_probability test_hashing test_rng_hash test_graph test_assignment test_kmedoids test_sequence_hash \
  test_topology test_topology_proposal test_alignment test_gff3 \
  test_svd test_clustering test_character_analysis \
  test_substitution_model test_site_models test_length_grid test_sequence_models test_state_models test_likelihood test_likelihood_prepared test_likelihood_session test_continuous_traits test_reconstruction test_tree_extensions test_tree_allocation test_tree_edit
check_PROGRAMS += test_quartet test_tanglegram test_dtl test_comparative test_asr_sampling
if BUILD_GENE_SPECIES
check_PROGRAMS += test_phylogenetics test_algorithms test_spr test_reconciliation test_paralog_quartets
# These suites exercise both ordinary and explicitly mapped operations.
test_paralog_quartets_LDADD = ../src/libcurupixa_gene_species.la $(LDADD)
test_phylogenetics_LDADD = ../src/libcurupixa_gene_species.la $(LDADD)
test_algorithms_LDADD = ../src/libcurupixa_gene_species.la $(LDADD)
test_spr_LDADD = ../src/libcurupixa_gene_species.la $(LDADD)
test_reconciliation_LDADD = ../src/libcurupixa_gene_species.la $(LDADD)
endif
if BUILD_INFERENCE
check_PROGRAMS += test_summary_review test_tree_distribution test_ccp test_inference test_tree_search test_tree_priors test_coalescent test_clocks
test_clocks_LDADD = ../src/libcurupixa_inference.la $(LDADD)
test_tree_priors_LDADD = ../src/libcurupixa_inference.la $(LDADD)
test_coalescent_LDADD = ../src/libcurupixa_inference.la $(LDADD)
test_tree_search_LDADD = ../src/libcurupixa_inference.la $(LDADD)
test_ccp_LDADD = ../src/libcurupixa_inference.la $(LDADD)
test_inference_LDADD = ../src/libcurupixa_inference.la $(LDADD)
endif
endif
AM_TESTS_ENVIRONMENT = CURUPIXA_MATRIX_DIR="$(abs_top_srcdir)/matrices"; export CURUPIXA_MATRIX_DIR;
TESTS = $(check_PROGRAMS)

test_tree_distribution_LDADD = ../src/libcurupixa_inference.la $(LDADD)
test_summary_review_LDADD = ../src/libcurupixa_inference.la $(LDADD)
