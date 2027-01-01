# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT
# Build, test and install Curupixa's independent library components.
cmake_minimum_required(VERSION 3.16)
project(curupixa VERSION 0.6.0 LANGUAGES C)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(CheckCCompilerFlag)

if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
  set(CURUPIXA_TOP_LEVEL ON)
else()
  set(CURUPIXA_TOP_LEVEL OFF)
endif()

option(BUILD_SHARED_LIBS "Build shared curupixa libraries" OFF)
option(CURUPIXA_BUILD_PHYLOGENETICS "Build tree and biological algorithms" ON)
option(CURUPIXA_BUILD_GENE_SPECIES "Build gene/species-tree algorithms" ${CURUPIXA_BUILD_PHYLOGENETICS})
if(CURUPIXA_BUILD_GENE_SPECIES AND NOT CURUPIXA_BUILD_PHYLOGENETICS)
  message(FATAL_ERROR "Gene/species methods require CURUPIXA_BUILD_PHYLOGENETICS")
endif()
option(CURUPIXA_BUILD_INFERENCE "Build inference algorithms" ${CURUPIXA_BUILD_GENE_SPECIES})
if(CURUPIXA_BUILD_INFERENCE AND NOT CURUPIXA_BUILD_GENE_SPECIES)
  message(FATAL_ERROR "Inference requires CURUPIXA_BUILD_GENE_SPECIES")
endif()
option(CURUPIXA_BUILD_TESTS "Build dependency-free regression tests" ${CURUPIXA_TOP_LEVEL})
option(CURUPIXA_ENABLE_OPENMP "Allow explicit OpenMP batches" OFF)
option(CURUPIXA_ENABLE_SSE42 "Require SSE4.2 on the target CPU" OFF)
option(CURUPIXA_ENABLE_AVX2 "Require AVX2 and FMA on the target CPU" OFF)
option(CURUPIXA_ENABLE_RDRAND "Require RDRAND on the target CPU" OFF)
option(CURUPIXA_ENABLE_ZLIB "Enable gzip file streams" OFF)
option(CURUPIXA_ENABLE_BZIP2 "Enable bzip2 file streams" OFF)
option(CURUPIXA_ENABLE_ZSTD "Enable Zstandard streams" OFF)
option(CURUPIXA_ENABLE_LZMA "Enable XZ file streams" OFF)
option(CURUPIXA_INSTALL "Generate installation rules" ${CURUPIXA_TOP_LEVEL})

set(curupixa_core_sources
  src/centroids.c src/reduction.c src/transforms.c src/affine.c src/score_matrix.c
  src/status.c src/execution.c src/ctmc.c src/numerics_qr.c src/numerics_svd.c src/random_stream.c src/svd.c src/prob_distribution.c
  src/probability_sampling.c src/probability_extra.c src/probability_special_internal.c src/gaussian.c src/regression.c src/mixed_regression.c
  src/empirical_statistics.c src/bipartition.c src/char_vector.c src/hashtable.c src/hll.c src/rolling_hash.c src/suffix_tree.c
  src/lowlevel_algorithms.c src/file_compression.c src/quickselect_quantile.c src/empirical_frequency.c
  src/minimiser_simplex.c src/quasi_sequence.c src/distance_matrix.c src/distance_generator.c src/assignment.c
  src/graph.c src/kmedoids.c src/hdbscan.c src/clustering_goptics.c src/neighbours.c src/neighbour_scores.c src/partition_scores.c
  src/isolation.c src/outliers.c src/diversity.c src/volume.c src/partition.c src/sketch.c src/dendrogram.c src/global/hash_bytes.c
  src/global/hash_metro.c src/global/hash_functions_generators.c)
set(curupixa_runtime_sources
  src/index_arrangement.c src/quasi_random.c
  src/global/global_variable.c src/global/lowlevel.c src/global/maths_and_bits.c
  src/global/internal_random_constants.c src/global/hash_functions.c src/global/random_number.c
  src/global/random_number_generators.c)
set(curupixa_phylogenetics_sources
  src/tree.c src/rooting.c src/quartet_distance.c src/quartet_weights.c src/tanglegram.c src/tanglegram_rogues.c
  src/dtl.c src/alignment.c src/nexus_common.c src/gff3_format.c src/parsimony.c src/upgma.c
  src/newick_space.c src/spr_distance.c src/ancestry_index.c src/splitset_distances.c src/character_data.c
  src/character_analysis.c src/substitution_model.c src/sequence_models.c src/indel_process.c src/site_models.c src/length_grid.c src/transition_grid.c src/likelihood.c src/likelihood_kernel_internal.c
  src/continuous_traits.c src/reconstruction.c src/sequence_io.c src/dna.c src/minimum_evolution.c src/kmerhash.c src/sequence_hash.c src/topology_distance.c src/tree_groups.c
  src/topology_randomise.c src/clock.c src/particle_weights.c src/tip_correspondence.c src/stochastic_mapping.c
  src/sampling.c src/tree_comparison.c src/triplet_distance.c src/phylogenetic_regression.c src/trait_association.c
  src/tree_lengths.c src/taxon_scores.c src/tree_summary.c src/tree_representatives.c src/treespace_rooting.c)
set(curupixa_gene_species_sources
  src/reconciliation.c src/reconciliation_dli.c src/taxon_map.c src/gene_species_distances.c src/species_projection.c src/paralog_quartets.c)
set(curupixa_inference_sources
  src/inference.c src/tree_search.c src/tree_prior.c src/coalescent.c src/molecular_clock.c src/tree_distribution.c)

set(curupixa_headers
  include/curupixa/centroids.h include/curupixa/reduction.h include/curupixa/transforms.h include/curupixa/affine.h
  include/curupixa/bipartition.h
  include/curupixa/core.h include/curupixa/status.h include/curupixa/execution.h include/curupixa/ctmc.h include/curupixa/numerics.h include/curupixa/random_stream.h
  include/curupixa/svd.h include/curupixa/gaussian.h include/curupixa/regression.h include/curupixa/prob_distribution.h
  include/curupixa/empirical_statistics.h include/curupixa/char_vector.h include/curupixa/hashtable.h
  include/curupixa/hll.h include/curupixa/rolling_hash.h include/curupixa/suffix_tree.h
  include/curupixa/lowlevel_algorithms.h include/curupixa/file_compression.h include/curupixa/quickselect_quantile.h
  include/curupixa/empirical_frequency.h include/curupixa/minimiser_simplex.h include/curupixa/quasi_sequence.h
  include/curupixa/distance_matrix.h include/curupixa/distance_generator.h include/curupixa/assignment.h
  include/curupixa/graph.h include/curupixa/kmedoids.h include/curupixa/hdbscan.h include/curupixa/outliers.h
  include/curupixa/clustering_goptics.h include/curupixa/neighbours.h include/curupixa/diversity.h include/curupixa/partition.h include/curupixa/sketch.h include/curupixa/dendrogram.h)
if(CURUPIXA_BUILD_PHYLOGENETICS)
  list(APPEND curupixa_headers
    include/curupixa/curupixa.h include/curupixa/phylogenetics.h include/curupixa/gene_species.h
    include/curupixa/inference.h include/curupixa/tree_search.h
    include/curupixa/species_projection.h include/curupixa/paralog_quartets.h include/curupixa/gene_species_distances.h include/curupixa/quartet_distance.h
    include/curupixa/tanglegram.h include/curupixa/dtl.h include/curupixa/rooting.h include/curupixa/tree.h
    include/curupixa/index_arrangement.h include/curupixa/quasi_random.h
    include/curupixa/sequence_io.h include/curupixa/dna.h include/curupixa/minimum_evolution.h include/curupixa/kmerhash.h include/curupixa/sequence_hash.h include/curupixa/topology_distance.h
    include/curupixa/topology_randomise.h include/curupixa/alignment.h include/curupixa/nexus_common.h
    include/curupixa/gff3_format.h include/curupixa/parsimony.h include/curupixa/reconciliation.h
    include/curupixa/upgma.h include/curupixa/newick_space.h include/curupixa/splitset_distances.h
    include/curupixa/spr_distance.h include/curupixa/ancestry_index.h include/curupixa/taxon_map.h
    include/curupixa/character_data.h include/curupixa/character_analysis.h include/curupixa/substitution_model.h include/curupixa/sequence_models.h include/curupixa/site_models.h include/curupixa/length_grid.h
    include/curupixa/likelihood.h include/curupixa/continuous_traits.h include/curupixa/reconstruction.h
    include/curupixa/clock.h include/curupixa/molecular_clock.h include/curupixa/particle_weights.h
    include/curupixa/tip_correspondence.h include/curupixa/stochastic_mapping.h include/curupixa/sampling.h
    include/curupixa/tree_comparison.h include/curupixa/triplet_distance.h include/curupixa/phylogenetic_regression.h
    include/curupixa/trait_association.h include/curupixa/tree_prior.h include/curupixa/tree_lengths.h include/curupixa/taxon_scores.h
    include/curupixa/tree_summary.h include/curupixa/tree_representatives.h include/curupixa/treespace_rooting.h
    include/curupixa/tree_distribution.h include/curupixa/tree_edit.h include/curupixa/likelihood_session.h)
endif()
set(curupixa_global_headers
  include/curupixa/global/context_types.h include/curupixa/global/global_variable.h include/curupixa/global/lowlevel.h
  include/curupixa/global/maths_and_bits.h include/curupixa/global/hash_functions.h
  include/curupixa/global/random_number.h include/curupixa/global/random_number_generators.h)
# A component-limited installation still supports the all-available-components umbrella.
set(CURUPIXA_UMBRELLA_INCLUDES "#include \"core.h\"")
if(CURUPIXA_BUILD_PHYLOGENETICS)
  set(CURUPIXA_UMBRELLA_INCLUDES "#include \"phylogenetics.h\"")
endif()
if(CURUPIXA_BUILD_GENE_SPECIES)
  set(CURUPIXA_UMBRELLA_INCLUDES "#include \"gene_species.h\"")
endif()
if(CURUPIXA_BUILD_INFERENCE)
  set(CURUPIXA_UMBRELLA_INCLUDES "#include \"inference.h\"")
endif()
configure_file(cmake/umbrella.h.in include/curupixa/curupixa.h @ONLY)
list(REMOVE_ITEM curupixa_headers include/curupixa/curupixa.h)
list(APPEND curupixa_headers "${PROJECT_BINARY_DIR}/include/curupixa/curupixa.h")

if(NOT CURUPIXA_BUILD_GENE_SPECIES)
  list(REMOVE_ITEM curupixa_headers include/curupixa/gene_species.h include/curupixa/taxon_map.h
    include/curupixa/reconciliation.h
    include/curupixa/gene_species_distances.h include/curupixa/species_projection.h include/curupixa/paralog_quartets.h)
endif()
if(NOT CURUPIXA_BUILD_INFERENCE)
  list(REMOVE_ITEM curupixa_headers include/curupixa/inference.h
    include/curupixa/tree_search.h include/curupixa/tree_prior.h include/curupixa/molecular_clock.h
    include/curupixa/tree_distribution.h)
endif()

set(curupixa_libraries curupixa_core)
add_library(curupixa_core ${curupixa_core_sources})
add_library(curupixa::core ALIAS curupixa_core)
# Embedded builds (e.g. FetchContent) usually run without an install step.
if(CURUPIXA_INSTALL)
  set(curupixa_matrix_path "${CMAKE_INSTALL_FULL_DATADIR}/curupixa/matrices")
else()
  set(curupixa_matrix_path "${CMAKE_CURRENT_SOURCE_DIR}/matrices")
endif()
target_compile_definitions(curupixa_core PRIVATE CRPX_MATRIX_DIR="${curupixa_matrix_path}")
set_target_properties(curupixa_core PROPERTIES EXPORT_NAME core WINDOWS_EXPORT_ALL_SYMBOLS ON)
if(CURUPIXA_BUILD_PHYLOGENETICS)
  add_library(curupixa_runtime ${curupixa_runtime_sources})
  add_library(curupixa::runtime ALIAS curupixa_runtime)
  set_target_properties(curupixa_runtime PROPERTIES EXPORT_NAME runtime)
  target_link_libraries(curupixa_runtime PUBLIC curupixa_core)
  add_library(curupixa_phylogenetics ${curupixa_phylogenetics_sources})
  add_library(curupixa::phylogenetics ALIAS curupixa_phylogenetics)
  set_target_properties(curupixa_phylogenetics PROPERTIES EXPORT_NAME phylogenetics)
  target_link_libraries(curupixa_phylogenetics PUBLIC curupixa_core curupixa_runtime)
  list(APPEND curupixa_libraries curupixa_runtime curupixa_phylogenetics)
endif()
if(CURUPIXA_BUILD_GENE_SPECIES)
  add_library(curupixa_gene_species ${curupixa_gene_species_sources})
  add_library(curupixa::gene_species ALIAS curupixa_gene_species)
  set_target_properties(curupixa_gene_species PROPERTIES EXPORT_NAME gene_species)
  target_link_libraries(curupixa_gene_species PUBLIC curupixa_phylogenetics)
  list(APPEND curupixa_libraries curupixa_gene_species)
endif()
if(CURUPIXA_BUILD_INFERENCE)
  add_library(curupixa_inference ${curupixa_inference_sources})
  add_library(curupixa::inference ALIAS curupixa_inference)
  set_target_properties(curupixa_inference PROPERTIES EXPORT_NAME inference)
  target_link_libraries(curupixa_inference PUBLIC curupixa_gene_species)
  list(APPEND curupixa_libraries curupixa_inference)
endif()
add_library(curupixa INTERFACE)
add_library(curupixa::curupixa ALIAS curupixa)
list(GET curupixa_libraries -1 curupixa_top_library)
target_link_libraries(curupixa INTERFACE ${curupixa_top_library})
foreach(library IN LISTS curupixa_libraries)
  target_compile_features(${library} PUBLIC c_std_17)
  set_target_properties(${library} PROPERTIES C_EXTENSIONS OFF POSITION_INDEPENDENT_CODE ON
    VERSION ${PROJECT_VERSION} SOVERSION 0)
  if(library MATCHES "^curupixa_(phylogenetics|gene_species|inference)$")
    set_target_properties(${library} PROPERTIES SOVERSION 3)
  elseif(library STREQUAL "curupixa_runtime")
    set_target_properties(${library} PROPERTIES SOVERSION 2)
  endif()
  target_compile_definitions(${library} PRIVATE _DEFAULT_SOURCE)
  target_include_directories(${library} PRIVATE "${PROJECT_SOURCE_DIR}/src" "${PROJECT_SOURCE_DIR}/src/global")
  target_include_directories(${library} PUBLIC
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/include>
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/include/curupixa>
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include/curupixa>
    $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include/curupixa/global>
    $<BUILD_INTERFACE:${PROJECT_BINARY_DIR}/include/curupixa/global>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}/curupixa>)
endforeach()

if(UNIX)
  target_link_libraries(curupixa_core PUBLIC m)
endif()
set(CURUPIXA_PC_LIBS_PRIVATE "")
set(CURUPIXA_PC_CFLAGS "")
if(UNIX)
  string(APPEND CURUPIXA_PC_LIBS_PRIVATE " -lm")
endif()
if(CURUPIXA_ENABLE_OPENMP)
  find_package(OpenMP REQUIRED COMPONENTS C)
  target_compile_definitions(curupixa_core PRIVATE CRPX_ENABLE_OPENMP=1)
  target_link_libraries(curupixa_core PRIVATE $<BUILD_INTERFACE:OpenMP::OpenMP_C>)
  string(APPEND CURUPIXA_PC_LIBS_PRIVATE " ${OpenMP_C_FLAGS}")
endif()
if(CURUPIXA_ENABLE_ZLIB)
  find_package(ZLIB REQUIRED)
  set(HAVE_ZLIB 1)
  target_link_libraries(curupixa_core PRIVATE ZLIB::ZLIB)
  string(APPEND CURUPIXA_PC_LIBS_PRIVATE " -lz")
endif()
if(CURUPIXA_ENABLE_BZIP2)
  find_package(BZip2 REQUIRED)
  set(HAVE_BZIP2 1)
  target_link_libraries(curupixa_core PRIVATE BZip2::BZip2)
  string(APPEND CURUPIXA_PC_LIBS_PRIVATE " -lbz2")
endif()
if(CURUPIXA_ENABLE_ZSTD)
  find_package(PkgConfig REQUIRED)
  pkg_check_modules(ZSTD REQUIRED IMPORTED_TARGET libzstd>=1.4)
  set(HAVE_ZSTD 1)
  target_link_libraries(curupixa_core PRIVATE PkgConfig::ZSTD)
  string(APPEND CURUPIXA_PC_LIBS_PRIVATE " -lzstd")
endif()
if(CURUPIXA_ENABLE_LZMA)
  find_package(LibLZMA REQUIRED)
  set(HAVE_LZMA 1)
  # Optional liblzma entry points depend on version and codec build options.
  include(CheckSymbolExists)
  include(CMakePushCheckState)
  cmake_push_check_state(RESET)
  set(CMAKE_REQUIRED_LIBRARIES LibLZMA::LibLZMA)
  check_symbol_exists(lzma_stream_encoder_mt "lzma.h" HAVE_LZMA_STREAM_ENCODER_MT)
  check_symbol_exists(lzma_stream_encoder_mt_memusage "lzma.h" HAVE_LZMA_STREAM_ENCODER_MT_MEMUSAGE)
  check_symbol_exists(lzma_stream_decoder_mt "lzma.h" HAVE_LZMA_STREAM_DECODER_MT)
  cmake_pop_check_state()
  target_link_libraries(curupixa_core PRIVATE LibLZMA::LibLZMA)
  string(APPEND CURUPIXA_PC_LIBS_PRIVATE " -llzma")
endif()

foreach(feature SSE42 AVX2 RDRAND)
  if(CURUPIXA_ENABLE_${feature})
    if(feature STREQUAL "SSE42")
      set(feature_flags -msse4.2)
      set(HAVE_SSE 1)
    elseif(feature STREQUAL "AVX2")
      set(feature_flags -mavx2 -mfma)
      set(HAVE_AVX 1)
    else()
      set(feature_flags -mrdrnd)
      set(HAVE_RDRND 1)
    endif()
    foreach(flag IN LISTS feature_flags)
      string(MAKE_C_IDENTIFIER "${flag}" flag_identifier)
      check_c_compiler_flag("${flag}" "CURUPIXA_HAS_${flag_identifier}")
      if(NOT CURUPIXA_HAS_${flag_identifier})
        message(FATAL_ERROR "The selected compiler does not support ${flag}")
      endif()
      foreach(library IN LISTS curupixa_libraries)
        target_compile_options(${library} PRIVATE "${flag}")
      endforeach()
    endforeach()
  endif()
endforeach()

configure_file(cmake/config.h.in include/curupixa/global/config.h)

if(CURUPIXA_BUILD_TESTS)
  enable_testing()
  add_executable(test_numerics tests/test_numerics.c)
  target_link_libraries(test_numerics PRIVATE curupixa::core)
  if(MSVC)
    target_compile_options(test_numerics PRIVATE /UNDEBUG)
  else()
    target_compile_options(test_numerics PRIVATE -UNDEBUG)
  endif()
  add_test(NAME numerics COMMAND test_numerics)
  foreach(foundation_test regression centroids reduction transforms affine ctmc execution svd probability empirical_statistics dendrogram density_clustering neighbour_scores partition_scores outliers diversity suffix_index minimiser compression)
    add_executable(test_foundation_${foundation_test} tests/test_${foundation_test}.c)
    target_link_libraries(test_foundation_${foundation_test} PRIVATE curupixa::core)
    if(MSVC)
      target_compile_options(test_foundation_${foundation_test} PRIVATE /UNDEBUG)
    else()
      target_compile_options(test_foundation_${foundation_test} PRIVATE -UNDEBUG)
    endif()
    add_test(NAME foundation_${foundation_test} COMMAND test_foundation_${foundation_test})
  endforeach()
  if(CURUPIXA_ENABLE_OPENMP)
    target_link_libraries(test_foundation_execution PRIVATE OpenMP::OpenMP_C)
    set_tests_properties(foundation_execution PROPERTIES ENVIRONMENT "OMP_MAX_ACTIVE_LEVELS=2")
  endif()
  if(CURUPIXA_BUILD_PHYLOGENETICS)
  find_package(Threads REQUIRED)
  foreach(test_name tree_groups tree_lengths taxon_scores rooting core tree tree_edit rootedness tree_summary tree_representatives agreement_reference rootedness_phylo summary_review tree_distribution runtime concurrency statistics probability hashing rng_hash graph assignment kmedoids sequence_hash topology topology_proposal alignment
      gff3 phylogenetics svd clustering algorithms
      character_analysis substitution_model site_models length_grid sequence_models state_models likelihood likelihood_prepared likelihood_session continuous_traits reconstruction tree_extensions tree_allocation
      spr reconciliation quartet tanglegram dtl ccp inference tree_search paralog_quartets comparative tree_priors coalescent asr_sampling clocks)
    if(NOT CURUPIXA_BUILD_GENE_SPECIES AND test_name MATCHES "^(algorithms|phylogenetics|spr|reconciliation|paralog_quartets)$")
      continue()
    endif()
    if(NOT CURUPIXA_BUILD_INFERENCE AND test_name MATCHES "^(ccp|inference|tree_search|tree_priors|coalescent|clocks|tree_distribution|summary_review)$")
      continue()
    endif()
    add_executable(test_${test_name} tests/test_${test_name}.c)
    target_include_directories(test_${test_name} PRIVATE src src/global)
    set(test_library curupixa_phylogenetics)
    if(test_name MATCHES "^(algorithms|phylogenetics|spr|reconciliation|paralog_quartets)$")
      set(test_library curupixa_gene_species)
    elseif(test_name MATCHES "^(ccp|inference|tree_search|tree_priors|coalescent|clocks|tree_distribution|summary_review)$")
      set(test_library curupixa_inference)
    endif()
    target_link_libraries(test_${test_name} PRIVATE ${test_library} Threads::Threads)
    if(MSVC)
      target_compile_options(test_${test_name} PRIVATE /UNDEBUG)
    else()
      target_compile_options(test_${test_name} PRIVATE -UNDEBUG)
    endif()
    # Whole-program optimisation can inline calls past GNU ld --wrap instrumentation.
    if(test_name STREQUAL "likelihood_prepared" AND NOT CMAKE_INTERPROCEDURAL_OPTIMIZATION AND NOT BUILD_SHARED_LIBS AND CMAKE_SYSTEM_NAME STREQUAL "Linux"
        AND CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
      target_compile_definitions(test_${test_name} PRIVATE CRPX_TEST_ALLOCATION_WRAPPERS)
      target_link_options(test_${test_name} PRIVATE
        -Wl,--wrap=malloc -Wl,--wrap=calloc -Wl,--wrap=realloc
        -Wl,--wrap=crpx_character_data_map_tips -Wl,--wrap=crpx_tree_validate)
    endif()
    if(test_name STREQUAL "tree_edit" AND NOT CMAKE_INTERPROCEDURAL_OPTIMIZATION AND NOT BUILD_SHARED_LIBS AND CMAKE_SYSTEM_NAME STREQUAL "Linux"
        AND CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
      target_compile_definitions(test_${test_name} PRIVATE CRPX_TEST_EDIT_ALLOCATION_WRAPPERS)
      target_link_options(test_${test_name} PRIVATE
        -Wl,--wrap=malloc -Wl,--wrap=calloc -Wl,--wrap=realloc)
    endif()
    add_test(NAME ${test_name} COMMAND test_${test_name})
  endforeach()
  set_tests_properties(sequence_models PROPERTIES ENVIRONMENT "CURUPIXA_MATRIX_DIR=${CMAKE_CURRENT_SOURCE_DIR}/matrices")
  endif()
endif()

# Keep component dependencies discoverable after moving a shared installation.
if(APPLE)
  set_target_properties(${curupixa_libraries} PROPERTIES INSTALL_RPATH "@loader_path")
elseif(UNIX)
  set_target_properties(${curupixa_libraries} PROPERTIES INSTALL_RPATH "$ORIGIN")
endif()

if(CURUPIXA_INSTALL)
  install(FILES matrices/BLOSUM45 matrices/BLOSUM50 matrices/BLOSUM62 matrices/BLOSUM80 matrices/BLOSUM90
    matrices/PAM30 matrices/PAM70 matrices/PAM250 DESTINATION ${CMAKE_INSTALL_DATADIR}/curupixa/matrices)
  if(CURUPIXA_BUILD_PHYLOGENETICS)
    install(FILES
      matrices/JTT.dat matrices/DAYHOFF.dat matrices/VT.dat matrices/MTREV24.dat
      matrices/Q.PFAM.dat matrices/Q.PFAM_GB.dat matrices/Q.LG.dat matrices/Q.BIRD.dat
      matrices/Q.INSECT.dat matrices/Q.MAMMAL.dat matrices/Q.PLANT.dat matrices/Q.YEAST.dat
      DESTINATION ${CMAKE_INSTALL_DATADIR}/curupixa/matrices)
  endif()
  install(FILES LICENSE DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/curupixa)
  install(FILES
    LICENSES/Assignment-SciPy-BSD-3-Clause.txt
    LICENSES/Geohash-BSD-3-Clause.txt
    LICENSES/Wyhash-Unlicense.txt
    LICENSES/ntHash-MIT.txt
    LICENSES/Apache-2.0.txt
    LICENSES/Blackman-Vigna.txt
    LICENSES/Cephes-BSD-3-Clause.txt
    LICENSES/FastHash-MIT.txt
    LICENSES/HashProspector-Unlicense.txt
    LICENSES/MersenneTwister-BSD-3-Clause.txt
    LICENSES/PCG-MIT.txt
    LICENSES/RNG-hash-NOTICE.txt
    LICENSES/SciPy-BSD-3-Clause.txt
    LICENSES/SipHash-CC0.txt
    LICENSES/SuperFastHash-BSD-3-Clause.txt
    DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/curupixa)
  install(TARGETS curupixa ${curupixa_libraries} EXPORT curupixaTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  install(FILES ${curupixa_headers} DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/curupixa)
  install(FILES include/curupixa/global/hash_functions_generators.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/curupixa/global)
  if(CURUPIXA_BUILD_PHYLOGENETICS)
    install(FILES ${curupixa_global_headers}
      "${PROJECT_BINARY_DIR}/include/curupixa/global/config.h"
      DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/curupixa/global)
  endif()
  install(EXPORT curupixaTargets NAMESPACE curupixa::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/curupixa)
  configure_package_config_file(cmake/curupixaConfig.cmake.in
    "${PROJECT_BINARY_DIR}/curupixaConfig.cmake"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/curupixa)
  write_basic_package_version_file("${PROJECT_BINARY_DIR}/curupixaConfigVersion.cmake"
    VERSION ${PROJECT_VERSION} COMPATIBILITY SameMinorVersion)
  install(FILES "${PROJECT_BINARY_DIR}/curupixaConfig.cmake"
    "${PROJECT_BINARY_DIR}/curupixaConfigVersion.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/curupixa)
  if(IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}")
    set(prefix "${CMAKE_INSTALL_PREFIX}")
    set(libdir "${CMAKE_INSTALL_LIBDIR}")
  else()
    file(RELATIVE_PATH curupixa_pc_prefix_relative
      "${CMAKE_INSTALL_PREFIX}/${CMAKE_INSTALL_LIBDIR}/pkgconfig" "${CMAKE_INSTALL_PREFIX}")
    set(prefix "\${pcfiledir}/${curupixa_pc_prefix_relative}")
    set(libdir "\${prefix}/${CMAKE_INSTALL_LIBDIR}")
  endif()
  set(exec_prefix "\${prefix}")
  if(IS_ABSOLUTE "${CMAKE_INSTALL_INCLUDEDIR}")
    set(includedir "${CMAKE_INSTALL_INCLUDEDIR}")
  else()
    set(includedir "\${prefix}/${CMAKE_INSTALL_INCLUDEDIR}")
  endif()
  set(PACKAGE_VERSION "${PROJECT_VERSION}")
  set(CURUPIXA_PC_TOP curupixa-core)
  set(curupixa_pc_files curupixa-core.pc)
  configure_file(curupixa-core.pc.in curupixa-core.pc @ONLY)
  if(CURUPIXA_BUILD_PHYLOGENETICS)
    configure_file(curupixa-runtime.pc.in curupixa-runtime.pc @ONLY)
    configure_file(curupixa-phylogenetics.pc.in curupixa-phylogenetics.pc @ONLY)
    list(APPEND curupixa_pc_files curupixa-runtime.pc curupixa-phylogenetics.pc)
    set(CURUPIXA_PC_TOP curupixa-phylogenetics)
  endif()
  if(CURUPIXA_BUILD_GENE_SPECIES)
    configure_file(curupixa-gene-species.pc.in curupixa-gene-species.pc @ONLY)
    list(APPEND curupixa_pc_files curupixa-gene-species.pc)
    set(CURUPIXA_PC_TOP curupixa-gene-species)
  endif()
  if(CURUPIXA_BUILD_INFERENCE)
    configure_file(curupixa-inference.pc.in curupixa-inference.pc @ONLY)
    list(APPEND curupixa_pc_files curupixa-inference.pc)
    set(CURUPIXA_PC_TOP curupixa-inference)
  endif()
  configure_file(curupixa.pc.in curupixa.pc @ONLY)
  list(APPEND curupixa_pc_files curupixa.pc)
  if(IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}")
    # An absolute libdir stays fixed when --prefix changes. Record the actual
    # installation prefix for relative headers while preserving that libdir.
    configure_file(cmake/InstallPkgConfig.cmake.in InstallPkgConfig.cmake @ONLY)
    install(SCRIPT "${PROJECT_BINARY_DIR}/InstallPkgConfig.cmake")
  else()
    foreach(pc_file IN LISTS curupixa_pc_files)
      install(FILES "${PROJECT_BINARY_DIR}/${pc_file}" DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)
    endforeach()
  endif()
endif()
