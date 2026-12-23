# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT
# Build, test and install Curupixa's independent library components.
cmake_minimum_required(VERSION 3.16)
project(curupixa VERSION 0.4.0 LANGUAGES C)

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
option(CURUPIXA_ENABLE_OPENMP "Enable optional OpenMP compilation" OFF)
option(CURUPIXA_ENABLE_SSE42 "Require SSE4.2 on the target CPU" OFF)
option(CURUPIXA_ENABLE_AVX2 "Require AVX2 and FMA on the target CPU" OFF)
option(CURUPIXA_ENABLE_RDRAND "Require RDRAND on the target CPU" OFF)
option(CURUPIXA_ENABLE_ZLIB "Enable gzip file streams" OFF)
option(CURUPIXA_ENABLE_BZIP2 "Enable bzip2 file streams" OFF)
option(CURUPIXA_ENABLE_LZMA "Enable XZ file streams" OFF)
option(CURUPIXA_INSTALL "Generate installation rules" ${CURUPIXA_TOP_LEVEL})

set(curupixa_phylogenetics_sources
  src/index_arrangement.c
  src/quasi_random.c
  src/status.c
  src/tree.c
  src/rooting.c
  src/quartet_distance.c
  src/tanglegram.c
  src/dtl.c
  src/bipartition.c
  src/char_vector.c
  src/distance_matrix.c
  src/hashtable.c
  src/quickselect_quantile.c
  src/empirical_frequency.c
  src/file_compression.c
  src/alignment.c
  src/nexus_common.c
  src/gff3_format.c
  src/parsimony.c
  src/minimiser_simplex.c
  src/svd.c
  src/distance_generator.c
  src/clustering_goptics.c
  src/upgma.c
  src/newick_space.c
  src/assignment.c
  src/graph.c
  src/kmedoids.c
  src/hdbscan.c
  src/lowlevel_algorithms.c
  src/spr_distance.c
  src/ancestry_index.c
  src/splitset_distances.c
  src/character_data.c
  src/character_analysis.c
  src/substitution_model.c
  src/likelihood.c
  src/likelihood_kernel_internal.c
  src/continuous_traits.c
  src/reconstruction.c
  src/probability_sampling.c
  src/probability_extra.c
  src/probability_special_internal.c
  src/prob_distribution.c
  src/hll.c
  src/kmerhash.c
  src/rolling_hash.c
  src/sequence_hash.c
  src/suffix_tree.c
  src/topology_distance.c
  src/topology_randomise.c
  src/global/global_variable.c
  src/global/lowlevel.c
  src/global/maths_and_bits.c
  src/global/internal_random_constants.c
  src/global/hash_bytes.c
  src/global/hash_metro.c
  src/global/hash_functions_generators.c
  src/global/hash_functions.c
  src/global/random_number.c
  src/global/random_number_generators.c)
set(curupixa_gene_species_sources
  src/reconciliation.c src/reconciliation_dli.c src/taxon_map.c src/gene_species_distances.c src/paralog_quartets.c)
set(curupixa_inference_sources src/inference.c src/amalgamation.c src/tree_search.c)
set(curupixa_headers
  include/curupixa/curupixa.h include/curupixa/phylogenetics.h include/curupixa/gene_species.h include/curupixa/inference.h include/curupixa/amalgamation.h
  include/curupixa/tree_search.h include/curupixa/paralog_quartets.h include/curupixa/gene_species_distances.h include/curupixa/quartet_distance.h include/curupixa/tanglegram.h include/curupixa/dtl.h include/curupixa/status.h include/curupixa/rooting.h include/curupixa/tree.h include/curupixa/bipartition.h include/curupixa/char_vector.h
  include/curupixa/distance_matrix.h include/curupixa/hashtable.h include/curupixa/index_arrangement.h include/curupixa/quasi_random.h
  include/curupixa/quickselect_quantile.h include/curupixa/empirical_frequency.h include/curupixa/prob_distribution.h include/curupixa/file_compression.h
  include/curupixa/hll.h include/curupixa/kmerhash.h include/curupixa/rolling_hash.h include/curupixa/sequence_hash.h include/curupixa/suffix_tree.h
  include/curupixa/topology_distance.h include/curupixa/topology_randomise.h include/curupixa/alignment.h include/curupixa/nexus_common.h
  include/curupixa/gff3_format.h include/curupixa/parsimony.h include/curupixa/reconciliation.h include/curupixa/minimiser_simplex.h include/curupixa/svd.h
  include/curupixa/assignment.h include/curupixa/graph.h include/curupixa/kmedoids.h include/curupixa/hdbscan.h
  include/curupixa/distance_generator.h include/curupixa/clustering_goptics.h include/curupixa/upgma.h include/curupixa/newick_space.h include/curupixa/lowlevel_algorithms.h
  include/curupixa/splitset_distances.h include/curupixa/spr_distance.h include/curupixa/ancestry_index.h include/curupixa/taxon_map.h
  include/curupixa/character_data.h include/curupixa/character_analysis.h
  include/curupixa/substitution_model.h include/curupixa/likelihood.h include/curupixa/continuous_traits.h include/curupixa/reconstruction.h)
set(curupixa_global_headers
  include/curupixa/global/context_types.h include/curupixa/global/global_variable.h include/curupixa/global/lowlevel.h include/curupixa/global/maths_and_bits.h
  include/curupixa/global/hash_functions_generators.h
  include/curupixa/global/hash_functions.h include/curupixa/global/random_number.h include/curupixa/global/random_number_generators.h)

list(APPEND curupixa_phylogenetics_sources
  src/clock.c src/particle_weights.c src/tip_correspondence.c src/stochastic_mapping.c src/sampling.c src/quasi_sequence.c
  src/tree_comparison.c src/triplet_distance.c src/gaussian.c src/phylogenetic_regression.c src/trait_association.c)
list(APPEND curupixa_inference_sources src/tree_prior.c src/molecular_clock.c)
list(APPEND curupixa_headers
  include/curupixa/clock.h include/curupixa/molecular_clock.h include/curupixa/particle_weights.h include/curupixa/tip_correspondence.h include/curupixa/stochastic_mapping.h
  include/curupixa/sampling.h include/curupixa/quasi_sequence.h include/curupixa/tree_comparison.h
  include/curupixa/triplet_distance.h include/curupixa/gaussian.h include/curupixa/phylogenetic_regression.h include/curupixa/trait_association.h include/curupixa/tree_prior.h)

list(APPEND curupixa_phylogenetics_sources src/tree_lengths.c src/tree_summary.c src/tree_representatives.c src/treespace_rooting.c)
list(APPEND curupixa_headers include/curupixa/tree_lengths.h include/curupixa/tree_summary.h include/curupixa/tree_representatives.h include/curupixa/treespace_rooting.h include/curupixa/treespace_sampling.h)
list(APPEND curupixa_inference_sources src/treespace_sampling.c)

# The portable foundation has no tree or OS-context dependency. Runtime retains
# the historical logging/context API separately; numerical clients need only core.
set(curupixa_core_sources
  src/status.c src/numerics_qr.c src/numerics_svd.c src/random_stream.c src/svd.c
  src/prob_distribution.c src/probability_sampling.c src/probability_extra.c
  src/probability_special_internal.c src/gaussian.c src/empirical_statistics.c)
set(curupixa_runtime_sources
  src/global/global_variable.c src/global/lowlevel.c src/global/maths_and_bits.c
  src/global/internal_random_constants.c src/global/hash_bytes.c src/global/hash_metro.c
  src/global/hash_functions_generators.c src/global/hash_functions.c
  src/global/random_number.c src/global/random_number_generators.c)
list(REMOVE_ITEM curupixa_phylogenetics_sources ${curupixa_core_sources} ${curupixa_runtime_sources})
list(APPEND curupixa_headers include/curupixa/core.h include/curupixa/numerics.h include/curupixa/random_stream.h
  include/curupixa/empirical_statistics.h)
list(APPEND curupixa_headers include/curupixa/tree_edit.h include/curupixa/likelihood_session.h)
if(NOT CURUPIXA_BUILD_PHYLOGENETICS)
  # Install only interfaces provided by this build. No tree declarations or
  # context/OS headers are required by a foundation-only installation.
  set(curupixa_headers include/curupixa/core.h include/curupixa/status.h include/curupixa/numerics.h include/curupixa/random_stream.h
    include/curupixa/svd.h include/curupixa/gaussian.h include/curupixa/prob_distribution.h include/curupixa/empirical_statistics.h)
  set(curupixa_global_headers)
endif()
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
    include/curupixa/gene_species_distances.h include/curupixa/paralog_quartets.h)
endif()
if(NOT CURUPIXA_BUILD_INFERENCE)
  list(REMOVE_ITEM curupixa_headers include/curupixa/inference.h include/curupixa/amalgamation.h
    include/curupixa/tree_search.h include/curupixa/tree_prior.h include/curupixa/molecular_clock.h
    include/curupixa/treespace_sampling.h)
endif()

set(curupixa_libraries curupixa_core)
add_library(curupixa_core ${curupixa_core_sources})
add_library(curupixa::core ALIAS curupixa_core)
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
  if(library MATCHES "^curupixa_(runtime|phylogenetics|gene_species|inference)$")
    set_target_properties(${library} PROPERTIES SOVERSION 1)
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
if(CURUPIXA_ENABLE_OPENMP AND CURUPIXA_BUILD_PHYLOGENETICS)
  find_package(OpenMP REQUIRED COMPONENTS C)
  # Current implementation carries/synchronises its own state and calls no
  # OpenMP runtime API. Keep this compiler feature private to this build; an
  # installed C++ consumer should not need to enable the C compiler or OpenMP.
  target_link_libraries(curupixa_phylogenetics PRIVATE $<BUILD_INTERFACE:OpenMP::OpenMP_C>)
endif()
if(CURUPIXA_ENABLE_ZLIB AND CURUPIXA_BUILD_PHYLOGENETICS)
  find_package(ZLIB REQUIRED)
  set(HAVE_ZLIB 1)
  target_link_libraries(curupixa_phylogenetics PRIVATE ZLIB::ZLIB)
  string(APPEND CURUPIXA_PC_LIBS_PRIVATE " -lz")
endif()
if(CURUPIXA_ENABLE_BZIP2 AND CURUPIXA_BUILD_PHYLOGENETICS)
  find_package(BZip2 REQUIRED)
  set(HAVE_BZIP2 1)
  target_link_libraries(curupixa_phylogenetics PRIVATE BZip2::BZip2)
  string(APPEND CURUPIXA_PC_LIBS_PRIVATE " -lbz2")
endif()
if(CURUPIXA_ENABLE_LZMA AND CURUPIXA_BUILD_PHYLOGENETICS)
  find_package(LibLZMA REQUIRED)
  set(HAVE_LZMA 1)
  target_link_libraries(curupixa_phylogenetics PRIVATE LibLZMA::LibLZMA)
  string(APPEND CURUPIXA_PC_LIBS_PRIVATE " -llzma")
endif()

foreach(feature SSE42 AVX2 RDRAND)
  if(CURUPIXA_ENABLE_${feature} AND CURUPIXA_BUILD_PHYLOGENETICS)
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
      target_compile_options(curupixa_phylogenetics PRIVATE "${flag}")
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
  foreach(foundation_test svd probability empirical_statistics)
    add_executable(test_foundation_${foundation_test} tests/test_${foundation_test}.c)
    target_link_libraries(test_foundation_${foundation_test} PRIVATE curupixa::core)
    if(MSVC)
      target_compile_options(test_foundation_${foundation_test} PRIVATE /UNDEBUG)
    else()
      target_compile_options(test_foundation_${foundation_test} PRIVATE -UNDEBUG)
    endif()
    add_test(NAME foundation_${foundation_test} COMMAND test_foundation_${foundation_test})
  endforeach()
  if(CURUPIXA_BUILD_PHYLOGENETICS)
  find_package(Threads REQUIRED)
  foreach(test_name tree_lengths rooting core tree tree_edit rootedness tree_summary tree_representatives agreement_reference rootedness_phylo summary_review treespace_sampling runtime concurrency statistics probability hashing rng_hash graph assignment kmedoids density_clustering sequence_hash suffix_index topology topology_proposal alignment
      compression gff3 phylogenetics minimiser svd clustering algorithms
      character_analysis substitution_model likelihood likelihood_prepared likelihood_session continuous_traits reconstruction tree_extensions tree_allocation
      spr reconciliation quartet tanglegram dtl amalgamation inference tree_search paralog_quartets comparative tree_priors asr_sampling clocks)
    if(NOT CURUPIXA_BUILD_GENE_SPECIES AND test_name MATCHES "^(algorithms|phylogenetics|spr|reconciliation|paralog_quartets)$")
      continue()
    endif()
    if(NOT CURUPIXA_BUILD_INFERENCE AND test_name MATCHES "^(amalgamation|inference|tree_search|tree_priors|clocks|treespace_sampling|summary_review)$")
      continue()
    endif()
    add_executable(test_${test_name} tests/test_${test_name}.c)
    target_include_directories(test_${test_name} PRIVATE src src/global)
    set(test_library curupixa_phylogenetics)
    if(test_name MATCHES "^(algorithms|phylogenetics|spr|reconciliation|paralog_quartets)$")
      set(test_library curupixa_gene_species)
    elseif(test_name MATCHES "^(amalgamation|inference|tree_search|tree_priors|clocks|treespace_sampling|summary_review)$")
      set(test_library curupixa_inference)
    endif()
    target_link_libraries(test_${test_name} PRIVATE ${test_library} Threads::Threads)
    if(MSVC)
      target_compile_options(test_${test_name} PRIVATE /UNDEBUG)
    else()
      target_compile_options(test_${test_name} PRIVATE -UNDEBUG)
    endif()
    if(test_name STREQUAL "likelihood_prepared" AND NOT BUILD_SHARED_LIBS AND CMAKE_SYSTEM_NAME STREQUAL "Linux"
        AND CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
      target_compile_definitions(test_${test_name} PRIVATE CRPX_TEST_ALLOCATION_WRAPPERS)
      target_link_options(test_${test_name} PRIVATE
        -Wl,--wrap=malloc -Wl,--wrap=calloc -Wl,--wrap=realloc
        -Wl,--wrap=crpx_character_data_map_tips -Wl,--wrap=crpx_tree_validate)
    endif()
    if(test_name STREQUAL "tree_edit" AND NOT BUILD_SHARED_LIBS AND CMAKE_SYSTEM_NAME STREQUAL "Linux"
        AND CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
      target_compile_definitions(test_${test_name} PRIVATE CRPX_TEST_EDIT_ALLOCATION_WRAPPERS)
      target_link_options(test_${test_name} PRIVATE
        -Wl,--wrap=malloc -Wl,--wrap=calloc -Wl,--wrap=realloc)
    endif()
    add_test(NAME ${test_name} COMMAND test_${test_name})
  endforeach()
  endif()
endif()

# Keep component dependencies discoverable after moving a shared installation.
if(APPLE)
  set_target_properties(${curupixa_libraries} PROPERTIES INSTALL_RPATH "@loader_path")
elseif(UNIX)
  set_target_properties(${curupixa_libraries} PROPERTIES INSTALL_RPATH "$ORIGIN")
endif()

if(CURUPIXA_INSTALL)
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
