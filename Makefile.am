# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT
# Distribute sources, documentation, metadata and attribution notices.
ACLOCAL_AMFLAGS = -I m4
SUBDIRS = src tests
matrixdir = $(datadir)/curupixa/matrices
dist_matrix_DATA = matrices/BLOSUM45 matrices/BLOSUM50 matrices/BLOSUM62 matrices/BLOSUM80 matrices/BLOSUM90 matrices/PAM30 matrices/PAM70 matrices/PAM250
if BUILD_PHYLOGENETICS
dist_matrix_DATA += matrices/JTT.dat matrices/DAYHOFF.dat matrices/VT.dat matrices/MTREV24.dat matrices/Q.PFAM.dat matrices/Q.PFAM_GB.dat matrices/Q.LG.dat matrices/Q.BIRD.dat matrices/Q.INSECT.dat matrices/Q.MAMMAL.dat matrices/Q.PLANT.dat matrices/Q.YEAST.dat
endif
pkgconfigdir = $(libdir)/pkgconfig
pkgconfig_DATA = curupixa.pc curupixa-core.pc
if BUILD_PHYLOGENETICS
pkgconfig_DATA += curupixa-runtime.pc curupixa-phylogenetics.pc
endif
if BUILD_GENE_SPECIES
pkgconfig_DATA += curupixa-gene-species.pc
endif
if BUILD_INFERENCE
pkgconfig_DATA += curupixa-inference.pc
endif
EXTRA_DIST = CMakeLists.txt cmake/config.h.in cmake/curupixaConfig.cmake.in cmake/InstallPkgConfig.cmake.in \
  .clang-format tools/format_c.py AGENTS.md cmake/umbrella.h.in tools/dependency_graph.py \
  $(wildcard docs/*.md) $(wildcard docs/*.svg) $(wildcard docs/*.csv) $(wildcard docs/*.html) $(wildcard docs/*.png) \
  curupixa.pc.in curupixa-core.pc.in curupixa-runtime.pc.in curupixa-phylogenetics.pc.in curupixa-gene-species.pc.in curupixa-inference.pc.in \
  tests/check_graph_clustering_reference.py tests/check_probability_reference.py examples/python_api.py examples/discrete_characters.c \
  examples/gene_species_distances.c examples/trait_analysis.c tests/check_headers.py

dist_pkgdata_DATA = LICENSE LICENSES/Assignment-SciPy-BSD-3-Clause.txt \
  LICENSES/Geohash-BSD-3-Clause.txt \
  LICENSES/Wyhash-Unlicense.txt \
  LICENSES/ntHash-MIT.txt \
  LICENSES/Apache-2.0.txt \
  LICENSES/Blackman-Vigna.txt \
  LICENSES/Cephes-BSD-3-Clause.txt \
  LICENSES/FastHash-MIT.txt \
  LICENSES/HashProspector-Unlicense.txt \
  LICENSES/MersenneTwister-BSD-3-Clause.txt \
  LICENSES/PCG-MIT.txt \
  LICENSES/RNG-hash-NOTICE.txt \
  LICENSES/SciPy-BSD-3-Clause.txt \
  LICENSES/SipHash-CC0.txt \
  LICENSES/SuperFastHash-BSD-3-Clause.txt
