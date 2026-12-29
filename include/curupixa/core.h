/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/*! \file core.h
   \brief Portable general-purpose algorithms for C17 clients.

   Link curupixa::core (pkg-config curupixa-core). The individual headers below
   specify ownership and errors. See docs/core.md for usage and examples. */
#ifndef CURUPIXA_CORE_H
#define CURUPIXA_CORE_H
#include "status.h"
#include "execution.h"
#include "ctmc.h"
#include "numerics.h"
#include "random_stream.h"
#include "prob_distribution.h"
#include "svd.h"
#include "gaussian.h"
#include "regression.h"
#include "empirical_statistics.h"
#include "outliers.h"
#include "global/hash_functions_generators.h"
#include "char_vector.h"
#include "bipartition.h"
#include "hashtable.h"
#include "hll.h"
#include "rolling_hash.h"
#include "suffix_tree.h"
#include "lowlevel_algorithms.h"
#include "file_compression.h"
#include "quickselect_quantile.h"
#include "empirical_frequency.h"
#include "minimiser_simplex.h"
#include "quasi_sequence.h"
#include "distance_matrix.h"
#include "distance_generator.h"
#include "assignment.h"
#include "graph.h"
#include "kmedoids.h"
#include "hdbscan.h"
#include "clustering_goptics.h"
#include "dendrogram.h"
#include "sketch.h"
#include "partition.h"
#include "centroids.h"
#include "reduction.h"
#include "transforms.h"
#include "affine.h"
#include "neighbours.h"
#include "diversity.h"
#endif
