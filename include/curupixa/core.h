/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/*! \file core.h
   \brief Portable numerical foundation, independent of trees and runtime contexts.

   Include an individual header below when only one facility is needed. Link curupixa::core (pkg-config curupixa-core). The foundation owns
   QR, SVD, covariance/regression, explicit streams and probability primitives shared with Itauba. global/global_variable.h adds optional
   logging/runtime contexts; it requires curupixa::runtime and is not imported here. No API terminates the process. See docs/core.md
   for dimensions, layering and examples. */
#ifndef CURUPIXA_CORE_H
#define CURUPIXA_CORE_H
#include "status.h"
#include "numerics.h"
#include "random_stream.h"
#include "prob_distribution.h"
#include "svd.h"
#include "gaussian.h"
#include "empirical_statistics.h"
#endif
