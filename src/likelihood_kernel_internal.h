/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 * Private shared log-space transition kernels. */
/*! \file likelihood_kernel_internal.h
   \brief Internal transition and projection calculations shared by likelihood and ancestral reconstruction. */
#ifndef CURUPIXA_LIKELIHOOD_KERNEL_INTERNAL_H
#define CURUPIXA_LIKELIHOOD_KERNEL_INTERNAL_H
#include "substitution_model_internal.h"
#include "reconstruction.h"
typedef struct {
  double loss, factor, matrix[16];
  const double *dense; /* Workspace log transitions or a borrowed ordinary grid matrix. */
  double time;
  crpx_branch_mode mode;
} crpx_log_kernel;
double crpx_private_likelihood_log_add (double a, double b);
crpx_status crpx_private_likelihood_prepare_kernel (const crpx_substitution_model *model, double parameter,
                                                    crpx_branch_mode mode, crpx_log_kernel *kernel, double *dense);
crpx_status crpx_private_likelihood_project (const crpx_substitution_model *model, const crpx_log_kernel *kernel,
                                             const double *child, const double *log_pi, double *out);
/* Analytic models use reversibility; general rates use a direct transpose. scratch and out each contain states entries and must not overlap
   input or each other. Computes P^T times a parent message. */
crpx_status crpx_private_likelihood_project_transpose (const crpx_substitution_model *model,
                                                       const crpx_log_kernel *kernel, const double *parent,
                                                       const double *log_pi, double *scratch, double *out);
struct crpx_likelihood_workspace;
const crpx_log_kernel *crpx_private_likelihood_kernels (const struct crpx_likelihood_workspace *workspace);
double crpx_private_likelihood_log_transition (const crpx_substitution_model *model, const crpx_log_kernel *kernel,
                                               size_t parent, size_t child);
void crpx_private_likelihood_project_max (const crpx_substitution_model *model, const crpx_log_kernel *kernel,
                                          const double *child, double *out);
static inline const crpx_substitution_model *
crpx_branch_model_at (const crpx_branch_models *models, size_t node)
{ return models->by_node && models->by_node[node] ? models->by_node[node] : models->baseline; }
/* With sample=true, sum over child states and draw them conditional on the chosen
   parent. Otherwise retain the largest contribution for joint reconstruction. */
crpx_status crpx_private_likelihood_evaluate_joint (const crpx_tree *tree, const crpx_character_data *data,
                                                    const crpx_branch_models *models,
                                                    const crpx_likelihood_options *options,
                                                    crpx_likelihood_workspace *workspace, bool sample, double *score);
/* A mixture needs the marginal probabilities and a log likelihood per pattern to
   weight them. A single model uses the same traversal with component_logs=NULL. */
crpx_status crpx_private_reconstruct_component (const crpx_tree *tree, const crpx_character_data *data,
                                                const crpx_substitution_model *model,
                                                const crpx_likelihood_options *options,
                                                crpx_reconstruction_workspace *workspace,
                                                crpx_likelihood_reconstruction **out, double *component_logs);
#endif
