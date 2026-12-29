/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/*! \file likelihood_session.h
 * \brief Optional incremental pruning with proposal commit and rejection.
 * Felsenstein (1981), doi:10.1007/BF01734359. One session per worker. */
#ifndef CURUPIXA_LIKELIHOOD_SESSION_H
#define CURUPIXA_LIKELIHOOD_SESSION_H
#include "likelihood.h"
#include "tree_edit.h"
#ifdef __cplusplus
extern "C" {
#endif
typedef struct crpx_likelihood_session crpx_likelihood_session;
typedef struct { bool enable_incremental; } crpx_likelihood_session_options;
/* Initialise full recomputation mode. NULL constructor options select this default. */
void crpx_likelihood_session_options_init (crpx_likelihood_session_options *options);
/* A session borrows a live tree until session destruction and retains a reference to the
   immutable observations. Model and option arguments are needed only during evaluation.
   Keep a pending edit alive until commit or rejection. Incremental sessions keep partials
   regardless of retain_partials. */
crpx_status crpx_likelihood_session_new (crpx_tree *tree, const crpx_character_data *data,
                                         const crpx_likelihood_session_options *options,
                                         crpx_likelihood_session **out);
void crpx_likelihood_session_free (crpx_likelihood_session *session);
/* Storage in bytes includes the session, traversal and numerical workspaces.
   The input tree, observations and shared transition tables are accounted for separately. */
size_t crpx_likelihood_session_storage_size (const crpx_likelihood_session *session);
/* True while a successful or failed trial awaits a decision. */
bool crpx_likelihood_session_has_pending_trial (const crpx_likelihood_session *session);
/* First evaluation without an edit establishes an accepted baseline. Later calls prepare one pending trial.
   edit=NULL supports scalar/model/edge-array trials on the same tree. Incremental mode requires
   tracked tree revisions and rejects node-count/label edits. Rebuild after untracked mutation. Failed evaluations preserve output; incremental mode also preserves
   accepted numerical buffers. Reject a failed tracked trial to restore its tree. Models can
   be freed immediately after evaluation. Generator kernels are compared by value.
   For tables, sessions retain the immutable transition storage while in use. Reusing
   the same table lets the session compare selected grid entries and coefficients.
   Replacing it invalidates all nodes even if its values coincide. */
crpx_status crpx_likelihood_session_evaluate (crpx_likelihood_session *session,
                                              const crpx_substitution_model *model,
                                              const crpx_likelihood_options *options,
                                              crpx_tree_edit *edit, double *log_likelihood);
/* Commit/reject the numerical trial and any supplied edit. No pending trial is a successful no-op.
   Failed trials cannot be committed. Full mode invalidates its single numerical bank on rejection.
   With edit=NULL, restoration of any untracked tree mutation belongs to the full-mode caller.
   A disabled edit has no undo journal: full-mode rejection closes it while retaining the current tree. */
crpx_status crpx_likelihood_session_commit (crpx_likelihood_session *session);
crpx_status crpx_likelihood_session_reject (crpx_likelihood_session *session);
/* Node partials recomputed per pattern in the last successful evaluation. */
size_t crpx_likelihood_session_recomputed_nodes (const crpx_likelihood_session *session);

/* Earlier API names remain available for existing clients. See docs/api-migration.csv. */
bool crpx_likelihood_session_pending (const crpx_likelihood_session *session);

#ifdef __cplusplus
}
#endif
#endif
