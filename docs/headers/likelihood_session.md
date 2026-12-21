# `<curupixa/likelihood_session.h>`
Optional incremental pruning with proposal commit and rejection.

Include `<curupixa/likelihood_session.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood_session.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`likelihood.h`](likelihood.md) | Included automatically. |
| [`tree_edit.h`](tree_edit.md) | Included automatically. |
## Public functions
[`crpx_likelihood_session_commit()`](#crpx_likelihood_session_commit), [`crpx_likelihood_session_evaluate()`](#crpx_likelihood_session_evaluate), [`crpx_likelihood_session_free()`](#crpx_likelihood_session_free), [`crpx_likelihood_session_new()`](#crpx_likelihood_session_new), [`crpx_likelihood_session_options_init()`](#crpx_likelihood_session_options_init), [`crpx_likelihood_session_pending()`](#crpx_likelihood_session_pending), [`crpx_likelihood_session_recomputed_nodes()`](#crpx_likelihood_session_recomputed_nodes), [`crpx_likelihood_session_reject()`](#crpx_likelihood_session_reject), [`crpx_likelihood_session_storage_size()`](#crpx_likelihood_session_storage_size).
### crpx_likelihood_session_commit
Commit/reject the numerical trial and any supplied edit. No pending trial is a successful no-op. Failed trials cannot be committed. Full mode invalidates its single numerical bank on rejection. With edit=NULL, restoration of any untracked tree mutation belongs to the full-mode caller. A disabled edit has no undo journal: full-mode rejection closes it while retaining the current tree.

```c
crpx_status crpx_likelihood_session_commit (crpx_likelihood_session *session);
```
### crpx_likelihood_session_evaluate
First evaluation without an edit establishes an accepted baseline. Later calls prepare one pending trial. edit=NULL supports scalar/model/edge-array trials on the same tree. Incremental mode requires tracked tree revisions and rejects node-count/label edits. Rebuild after untracked mutation. Failed evaluations preserve output; incremental mode also preserves accepted numerical buffers. Reject a failed tracked trial to restore its tree. Models can be freed immediately after evaluation: transition values, never their pointer identity, are cached.

```c
crpx_status crpx_likelihood_session_evaluate (crpx_likelihood_session *session,
                                              const crpx_substitution_model *model,
                                              const crpx_likelihood_options *options,
                                              crpx_tree_edit *edit, double *log_likelihood);
```
### crpx_likelihood_session_free
```c
void crpx_likelihood_session_free (crpx_likelihood_session *session);
```
### crpx_likelihood_session_new
Borrow the canonical tree and retain immutable data. Models/options are borrowed only during evaluation. Incremental sessions retain partials regardless of retain_partials. Keep the tree and any pending edit alive until its trial is closed.

```c
crpx_status crpx_likelihood_session_new (crpx_tree *tree, const crpx_character_data *data,
                                         const crpx_likelihood_session_options *options,
                                         crpx_likelihood_session **out);
```
### crpx_likelihood_session_options_init
Initialise full recomputation mode. NULL constructor options select this default.

```c
void crpx_likelihood_session_options_init (crpx_likelihood_session_options *options);
```
### crpx_likelihood_session_pending
```c
bool crpx_likelihood_session_pending (const crpx_likelihood_session *session);
```
### crpx_likelihood_session_recomputed_nodes
Node partials recomputed per pattern in the last successful evaluation.

```c
size_t crpx_likelihood_session_recomputed_nodes (const crpx_likelihood_session *session);
```
### crpx_likelihood_session_reject
```c
crpx_status crpx_likelihood_session_reject (crpx_likelihood_session *session);
```
### crpx_likelihood_session_storage_size
```c
size_t crpx_likelihood_session_storage_size (const crpx_likelihood_session *session);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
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
/* Borrow the canonical tree and retain immutable data. Models/options are borrowed only during
   evaluation. Incremental sessions retain partials regardless of retain_partials. Keep the tree and any pending edit alive until its trial is closed. */
crpx_status crpx_likelihood_session_new (crpx_tree *tree, const crpx_character_data *data,
                                         const crpx_likelihood_session_options *options,
                                         crpx_likelihood_session **out);
void crpx_likelihood_session_free (crpx_likelihood_session *session);
size_t crpx_likelihood_session_storage_size (const crpx_likelihood_session *session);
bool crpx_likelihood_session_pending (const crpx_likelihood_session *session);
/* First evaluation without an edit establishes an accepted baseline. Later calls prepare one pending trial.
   edit=NULL supports scalar/model/edge-array trials on the same tree. Incremental mode requires
   tracked tree revisions and rejects node-count/label edits. Rebuild after untracked mutation. Failed evaluations preserve output; incremental mode also preserves
   accepted numerical buffers. Reject a failed tracked trial to restore its tree. Models can
   be freed immediately after evaluation: transition values, never their pointer identity, are cached. */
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
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
