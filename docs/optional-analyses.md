# Optional state for repeated phylogenetic analyses

Edit journals, incremental likelihood sessions, pruning traces and NEXUS metadata are selected by the calling program. Existing entry points retain their defaults. The APIs belong to the phylogenetics component in ordinary static and shared builds. Each mutable handle belongs to one worker. Read-only inputs can be shared according to their ownership contracts. [Library organisation](library-architecture.md) · [Source map](source-map.md)

| Facility | Default | State selected by the caller |
| --- | --- | --- |
| Tree edits | Ordinary mutators retain their existing interfaces. `crpx_tree_edit_new(false, ...)` creates a forward-only handle. | An enabled handle journals changed nodes for rollback and inspection. |
| Likelihood sessions | Initialised or null session options select full recomputation. | `enable_incremental=true` retains accepted/trial partials and refreshes the affected dependency closure. |
| SPR pruning trace | A new workspace has recording disabled. | Recording retains original taxon indices for each pruning round. |
| Alignment metadata | Existing readers pass zero flags and ignore `CHARSET` declarations. | Flags select captured intervals or historical `MISSING=-` compatibility. |

## Exclusive reversible tree edits

Create a separate `crpx_tree_edit` and pass `true` to enable journaling. `begin()` borrows the tree exclusively. Use edit wrappers to change connectivity, labels or lengths, then commit or roll back. IDs stay stable, and the caller keeps the tree alive while its handle is bound. Direct tree mutators reject an actively edited tree, so mutations follow the selected policy. [Tree edit interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_edit.h)

```c
#include <curupixa/tree_edit.h>

int main(void)
{
  crpx_tree *tree = NULL;
  crpx_tree_edit *edit = NULL;
  crpx_status status = crpx_tree_from_newick("((A:0.1,B:0.2):0.3,C:0.4);", &tree, NULL);
  if (status == CRPX_OK) status = crpx_tree_edit_new(true, &edit);
  if (status == CRPX_OK) status = crpx_tree_edit_begin(edit, tree);
  if (status == CRPX_OK) {
    crpx_node_id child = crpx_tree_first_child(tree, crpx_tree_root(tree));
    status = crpx_tree_edit_set_branch_length(edit, child, 0.75);
  }
  if (status == CRPX_OK) status = crpx_tree_edit_rollback(edit);
  crpx_tree_edit_free(edit);
  crpx_tree_free(tree);
  return status == CRPX_OK ? 0 : 1;
}
```

The journal saves original values once per changed node. `reserve()` prepares capacity before a proposal. Commit and rollback allocate nothing. Some mutators also use transient validation or rooting scratch. A disabled handle allocates its handle alone and supports forward edits and commit. Rollback and change inspection return `CRPX_ERROR_UNSUPPORTED`. Freeing an active enabled handle rolls back, while freeing an active disabled handle commits.

| Functions | Contract |
| --- | --- |
| `crpx_tree_edit_new()`, `crpx_tree_edit_free()` | Own edit state. Construction clears the output pointer on failure. |
| `crpx_tree_edit_enabled()`, `crpx_tree_edit_is_active()`, `crpx_tree_edit_tree()` | Inspect policy, transaction state and borrowed tree. |
| `crpx_tree_edit_storage_size()`, `crpx_tree_edit_reserve()` | Report retained bytes or reserve distinct changed-node capacity. |
| `crpx_tree_edit_begin()`, `crpx_tree_edit_commit()`, `crpx_tree_edit_rollback()` | Open and finish an edit. Revisions advance through rollback so numerical consumers detect the change. |
| `crpx_tree_edit_changes()` | Borrow conservative change categories and node IDs relative to the baseline. |
| `crpx_tree_edit_add_node()`, `crpx_tree_edit_set_label()`, `crpx_tree_edit_set_branch_length()`, `crpx_tree_edit_clear_branch_length()` | Apply metadata and size changes under the selected policy. |
| `crpx_tree_edit_reparent()`, `crpx_tree_edit_reroot()`, `crpx_tree_edit_reroot_edge()`, `crpx_tree_edit_swap_subtrees()`, `crpx_tree_edit_spr()` | Apply the corresponding tree operation with checked undo registration. |
| `crpx_tree_edit_rewire()`, `crpx_tree_edit_replace_topology()` | Replace fixed-node relationships using link records or separate adjacency arrays. Leaf IDs and node metadata are retained. Full validation uses transient linear scratch, and the journal stores changed triples. |

A `crpx_tree_edit_record` borrows its node list until the next mutation, reserve, begin or free. Categories distinguish topology, length, label, root and node-count changes. A rollback record may mention an added node beyond the restored node count. Interpret that entry through its node-count category and `rolled_back` flag.

## Accepted and trial likelihoods

A `crpx_likelihood_session` borrows a live canonical tree and retains immutable character data. Model and branch options are borrowed only during evaluation. The first successful evaluation establishes an accepted baseline. Later evaluations create one pending trial, which the caller commits or rejects before another trial. Passing an active edit connects numerical acceptance to that tree transaction. [Session interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood_session.h)

```c
/* tree, data and model are valid inputs. edit is an enabled edit handle. */
crpx_likelihood_session_options options;
crpx_likelihood_session_options_init(&options);
options.enable_incremental = true;
crpx_likelihood_session *session = NULL;
crpx_status status = crpx_likelihood_session_new(tree, data, &options, &session);
double baseline = 0.0, trial = 0.0;
if (status == CRPX_OK)
  status = crpx_likelihood_session_evaluate(session, model, NULL, NULL, &baseline);
if (status == CRPX_OK) status = crpx_tree_edit_begin(edit, tree);
if (status == CRPX_OK) {
  crpx_node_id child = crpx_tree_first_child(tree, crpx_tree_root(tree));
  status = crpx_tree_edit_set_branch_length(edit, child, 0.75);
}
if (status == CRPX_OK)
  status = crpx_likelihood_session_evaluate(session, model, NULL, edit, &trial);
/* Reject the numerical trial and its tree edit. */
if (session) crpx_likelihood_session_reject(session);
if (crpx_tree_edit_is_active(edit)) crpx_tree_edit_rollback(edit);
crpx_likelihood_session_free(session);
```

Enabled sessions retain accepted and trial numerical banks and reuse the existing scaled pruning and transition kernels. The evaluator refreshes the dependency closure affected by edges, model parameters and the edit record. `recomputed_nodes()` reports the node-partial work per pattern for the last successful evaluation. Broad changes can still require full-tree work. Retained partial storage scales with patterns, nodes and states. [Likelihood design](likelihood-design.md) · [Felsenstein (1981)](https://doi.org/10.1007/BF01734359)

With $P$ patterns, $N$ nodes and $S$ states, the two partial banks require $O(PNS)$ storage. Relationship/kernel validation still visits $O(N)$ nodes. Dirty-node contractions visit the affected closure for each pattern, with state-alphabet costs set by the numerical kernel. Incoming-kernel or sibling-link changes can conservatively invalidate extra nodes. Default full-mode construction uses one ordinary workspace and allocates its optional node arrays, traversal, tip map and second bank only when incremental mode is enabled.

Incremental mode requires tracked tree revisions and rejects node-count and label edits. Full mode invalidates its single numerical bank on rejection. With no supplied edit, the full-mode caller restores any untracked tree mutation. Failed evaluations preserve the scalar output. Incremental mode also preserves accepted numerical buffers; full mode uses one workspace whose contents may be overwritten. Reject a failed tracked trial to restore its tree. Failed trials cannot be committed. Models can be freed after evaluation because the cached state stores transition values.

| Functions | Contract |
| --- | --- |
| `crpx_likelihood_session_options_init()` | Initialise full-recomputation defaults. |
| `crpx_likelihood_session_new()`, `crpx_likelihood_session_free()` | Own session state, retain data and borrow the tree. Keep pending edits alive until the trial closes. |
| `crpx_likelihood_session_storage_size()`, `crpx_likelihood_session_pending()` | Inspect retained bytes and pending state. |
| `crpx_likelihood_session_evaluate()` | Establish a baseline or prepare a trial with the current model, branch options and optional edit. |
| `crpx_likelihood_session_commit()`, `crpx_likelihood_session_reject()` | Finish the numerical trial and any supplied edit. Either is a successful no-op without a pending trial. |
| `crpx_likelihood_session_recomputed_nodes()` | Report node partials recomputed per pattern. |

The session evaluates the supplied tree and observation/branch model. Applications define proposal probabilities, prior terms and acceptance rules. The existing prepared-binding interface continues to own its immutable snapshot. [Branch-model interpretation](character-analysis.md) · [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97)

## Proposal representations and exact reverse accounting

The additive `crpx_tree_proposal_*` interfaces work through an active tree edit. The four kinds select rooted or anchored-unrooted NNI/SPR. They require absent branch lengths, including the root stem. Existing `crpx_tree_random_*` functions retain their sampling laws and random-word sequences. [Proposal interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_randomise.h)

| Functions | Contract |
| --- | --- |
| `crpx_tree_proposal_workspace_new()`, `crpx_tree_proposal_workspace_free()`, `crpx_tree_proposal_workspace_storage_size()` | Own and inspect worker-local candidate storage. |
| `crpx_tree_proposal_candidates()` | Enumerate first IDs with `first=CRPX_NODE_NONE`, or legal second IDs for one first ID. Borrowed ascending arrays expire on the next workspace call. |
| `crpx_tree_proposal_apply()` | Apply one eligible representation through the edit and report its inverse and forward/reverse probabilities. Failure preserves the tree and information output. |
| `crpx_tree_proposal_random()` | Choose first and second uniformly with bounded rejection draws from the supplied stream. Empty neighbourhoods return `NOT_FOUND` before consuming a word. |

The reported probabilities apply to the selected auxiliary representation. Several descriptors can produce the same topology. The inverse representation defines a bijection, so an augmented Metropolis step uses `log_reverse-log_forward` together with the log target ratio. Marginal topology probabilities would sum over all descriptors yielding that topology. The caller commits or rolls back the edit after its acceptance decision. Enumeration uses linear retained storage and includes linear topology validation. [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97) · [Green (1995)](https://doi.org/10.1093/biomet/82.4.711)

Unrooted descriptors orient edges away from an explicit leaf anchor. A real trifurcating root can occupy any location. An artificial binary root is supported when the anchor is one of its children. Labels remain attached to stable vertex IDs. Applications reassess internal annotations whose meaning depends on the topology after a rearrangement. [Tree conventions](tree-design.md)

### A seven-tip NNI balance example

Consider `(a,(b,c),(d,(e,(f,g))));` with anchor `a`. Around its central edge, write the four branches as `A=(b,c)`, `B=a`, `C=(e,(f,g))` and `D=d`. The rearrangement `AB|CD` to `AC|BD` has four eligible descriptions. With 11 first choices, the forward second-choice counts are `(2,4,4,4)` and the reverse counts are `(4,2,6,2)`. Summing these representations gives marginal probabilities `5/44` and `17/132`, with reverse/forward ratio `17/15`.

A zero proposal correction therefore fails for this selection law. The new API reports the chosen representation's log probabilities and inverse descriptor. The application uses `log_reverse-log_forward` for that augmented proposal. The ratio `17/15` describes the summed topology pair in this example. It need not equal one selected descriptor's ratio. Tests enumerate and sum all descriptors independently to check the distinction. [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97) · [Green (1995)](https://doi.org/10.1093/biomet/82.4.711)

The biomc2 integration applies this correction to its inner NNI Metropolis step while retaining its candidate draws. Compound birth/death initial proposals retain their historical selection and separate proposal accounting. Those terms require their own derivation and validation. The existing Curupixa `random_*` functions continue to use their established laws.

## Original taxa in approximate SPR pruning

Enable `crpx_spr_workspace_set_record_pruned_taxa(workspace, true)` before a comparison to retain its history. Traces follow original taxa through collapsed groups and reduced bit positions. Returned indices use the input splitset bit order or the first tree's leaf-node order. [SPR interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/spr_distance.h) · [Distance conventions](cladistic-distances.md)

| Functions | Contract |
| --- | --- |
| `crpx_spr_workspace_set_record_pruned_taxa()` | Enable lazy allocation or disable recording and release its arrays. Clear preserves the setting. |
| `crpx_spr_workspace_prune_count()` | Return available rounds after a successful recorded comparison. |
| `crpx_spr_workspace_pruned_taxa()` | Borrow original indices for one zero-based round. An unavailable round returns `NULL` and zero count. |
| `crpx_spr_compare_packed()` | Compare packed split arrays in a shared taxon-bit order through the selected RF, historical Hdist or approximate dSPR measure. |

Recording adds linear storage in taxa and retains each original taxon at most once per trace. Consume borrowed views before the next comparison, setting change, clear or free. Scalar results use the same algorithm with recording enabled or disabled. The greedy estimate and trace depend on input order and assignment ties and describe one reconstruction. [Algorithm provenance](references.md#split-distances-and-all-root-reconciliation)

The packed measure `CRPX_SPR_COMPARE_DSPR` follows Curupixa's existing heuristic policy. `CRPX_SPR_COMPARE_DSPR_BIOMC2` explicitly preserves biomc2's cherry-collapse order, split restriction and cached assignment convention while sharing the implementation. A zero-taxon compatibility round can contribute to that policy's scalar count and is omitted from the taxon trace. The trace-round count therefore need not equal the reported dSPR count. RF and Hdist retain their declared units and padding conventions.

## NEXUS metadata and compatibility flags

The `_with_options()` readers take an explicit mask. Zero selects the existing policy. `CRPX_ALIGNMENT_CAPTURE_CHARSETS` retains contiguous intervals from `SETS` or `ASSUMPTIONS` blocks in file order. `CRPX_ALIGNMENT_ALLOW_MISSING_GAP` accepts historical `MISSING=-` input. Combine flags when both behaviours are needed. Unsupported disjoint or stepped intervals return `CRPX_ERROR_UNSUPPORTED`, while malformed coordinates return `CRPX_ERROR_PARSE`. [Alignment interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/alignment.h)

```c
#include <curupixa/alignment.h>

int main(void)
{
  const char *text = "#NEXUS\nBEGIN DATA;\nDIMENSIONS NTAX=2 NCHAR=4;\n"
                     "FORMAT DATATYPE=DNA;\nMATRIX\na ACGT\nb TGCA\n;\nEND;\n"
                     "BEGIN SETS;\nCHARSET first = 1-2;\nEND;\n";
  crpx_alignment *alignment = NULL;
  crpx_status status = crpx_alignment_from_text_with_options(
    text, true, CRPX_ALIGNMENT_CAPTURE_CHARSETS, &alignment);
  if (status == CRPX_OK && crpx_alignment_charset_count(alignment)) {
    const char *name = NULL;
    size_t start = 0, end = 0;
    status = crpx_alignment_charset(alignment, 0, &name, &start, &end);
  }
  crpx_alignment_free(alignment);
  return status == CRPX_OK ? 0 : 1;
}
```

| Functions | Contract |
| --- | --- |
| `crpx_alignment_from_text_with_options()`, `crpx_alignment_read_with_options()` | Select capture and missing/gap compatibility. Unknown flags return `CRPX_ERROR_INVALID_ARGUMENT`. |
| `crpx_alignment_charset_count()` | Count declarations, with zero for a null alignment or disabled capture. |
| `crpx_alignment_charset()` | Borrow a name and zero-based half-open `[start,end)` interval. Output pointers are required and stay unchanged on failure. A single site has `end=start+1`. |

The example retains `first` with `[0,2)`, corresponding to NEXUS's inclusive one-based sites 1–2. Coordinates index original sites even when equal columns share a compact pattern. Names and intervals last until the alignment is freed. Capture preserves sequence data, pattern ordering and DNA ambiguity masks. [NEXUS, Maddison, Swofford and Maddison (1997)](https://doi.org/10.1093/sysbio/46.4.590)
