# Sampling, tree moves and trial likelihoods

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

Use a constructor for a new tree, an edit for a reversible change, or a proposal when you need a forward and reverse probability. [Tree search](inference.md#independent-optimisation-and-acceptance) minimises a supplied objective.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Draw indices or construct trees](#a-common-random-source) | [sampling.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sampling.h) | `crpx_sample_log_weights()`, `crpx_tree_from_parents()`, `crpx_tree_from_binary_history()` |
| [Resolve and insert](#constructing-trees-and-resolving-constraints) | [sampling.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sampling.h) | `crpx_tree_resolve_random()`, `crpx_tree_insert_tip()` |
| [Generate and rearrange](#random-topologies) | [topology_randomise.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_randomise.h), [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_random_binary()`, `crpx_tree_random_nni()`, `crpx_tree_random_spr()` |
| [Propose NNI or SPR](#proposal-representations-and-exact-reverse-accounting) | [topology_randomise.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_randomise.h) | `crpx_tree_proposal_candidates()`, `crpx_tree_proposal_random()` |
| [Undo edits](#exclusive-reversible-tree-edits) | [tree_edit.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_edit.h) | `crpx_tree_edit_begin()`, `crpx_tree_edit_rollback()` |
| [Reuse partials](#accepted-and-trial-likelihoods) | [likelihood_session.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood_session.h) | `crpx_likelihood_session_new()`, `crpx_likelihood_session_evaluate()` |

## A common random source

Samplers in `sampling.h` take a `crpx_uniform_function` callback and its `void *state`. The callback must return a finite value in [0,1). You can pass a Curupixa random stream or your own generator; its state determines reproducibility. Each mutable stream belongs to one concurrent calculation. Invalid draws return an error. A failed operation may have consumed draws, so retrying does not restore the random stream.

`crpx_sample_log_weights()` samples a categorical outcome from log weights without underflowing their common scale. `crpx_sample_permutation()` fills an index permutation for shuffling observations. Both are available without linking inference. Constructors copy labels and return an owned tree through `out`; free it with `crpx_tree_free()`.

## Constructing trees and resolving constraints

`crpx_tree_from_parents()` constructs a tree in linear time from a parent array, optional labels and optional lengths. Input node indices can be in any order. `crpx_tree_from_binary_history()` accepts a merge history and optional node ages; it derives each incoming length from the age difference. Neither constructor assigns a biological model. Returned node IDs need not match input indices.

`crpx_tree_resolve_random()` resolves every multifurcation uniformly over its labelled rooted binary resolutions. It retains each original clade, label and incoming length; new edges have length zero. Each resolution is uniform conditional on the supplied clades. The implementation inserts edges in arrays, then constructs the tree once, avoiding repeated edits to a wide polytomy. Unary vertices survive in the lower interface.

The inference interface `crpx_tree_resolution_sample()` uses this constructor and rejects unary constraints. Its matching `crpx_tree_resolution_log_density()` evaluates the topology probability: a node with d children contributes `-log((2d-3)!!)`. A candidate violating a constraint has log probability minus infinity. Explicit tip arrays identify the correspondence. These probabilities assign no prior to new branch lengths.

For a degree-$d$ unrooted storage-root polytomy there are $(2d-5)!!$ distinct binary resolutions. Local rooted resolution generates each with the same $2d-3$ artificial-root multiplicity. The matching construction density uses that unrooted count at the storage root and the rooted $(2d-3)!!$ count at other polytomies. Rooted constraints use the rooted count everywhere; compatibility is checked as clades or splits according to logical rootedness. The explicit count explains why an implementation can resolve storage children without treating its root as a biological ancestor.

`crpx_tree_insert_tip()` inserts a tip into a supplied edge or above the root, retaining old path lengths when splitting an edge. It is a deterministic operation, and therefore defines no proposal distribution. The input tree is unchanged, but returned node IDs can differ. The output root retains the stem annotation. Online algorithms must include the chosen edge, new lengths and split-coordinate Jacobian in their proposal probability; phyloSMC provides one such implementation.

Inserting above the root requires a rooted input. Insertion within an edge preserves the input interpretation. The [resolution density](priors.md#constraint-resolutions) uses the same clade and split counts.

## Random topologies

`crpx_tree_random_binary()` repeatedly merges a uniformly chosen active pair and returns a rooted history. Labelled topologies can have different probabilities. For a uniform prior on rooted binary topologies use [PDA](priors.md#tree-priors). The topology routines consume random 64-bit words, whereas `sampling.h` accepts uniform doubles.

```c
#include <curupixa/phylogenetics.h>

static uint64_t random_word (void *state)
{
  return crpx_rng_stream_next (state);  /* Each worker advances its own stream. */
}

crpx_status random_gene_tree (crpx_rng_stream *stream, crpx_tree **out)
{
  const char *labels[] = {"A", "B", "C", "D"};
  /* The tree copies the labels. Free it with crpx_tree_free(). */
  return crpx_tree_random_binary (4, labels, random_word, stream, out);
}
```

Subtree exchange, rooted binary NNI and rooted binary SPR preserve node IDs. SPR reuses the pruned node's binary parent. The explicit `graft_fraction` splits the target edge; suppressing the previous parent adds its two retained path lengths. Missing lengths propagate as missing. A graft above the root gives the edge to the old root length zero and transfers the stem to the new root. These rules preserve distances among the retained leaves. Internal support labels remain attached to their node IDs and require reassessment after rearrangement.

On rooted trees, random NNI selects an eligible internal edge uniformly. Random SPR selects a legal prune node uniformly and then a legal target conditional on that prune. Clear the logical flag with `crpx_tree_unroot()` before requesting unrooted moves.

Unrooted random NNI/SPR convenience functions use the transactional directed-edge kernels and require topology-only inputs: a general branch-length transport law for unrooted SPR is not silently supplied. Unsupported lengths return a diagnostic and leave the tree unchanged. `crpx_tree_nni()` is a specific local node exchange; it does not enumerate a complete unrooted neighbourhood by itself.

## Optional state for repeated phylogenetic analyses

| Facility | Default | State selected by the caller |
| --- | --- | --- |
| Tree edits | Ordinary mutators retain their existing interfaces. `crpx_tree_edit_new(false, ...)` creates a forward-only handle. | An enabled handle journals changed nodes for rollback and inspection. |
| Likelihood sessions | Initialised or null session options select full recomputation. | `enable_incremental=true` retains accepted/trial partials and refreshes the affected dependency closure. |
| SPR pruning trace | A new workspace has recording disabled. | Recording retains original taxon indices for each pruning round. |
| Alignment metadata | Existing readers pass zero flags and ignore `CHARSET` declarations. | Flags select captured intervals or historical `MISSING=-` compatibility. |

### Exclusive reversible tree edits

Create a separate `crpx_tree_edit` and pass `true` to enable journaling. `begin()` borrows the tree exclusively. Use edit wrappers to change connectivity, labels or lengths, then commit or roll back. IDs stay stable, and the caller keeps the tree alive while its handle is bound. Direct tree mutators reject an actively edited tree, so mutations follow the selected policy. [Tree edit interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_edit.h)

```c
#include <curupixa/tree_edit.h>

int main(void)
{
  crpx_tree *tree = NULL;
  crpx_tree_edit *edit = NULL;
  crpx_status status = crpx_tree_from_newick("[&R]((A:0.1,B:0.2):0.3,C:0.4);", &tree, NULL);
  if (status == CRPX_OK) status = crpx_tree_edit_new(true, &edit);
  /* From begin until rollback, make changes through the edit handle. */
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

### Accepted and trial likelihoods

A `crpx_likelihood_session` borrows a live canonical tree and retains immutable character data. Model and branch options are borrowed only during evaluation. The first successful evaluation establishes an accepted baseline. Later evaluations create one pending trial, which the caller commits or rejects before another trial. Passing an active edit connects numerical acceptance to that tree transaction. [Session interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood_session.h)

```c
#include <curupixa/phylogenetics.h>

crpx_status try_length (crpx_tree *tree, crpx_tree_edit *edit, const crpx_character_data *data,
                        const crpx_substitution_model *model)
{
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
  if (session) {
    crpx_status cleanup = crpx_likelihood_session_reject (session);
    if (status == CRPX_OK) status = cleanup;
  }
  /* A failure before trial evaluation can leave just the edit open. */
  if (crpx_tree_edit_is_active (edit)) {
    crpx_status cleanup = crpx_tree_edit_rollback (edit);
    if (status == CRPX_OK) status = cleanup;
  }
  crpx_likelihood_session_free (session);
  return status;
}
```

Enabled sessions retain accepted and trial numerical banks and reuse the existing scaled pruning and transition kernels. The evaluator refreshes the dependency closure affected by edges, model parameters and the edit record. `recomputed_nodes()` reports the node-partial work per pattern for the last successful evaluation. Broad changes can still require full-tree work. Retained partial storage scales with patterns, nodes and states. [Likelihood design](characters.md#likelihood-design) · [Felsenstein (1981)](https://doi.org/10.1007/BF01734359)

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

The session evaluates the supplied tree and observation/branch model. Applications define proposal probabilities, prior terms and acceptance rules. The existing prepared-binding interface continues to own its immutable snapshot. [Branch-model interpretation](characters.md#likelihood-and-parsimony) · [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97)

### Proposal representations and exact reverse accounting

The additive `crpx_tree_proposal_*` interfaces work through an active tree edit. The four kinds select rooted or anchored-unrooted NNI/SPR. They require absent branch lengths, including the root stem. Existing `crpx_tree_random_*` functions retain their sampling laws and random-word sequences. [Proposal interface](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_randomise.h)

| Functions | Contract |
| --- | --- |
| `crpx_tree_proposal_workspace_new()`, `crpx_tree_proposal_workspace_free()`, `crpx_tree_proposal_workspace_storage_size()` | Own and inspect worker-local candidate storage. |
| `crpx_tree_proposal_candidates()` | Enumerate first IDs with `first=CRPX_NODE_NONE`, or legal second IDs for one first ID. Borrowed ascending arrays expire on the next workspace call. |
| `crpx_tree_proposal_apply()` | Apply one eligible representation through the edit and report its inverse and forward/reverse probabilities. Failure preserves the tree and information output. |
| `crpx_tree_proposal_random()` | Choose first and second uniformly with bounded rejection draws from the supplied stream. Empty neighbourhoods return `NOT_FOUND` before consuming a word. |

The reported probabilities apply to the selected auxiliary representation. Several descriptors can produce the same topology. The inverse representation defines a bijection, so an augmented Metropolis step uses `log_reverse-log_forward` together with the log target ratio. Marginal topology probabilities would sum over all descriptors yielding that topology. The caller commits or rolls back the edit after its acceptance decision. Enumeration uses linear retained storage and includes linear topology validation. [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97) · [Green (1995)](https://doi.org/10.1093/biomet/82.4.711)

Unrooted descriptors orient edges away from an explicit leaf anchor. A real trifurcating root can occupy any location. An artificial binary root is supported when the anchor is one of its children. Labels remain attached to stable vertex IDs. Applications reassess internal annotations whose meaning depends on the topology after a rearrangement. [Tree conventions](trees.md#tree-design)

#### A seven-tip NNI balance example

Consider `(a,(b,c),(d,(e,(f,g))));` with anchor `a`. Around its central edge, write the four branches as `A=(b,c)`, `B=a`, `C=(e,(f,g))` and `D=d`. The rearrangement `AB|CD` to `AC|BD` has four eligible descriptions. With 11 first choices, the forward second-choice counts are `(2,4,4,4)` and the reverse counts are `(4,2,6,2)`. Summing these representations gives marginal probabilities `5/44` and `17/132`, with reverse/forward ratio `17/15`.

A zero proposal correction therefore fails for this selection law. The new API reports the chosen representation's log probabilities and inverse descriptor. The application uses `log_reverse-log_forward` for that augmented proposal. The ratio `17/15` describes the summed topology pair in this example. It need not equal one selected descriptor's ratio. Tests enumerate and sum all descriptors independently to check the distinction. [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97) · [Green (1995)](https://doi.org/10.1093/biomet/82.4.711)

The biomc2 integration applies this correction to its inner NNI Metropolis step while retaining its candidate draws. Compound birth/death initial proposals retain their historical selection and separate proposal accounting. Those terms require their own derivation and validation. The existing Curupixa `random_*` functions continue to use their established laws.

- Semple and Steel (2003), *Phylogenetics*, Oxford University Press. Counts of binary trees and definitions of NNI and SPR.
- [Fitted distributions](inference.md). Empirical draws, CCP, and heuristic split or quartet sampling from a sample of trees.
