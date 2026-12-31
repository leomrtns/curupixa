# Sampling, tree moves and trial likelihoods

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

To draw a new tree, start with a constructor. To try a change and undo it, open an edit on the existing tree. A likelihood session can reuse calculations across trials. For a Metropolis–Hastings sampler the proposal functions also report the probability of the change in each direction. For deterministic optimisation see [tree search](tree-search.md#independent-optimisation-and-acceptance).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Draw indices or construct trees](#a-common-random-source) | [sampling.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sampling.h) | `crpx_sample_index_from_log_weights()`, `crpx_tree_new_from_parents()`, `crpx_tree_new_from_binary_history()` |
| [Resolve and insert](#constructing-trees-and-resolving-constraints) | [sampling.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/sampling.h) | `crpx_tree_resolve_random()`, `crpx_tree_insert_tip()` |
| [Generate and rearrange](#random-topologies) | [topology_randomise.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_randomise.h), [tree.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree.h) | `crpx_tree_new_random_binary()`, `crpx_tree_random_nni()`, `crpx_tree_random_spr()` |
| [Propose a topology](#proposing-a-tree-topology) | [topology_randomise.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/topology_randomise.h) | `crpx_tree_proposal_list_candidates()`, `crpx_tree_proposal_apply_random()` |
| [Undo edits](#exclusive-reversible-tree-edits) | [tree_edit.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_edit.h) | `crpx_tree_edit_begin()`, `crpx_tree_edit_rollback()` |
| [Reuse partials](#accepted-and-trial-likelihoods) | [likelihood_session.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood_session.h) | `crpx_likelihood_session_new()`, `crpx_likelihood_session_evaluate()` |

## A common random source

A sampler needs a way to draw random numbers. Pass the address of a private generator as `state` and a function that advances it. Use a separate stream for each concurrent job. Save its state before a call if you need to reproduce the draws after an error.

- In `sampling.h`, a `crpx_uniform_function` returns a finite double in $[0,1)$. Each sampler checks this range. Use `crpx_sample_uniform()` for a single checked draw or `crpx_sample_permutation()` to shuffle indices.
- In `topology_randomise.h`, a `crpx_tree_random_function` returns a uniform 64-bit word. Curupixá uses rejection sampling to choose among a finite number of alternatives without rounding bias.

Suppose three candidate trees have log weights of −1000, −1001 and −1002. Exponentiating them directly in double precision would give three zeros. `crpx_sample_index_from_log_weights()` subtracts the largest log weight first, so the probabilities are proportional to $1,e^{-1},e^{-2}$. Use `-INFINITY` for an impossible outcome and include at least one finite weight.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>

static double uniform (void *state)
{
  return crpx_rng_stream_double (state);
}

int main (void)
{
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 12345, 0);  /* Seed and job number. */
  const double logs[] = {-1000, -1001, -1002};
  size_t selected;
  crpx_status s = crpx_sample_index_from_log_weights (logs, 3, uniform, &rng, &selected);
  if (!s) printf ("Selected tree %zu\n", selected + 1);  /* Indices start at zero. */
  return s != CRPX_OK;
}
```

## Constructing trees and resolving constraints

To import a tree from another program, choose a constructor according to how that program records relationships. Both constructors copy labels and return a rooted tree through `out` in linear time. Use `crpx_tree_unroot()` if only its unrooted relationships have biological meaning. The new node identifiers (IDs) can differ from the input indices. Release the result with `crpx_tree_free()`.

| Input | Constructor | Meaning of the entries |
| --- | --- | --- |
| One parent index per node | `crpx_tree_new_from_parents()` | Use `CRPX_NODE_NONE` for the single root. Nodes may appear in any order. The optional lengths give incoming edges, with `NAN` for a missing value and the root entry for the stem above it. |
| Two children per merge | `crpx_tree_new_from_binary_history()` | Number the leaves first and supply the root index. With node ages, each branch length is the parent's age minus its child's age. Without ages, lengths are absent. |

### Resolving a multifurcation

When several descendants meet at one node, a refinement supplies binary relationships among them. `crpx_tree_resolve_random()` draws a refinement uniformly among those consistent with the original clades on a rooted tree or splits on an unrooted tree. It preserves labels, incoming lengths, nodes with one child and logical rootedness. It assigns zero to newly inserted edges. This matters if you subsequently use a proposal that requires every length to be absent.

The implementation inserts edges into temporary arrays and builds the result once. This avoids repeated edits to the original tree when one node has many children. To evaluate the probability of the result, use the [Inference functions for constraint resolutions](priors.md#constraint-resolutions). `crpx_tree_resolution_sample()` rejects constraints with one-child nodes. `crpx_tree_resolution_log_probability()` matches the tips using explicit arrays and returns minus infinity for an incompatible candidate. The probability refers to the topology alone.

At a rooted node with $d$ children, there are $(2d-3)!!$ labelled binary resolutions. The double factorial multiplies every other positive integer down to one. The node contributes the negative logarithm of that count to the log probability. At an unrooted storage root of degree $d\ge3$, use $(2d-5)!!$ instead. For instance, four incident branches give three unrooted resolutions. Each can be stored with an artificial root on any of its five edges, giving the same multiplicity for all three. At other nodes use the rooted count for the children below the node.

### Inserting a tip

`crpx_tree_insert_tip()` returns a new tree with an additional labelled tip. The new tree retains observed non-negative lengths and receives unit lengths on missing edges, with a warning. For insertion within an edge, specify its child ID and a fraction strictly between zero and one, measured from the parent. The two resulting segments sum to the old length. Supply the length to the new tip separately. The input tree and its logical interpretation are preserved.

For insertion above a biological root, pass the root ID and use `stem_length` for the new edge to the old root. The old stem annotation follows the new root. The function requires rooted input for this case. Output IDs may differ in either case.

Insertion is deterministic given these arguments. An application that samples insertions, such as [phyloSMC](https://github.com/leomrtns/phyloSMC), must account for the probability of choosing the edge and drawing new lengths. When converting a length and a fraction into two segment lengths, the change of variables also contributes a Jacobian factor equal to the original length.

## Random topologies

`crpx_tree_new_random_binary()` starts with one lineage per tip and repeatedly joins a uniformly chosen pair. It returns a rooted binary tree without branch lengths in linear time. Several orders of merging can produce the same topology, so labelled topologies have unequal probabilities. For equal probabilities across rooted binary topologies use the [uniform topology prior](priors.md#tree-priors), also called the proportional to distinguishable arrangements (PDA) model.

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
  return crpx_tree_new_random_binary (4, labels, random_word, stream, out);
}
```

### Changing an existing topology

A nearest-neighbour interchange (NNI) exchanges two subtrees across an internal edge. A subtree prune and regraft (SPR) detaches a subtree and reconnects it elsewhere. Each operation preserves node IDs. Reassess internal support labels afterwards because a node can now represent a different group.

| Operation | Selection rule | Branch lengths |
| --- | --- | --- |
| `crpx_tree_nni()` | Pick a node, then exchange one of its children with the node’s sister. The node and its parent must each have two children in storage. | Each moved subtree keeps its incoming length. |
| `crpx_tree_random_nni()` on rooted input | Choose an eligible internal edge uniformly, then one of two children uniformly. | Same as the specified exchange. |
| `crpx_tree_random_spr()` on rooted input | Choose an eligible subtree uniformly, then one of its legal targets uniformly. | Follows `crpx_tree_spr()` as described below. |
| Either random move on unrooted input | Use the [unrooted proposal rule](#proposing-a-tree-topology) with the first tip in node ID order as reference. | Any stored length gives `CRPX_ERROR_UNSUPPORTED`. The tree stays unchanged. |

The random calls use the tree's [logical rootedness](trees.md#logical-rootedness-and-downstream-migration). `crpx_tree_unroot()` changes the interpretation while retaining the lengths and links. `crpx_tree_nni()` uses the specified local parent and child relationships under either interpretation.

Rooted SPR reuses the detached subtree's binary parent at the graft. Suppressing the old parent adds the lengths of the two retained segments. At the destination, `graft_fraction` divides the target length between the new segments. On a partly annotated tree a missing segment used in a sum or subdivision receives a unit length, with a warning. If an unrooted SPR changes the storage root, the operation fills missing lengths before changing which edge is split in half. A wholly unannotated input can be rearranged as a topology. Grafting above the root gives the old root an incoming length of zero and transfers the stem to the new root. These rules preserve pairwise distances among the leaves left behind.

## Trying and undoing changes

Suppose you want to compare several branch lengths on the same tree. A tree edit saves enough information to restore the original length. A likelihood session saves the numerical results that can be reused. Use either separately or pass the open edit to the session so that one decision updates both.

### Exclusive reversible tree edits

Open one `crpx_tree_edit` per tree. Passing `true` to `crpx_tree_edit_new()` enables rollback. During an edit, use the functions in [tree_edit.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/tree_edit.h) for all changes. The library rejects direct changes through ordinary tree functions until the edit ends.

The edit holds an undo record. On the first change to a node it saves the original links, label and length. You can make several changes and either commit them all or return to the starting tree. There is no intermediate savepoint or operation to copy an edit. Use `crpx_tree_clone()` to retain an independent tree at an intermediate step. Keep the original tree alive while the edit refers to it.

```c
#include <curupixa/tree_edit.h>

int main (void)
{
  crpx_tree *tree = NULL;
  crpx_tree_edit *edit = NULL;
  crpx_status status = crpx_tree_new_from_newick ("[&R]((A:0.1,B:0.2):0.3,C:0.4);", &tree, NULL);
  if (status == CRPX_OK) status = crpx_tree_edit_new (true, &edit);
  /* From begin until rollback, make changes through the edit handle. */
  if (status == CRPX_OK) status = crpx_tree_edit_begin (edit, tree);
  if (status == CRPX_OK) {
    crpx_node_id child = crpx_tree_first_child (tree, crpx_tree_root (tree));
    status = crpx_tree_edit_set_branch_length (edit, child, 0.75);
  }
  if (status == CRPX_OK) status = crpx_tree_edit_rollback (edit);
  crpx_tree_edit_free (edit);
  crpx_tree_free (tree);
  return status == CRPX_OK ? 0 : 1;
}
```

For $k$ distinct changed nodes, the undo record requires $O(k)$ space. You can reserve capacity before editing. Commit and rollback take $O(k)$ time and allocate no memory. Some operations need additional temporary space for validation or rerooting.

With `crpx_tree_edit_new(false, ...)` you can apply changes and commit them. Rollback and change inspection return `CRPX_ERROR_UNSUPPORTED`. Freeing an active edit rolls back if recording was enabled and commits otherwise.

| Functions | Contract |
| --- | --- |
| `crpx_tree_edit_new()`, `crpx_tree_edit_free()` | Own edit state. Construction clears the output pointer on failure. |
| `crpx_tree_edit_is_enabled()`, `crpx_tree_edit_is_active()`, `crpx_tree_edit_get_tree()` | Inspect policy, transaction state and borrowed tree. |
| `crpx_tree_edit_storage_size()`, `crpx_tree_edit_reserve()` | Report retained bytes or reserve distinct changed-node capacity. |
| `crpx_tree_edit_begin()`, `crpx_tree_edit_commit()`, `crpx_tree_edit_rollback()` | Open and finish an edit. Revisions advance through rollback so numerical consumers detect the change. |
| `crpx_tree_edit_get_changes()` | List nodes touched since the start, even if a later change restored their original values. |
| `crpx_tree_edit_add_node()`, `crpx_tree_edit_set_label()`, `crpx_tree_edit_set_branch_length()`, `crpx_tree_edit_clear_branch_length()` | Apply metadata and size changes under the selected policy. |
| `crpx_tree_edit_reparent()`, `crpx_tree_edit_reroot()`, `crpx_tree_edit_reroot_edge()`, `crpx_tree_edit_swap_subtrees()`, `crpx_tree_edit_spr()` | Change relationships, recording the original links before each first write. |
| `crpx_tree_edit_rewire()`, `crpx_tree_edit_replace_topology()` | Replace fixed-node relationships using link records or separate adjacency arrays. Leaf IDs and node metadata are retained. Validation uses temporary space linear in the node count. Only changes to the parent, first child or next sibling need recording. |

A `crpx_tree_edit_record` borrows its node list until the next mutation, reserve, begin or free. Categories distinguish topology, length, label, root and node-count changes. A rollback record may mention an added node beyond the restored node count. Interpret that entry through its node-count category and `rolled_back` flag.

### Accepted and trial likelihoods

A partial likelihood at a node gives the probability of the observations below it for each possible state at that node. A `crpx_likelihood_session` can retain these values between changes. The session borrows the tree and retains the character data. Initialise options and set `enable_incremental=true` to reuse partials. The default recomputes the whole likelihood.

The first successful evaluation establishes the accepted state. Each subsequent evaluation tries one alternative. Pass an enabled edit if the tree itself changed. Commit or reject that trial through the [session API](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood_session.h) before starting the next. For methods such as multiple-try Metropolis, you can score candidates in turn, record each score and reject the trial before trying another. To keep a previously scored candidate, repeat that change and evaluate it again. The session holds only one pending alternative.

This function compares the first root child's current branch length with 0.75 and restores the original. Supply a tree with complete lengths and an inactive edit with rollback enabled. On success, a positive log likelihood difference favours the trial length. The example requires finite log likelihoods, so it reports a numerical error if either length gives the observations zero probability.

```c
#include <curupixa/phylogenetics.h>
#include <math.h>

crpx_status try_length (crpx_tree *tree, crpx_tree_edit *edit, const crpx_character_data *data,
                        const crpx_substitution_model *model, double *difference)
{
  /* An edit that belongs to another trial must remain untouched. */
  if (!difference || !edit || crpx_tree_edit_is_active (edit)) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_likelihood_session_options options;
  crpx_likelihood_session_options_init (&options);
  options.enable_incremental = true;
  crpx_likelihood_session *session = NULL;
  crpx_status status = crpx_likelihood_session_new (tree, data, &options, &session);
  double baseline = 0.0, trial = 0.0;
  if (status == CRPX_OK)
    status = crpx_likelihood_session_evaluate (session, model, NULL, NULL, &baseline);
  if (status == CRPX_OK) status = crpx_tree_edit_begin (edit, tree);
  if (status == CRPX_OK) {
    crpx_node_id child = crpx_tree_first_child (tree, crpx_tree_root (tree));
    status = crpx_tree_edit_set_branch_length (edit, child, 0.75);
  }
  if (status == CRPX_OK)
    status = crpx_likelihood_session_evaluate (session, model, NULL, edit, &trial);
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
  if (status == CRPX_OK) {
    if (!isfinite (baseline) || !isfinite (trial)) return CRPX_ERROR_NUMERIC;
    *difference = trial - baseline;
  }
  return status;
}
```

With the two traits and three-tip tree from the [branch length example](characters.md#branch-length-grids-and-independent-gamma-lengths), pass the original two-state Poisson model before building the grid. Changing the length leading to A from 0.001 to 0.75 increases the log likelihood by about 1.06235. The length is 0.001 again when the call returns.

To identify reusable calculations, the session checks the revision numbers in the edit record. It then scans the nodes to compare links and edge transitions with the accepted state. A changed node and its ancestors may need new partial likelihoods. A changed sibling link can also trigger recalculation at the parent. The list of edited nodes alone does not determine which partials are reusable.

For $P$ distinct patterns, $N$ nodes and $S$ states, retaining two sets of partials takes $O(PNS)$ space. Checking links and transitions still visits all $N$ nodes. The [pruning calculation](characters.md#likelihood-design) then revisits the affected nodes for each pattern. A change to the whole model can require a full pass. Use `crpx_likelihood_session_recomputed_nodes()` to measure the work per pattern.

Incremental evaluation requires tracked revisions and rejects edits to labels or node count. Full recomputation uses a single workspace and discards its trial results on rejection. If you change the tree without an edit in full mode, restore the tree yourself. A failed evaluation leaves the scalar output unchanged. Reject a pending failed trial to restore its tree. In incremental mode the accepted partials remain available. You may release models after evaluation. The session retains any shared transition tables it needs.

| Functions | Contract |
| --- | --- |
| `crpx_likelihood_session_options_init()` | Initialise full-recomputation defaults. |
| `crpx_likelihood_session_new()`, `crpx_likelihood_session_free()` | Own session state, retain data and borrow the tree. Keep pending edits alive until the trial closes. |
| `crpx_likelihood_session_storage_size()`, `crpx_likelihood_session_has_pending_trial()` | Inspect retained bytes and pending state. |
| `crpx_likelihood_session_evaluate()` | Establish a baseline or prepare a trial with the current model, branch options and optional edit. |
| `crpx_likelihood_session_commit()`, `crpx_likelihood_session_reject()` | Finish the numerical trial and any supplied edit. Either is a successful no-op without a pending trial. |
| `crpx_likelihood_session_recomputed_nodes()` | Report node partials recomputed per pattern. |

For a fixed tree, a [prepared binding](characters.md#repeated-evaluation-and-reconstruction) owns its snapshot. For a trial edit, combine the session’s likelihood change with prior and proposal terms before the [acceptance decision](tree-search.md#acceptance-decisions). [Branch-model interpretation](characters.md#likelihood-and-parsimony) · [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97)

## Proposing a tree topology

In a Metropolis–Hastings sampler, a proposal is a random change from the current tree $T$ to a candidate $T'$. You need the probability of drawing the change and the probability of drawing its inverse from $T'$. These probabilities describe the sampling procedure. A uniform prior gives the two topologies equal prior weight, but the procedure can favour one direction.

Use `crpx_tree_random_nni()` or `crpx_tree_random_spr()` to change a tree directly. When you need the probabilities of a move and its inverse, the `crpx_tree_proposal_*` functions record both. Call `crpx_tree_proposal_apply_random()` on an active, reversible edit.

Choose `CRPX_TREE_PROPOSAL_ROOTED_NNI`, `CRPX_TREE_PROPOSAL_ROOTED_SPR`, `CRPX_TREE_PROPOSAL_UNROOTED_NNI` or `CRPX_TREE_PROPOSAL_UNROOTED_SPR` to match the tree's logical rootedness. All four require a binary tree. Every branch length must be absent. Even a single zero or a length on the stem above the root causes `CRPX_ERROR_UNSUPPORTED` before the tree changes. Test with `crpx_tree_has_branch_lengths()`. If only the branching order matters to your calculation, use a separate tree for proposals.

```c
#include <curupixa/phylogenetics.h>

crpx_status copy_topology (const crpx_tree *original, crpx_tree **out)
{
  if (!out) return CRPX_ERROR_INVALID_ARGUMENT;
  crpx_tree *copy = NULL;
  crpx_status s = crpx_tree_clone (original, &copy);
  if (s) return s;
  /* Include the root in case the Newick string specified a stem length. */
  size_t n = crpx_tree_node_count (copy);
  for (size_t i = 0; i < n && !s; ++i)
    s = crpx_tree_clear_branch_length (copy, (crpx_node_id)i);
  if (s) crpx_tree_free (copy);
  else *out = copy;
  return s;
}
```

For example, copying `[&R] (A:0,B:0.2):1;` preserves the rooted interpretation and removes all three lengths from the copy. Open the edit on the copy and free it with `crpx_tree_free()` after the last trial. To score the proposed topology under a model that needs branch lengths, you must also decide how to assign lengths to its edges.

### Choosing the two parts of a move

For unrooted trees choose one reference tip and pass its node ID as `reference_tip`. Think of starting a traversal at that leaf. Identify every edge by its endpoint farther from the leaf, including the edge to the leaf itself, whose ID is its neighbour. Keep the same reference tip for the return move. This numbering convention leaves the tree biologically unrooted. On rooted input pass `CRPX_NODE_NONE` for `reference_tip`.

For each row below, the library draws uniformly from the eligible first choices. It then draws uniformly from the second choices available for the selected first choice.

| Kind | First choice | Second choice |
| --- | --- | --- |
| Rooted NNI | An internal node below the root | One of its children to exchange with the first node's sister |
| Rooted SPR | The root of the subtree to detach | A legal regraft site outside that subtree, excluding its old parent and sister |
| Unrooted NNI | An edge to cut | An edge separated from the first by exactly one intervening edge |
| Unrooted SPR | An edge to cut | Any other edge with no endpoint in common with the first |

For either unrooted move, transfer the side of the cut away from the target onto the target edge. A degree-three storage root can be anywhere. After the move, storage starts at the neighbour of the reference tip. If the tree instead has an artificial root with two children, Curupixá joins its two edges before selection and reinserts it on the reference tip's edge afterwards. The target probability must be independent of child order and, for unrooted trees, of this storage position.

### Reading the probabilities

The record `crpx_tree_proposal_info` contains the selected IDs (`first`, `second`), the IDs for undoing that move (`inverse_first`, `inverse_second`) and the counts in both directions. The forward probability of this pair of choices is `1 / (source_count × target_count)`. Use the natural logarithms already in the record to compute the correction `info.log_reverse - info.log_forward`.

For example, this program specifies one exchange on a seven-tip tree and prints the counts a random draw would have used. The letters A and C stand for the subtrees `(b,c)` and `(e,(f,g))`. The reference tip is `a`.

```c
#include <curupixa/phylogenetics.h>
#include <stdio.h>

int main (void)
{
  crpx_tree *tree = NULL;
  crpx_tree_edit *edit = NULL;
  crpx_tree_proposal_workspace *work = NULL;
  crpx_tree_proposal_info info;
  crpx_status s = crpx_tree_new_from_newick ("[&U] (a,(b,c),(d,(e,(f,g))));", &tree, NULL);
  if (!s) s = crpx_tree_edit_new (true, &edit);
  if (!s) s = crpx_tree_proposal_workspace_new (&work);
  if (!s) s = crpx_tree_edit_begin (edit, tree);
  if (!s) {
    /* In this Newick order the three root children are a, A and (d,C). */
    crpx_node_id a = crpx_tree_first_child (tree, crpx_tree_root (tree));
    crpx_node_id A = crpx_tree_next_sibling (tree, a);
    crpx_node_id right = crpx_tree_next_sibling (tree, A);
    crpx_node_id C = crpx_tree_next_sibling (tree, crpx_tree_first_child (tree, right));
    s = crpx_tree_proposal_apply (edit, CRPX_TREE_PROPOSAL_UNROOTED_NNI, a, A, C, work, &info);
  }
  if (!s) {
    printf ("Forward %zu x %zu, reverse %zu x %zu\n", info.source_count, info.target_count,
            info.reverse_source_count, info.reverse_target_count);
    s = crpx_tree_edit_rollback (edit);  /* We only wanted to inspect the move. */
  }
  crpx_tree_proposal_workspace_free (work);
  crpx_tree_edit_free (edit);
  crpx_tree_free (tree);
  return s != CRPX_OK;
}
```

The output `Forward 11 x 2, reverse 11 x 4` means that each direction offers 11 first edges. After cutting A there are two targets on the original tree and four on the proposed one. This particular move has forward probability $1/22$ and reverse probability $1/44$. Its reverse-to-forward ratio is $1/2$.

Several choices can lead to the same topology. The [seven-tip example in the technical appendix](tree-algorithms.md#four-ways-to-propose-the-same-tree) explains why summing those probabilities gives a different ratio, $17/15$. Use the ratio for the selected move when drawing with `crpx_tree_proposal_apply_random()`. If you choose the IDs yourself under a different distribution, supply probabilities for your own selection rule.

### Calling the proposal API

| Function | Use |
| --- | --- |
| `crpx_tree_proposal_workspace_new()`, `crpx_tree_proposal_workspace_storage_size()`, `crpx_tree_proposal_workspace_free()` | Allocate one reusable workspace per worker, inspect its size in bytes and release it. Storage grows linearly with node count. |
| `crpx_tree_proposal_list_candidates()` | Pass `CRPX_NODE_NONE` for `first` to list eligible first IDs, or a first ID to list its legal second choices. Each call validates the tree in linear time. Copy the sorted IDs before reusing the workspace. An empty list is a successful result. |
| `crpx_tree_proposal_apply()` | Apply a specified pair to an active edit. A failure leaves the tree and record unchanged. |
| `crpx_tree_proposal_apply_random()` | Draw and apply a pair using a callback for uniform 64-bit words. If no move exists, this returns `CRPX_ERROR_NOT_FOUND` before consuming a word. |

For a random proposal, add the log correction to the change in log target probability, including any likelihood and prior terms. See [acceptance decisions](tree-search.md#acceptance-decisions) for the Inference call. Commit or roll back the edit afterwards. If the edit belongs to a pending likelihood trial, use the session to finish both.

### References

- Semple and Steel (2003), *Phylogenetics*, Oxford University Press. Counts of binary trees and definitions of NNI and SPR.
- [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97) derives the acceptance probability for asymmetric proposals.
- [Green (1995)](https://doi.org/10.1093/biomet/82.4.711) explains reversible moves with auxiliary random choices and changes of variables.
- [Tree distributions and sampling](tree-distributions.md) covers drawing whole trees from observations, conditional clade probabilities, splits or quartets.
