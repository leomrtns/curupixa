/* Copyright (C) 2009-2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/* Prepared DL/ILS reconciliation. The downward/upward recurrence follows the author's topology_mrca.c in biomcmc-lib and genefam-dist.
   Euler-tour RMQ replaces the quadratic lazy MRCA cache; no gene root is materialised during enumeration. */
#include "reconciliation.h"
#include "execution_internal.h"
#include "reconciliation_details_internal.h"
#include "reconciliation_graph_internal.h"

struct crpx_dli_species {
  size_t nodes, euler, levels;
  const crpx_ancestry_index *shared_index;
  crpx_node_id root, *parent, *pre, *post, *first, *rmq, *left, *right;
  uint32_t *depth, *logs;
  uint8_t *leaf;
};
typedef struct {
  /* The mapping and both loss counts describe the gene component on one side of an edge. */
  crpx_node_id species;
  uint64_t duplications, full_losses, represented_losses;
} dli_message;
struct crpx_dli_workspace {
  reconcile_graph graph;
  dli_message *messages;
  uint32_t *presence, *represented_depth;
  size_t gene_capacity, species_capacity;
  crpx_dli_result result;
  crpx_dli_root_scores all_roots;
  crpx_dli_root_score *root_scores;
  /* Only queries for additional events or details borrow the species preparation. */
  const crpx_dli_species *species;
  crpx_node_id family_ancestor;
  uint64_t copies, represented, occupied_edges, origin_losses;
  crpx_dli_lineage_scope lineages;
  size_t root_capacity;
  bool store_roots;
  bool valid;
};
void
crpx_dli_species_free (crpx_dli_species *s)
{
  if (!s) return;
  free (s->left);
  free (s->right);
  free (s->parent);
  free (s->pre);
  free (s->post);
  free (s->first);
  free (s->rmq);
  free (s->depth);
  free (s->logs);
  free (s->leaf);
  free (s);
}
size_t
crpx_dli_species_storage_size (const crpx_dli_species *s)
{
  if (!s) return 0;
  return sizeof (*s) + s->nodes * ((s->shared_index ? 5 : 6) * sizeof (crpx_node_id) + sizeof (uint32_t) + 1) +
         s->euler * s->levels * sizeof (crpx_node_id) + (s->logs ? (s->euler + 1) * sizeof (uint32_t) : 0);
}
crpx_status
crpx_dli_species_new_from_index (const crpx_ancestry_index *index, crpx_dli_species **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!index) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (!crpx_ancestry_index_is_rooted (index) || !crpx_ancestry_index_is_binary (index))
    return CRPX_REPORT_STATUS (CRPX_ERROR_UNSUPPORTED);
  size_t n = crpx_ancestry_index_nodes (index);
  if (!n) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (n > SIZE_MAX / sizeof (crpx_node_id)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_dli_species *s = calloc (1, sizeof (*s));
  if (!s) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  s->nodes = n;
  s->shared_index = index;
  s->parent = malloc (n * sizeof (*s->parent));
  s->pre = malloc (n * sizeof (*s->pre));
  s->post = malloc (n * sizeof (*s->post));
  s->left = malloc (n * sizeof (*s->left));
  s->right = malloc (n * sizeof (*s->right));
  s->depth = malloc (n * sizeof (*s->depth));
  s->leaf = malloc (n);
  if (!s->parent || !s->pre || !s->post || !s->left || !s->right || !s->depth || !s->leaf) {
    crpx_dli_species_free (s);
    return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  }
  for (size_t i = 0; i < n; i++) {
    s->parent[i] = crpx_ancestry_index_parent (index, (crpx_node_id)i);
    s->depth[i] = crpx_ancestry_index_depth (index, (crpx_node_id)i);
    s->leaf[i] = crpx_ancestry_index_is_leaf (index, (crpx_node_id)i);
    s->left[i] = s->right[i] = CRPX_NODE_NONE;
    if (s->parent[i] == CRPX_NODE_NONE) s->root = (crpx_node_id)i;
  }
  for (size_t i = 0; i < n; i++) if (s->parent[i] != CRPX_NODE_NONE) {
    crpx_node_id p = s->parent[i];
    if (s->left[p] == CRPX_NODE_NONE) s->left[p] = (crpx_node_id)i;
    else s->right[p] = (crpx_node_id)i;
  }
  s->pre[0] = s->root;
  size_t used = 1;
  for (size_t i = 0; i < used; i++) {
    crpx_node_id x = s->pre[i];
    if (!s->leaf[x]) { s->pre[used++] = s->left[x]; s->pre[used++] = s->right[x]; }
  }
  for (size_t i = 0; i < n; i++) s->post[i] = s->pre[n - i - 1];
  *out = s;
  return CRPX_OK;
}
crpx_status
crpx_dli_species_new (const crpx_tree *tree, crpx_dli_species **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!tree || !crpx_tree_node_count (tree)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_ROOTED | CRPX_TREE_REQUIRE_BINARY);
  if (status != CRPX_OK) return status;
  size_t n = crpx_tree_node_count (tree);
  if (n > CRPX_NODE_NONE / 2) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t e = 2 * n - 1, levels = 1;
  for (size_t k = e; k > 1; k >>= 1) levels++;
  if (e > SIZE_MAX / levels / sizeof (crpx_node_id)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_dli_species *s = calloc (1, sizeof (*s));
  crpx_tree_workspace *w = NULL;
  if (!s) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
  s->nodes = n;
  s->root = crpx_tree_root (tree);
  s->euler = e;
  s->levels = levels;
  s->left = malloc (n * sizeof (*s->left));
  s->right = malloc (n * sizeof (*s->right));
  s->parent = malloc (n * sizeof (*s->parent));
  s->pre = malloc (n * sizeof (*s->pre));
  s->post = malloc (n * sizeof (*s->post));
  s->first = malloc (n * sizeof (*s->first));
  s->depth = malloc (n * sizeof (*s->depth));
  s->leaf = malloc (n);
  s->rmq = malloc (e * levels * sizeof (*s->rmq));
  s->logs = malloc ((e + 1) * sizeof (*s->logs));
  if (!s->left || !s->right || !s->parent || !s->pre || !s->post || !s->first || !s->depth || !s->leaf || !s->rmq ||
      !s->logs) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL | CRPX_TREE_WORKSPACE_DEPTH, &w);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (w, tree);
  if (status != CRPX_OK) goto done;
  memcpy (s->pre, crpx_tree_workspace_preorder (w), n * sizeof (*s->pre));
  memcpy (s->post, crpx_tree_workspace_postorder (w), n * sizeof (*s->post));
  memcpy (s->depth, crpx_tree_workspace_depth (w), n * sizeof (*s->depth));
  for (size_t i = 0; i < n; i++) {
    s->parent[i] = crpx_tree_parent (tree, (crpx_node_id)i);
    s->leaf[i] = crpx_tree_first_child (tree, (crpx_node_id)i) == CRPX_NODE_NONE;
    s->first[i] = CRPX_NODE_NONE;
    s->left[i] = crpx_tree_first_child (tree, (crpx_node_id)i);
    s->right[i] = s->leaf[i] ? CRPX_NODE_NONE : crpx_tree_next_sibling (tree, s->left[i]);
  }
  /* Euler walk records the parent again after each child. RMQ of depth between first visits is their LCA (Bender and Farach-Colton, 2000). */
  size_t used = 0;
  crpx_node_id x = s->root;
  for (;;) {
    s->rmq[used] = (crpx_node_id)x;
    if (s->first[x] == CRPX_NODE_NONE) s->first[x] = (crpx_node_id)used;
    used++;
    crpx_node_id child = crpx_tree_first_child (tree, x);
    if (child != CRPX_NODE_NONE) { x = child; continue; }
    while (x != s->root) {
      crpx_node_id sibling = crpx_tree_next_sibling (tree, x);
      x = s->parent[x];
      s->rmq[used++] = x;
      if (sibling != CRPX_NODE_NONE) { x = sibling; break; }
    }
    if (x == s->root) break;
  }
  s->logs[0] = 0;
  s->logs[1] = 0;
  for (size_t i = 2; i <= e; i++) s->logs[i] = s->logs[i / 2] + 1;
  for (size_t k = 1; k < levels; k++)
    for (size_t i = 0; i + ((size_t)1 << k) <= e; i++) {
      crpx_node_id a = s->rmq[(k - 1) * e + i], b = s->rmq[(k - 1) * e + i + ((size_t)1 << (k - 1))];
      s->rmq[k * e + i] = s->depth[a] <= s->depth[b] ? a : b;
    }
  *out = s;
  s = NULL;
done:
  crpx_tree_workspace_free (w);
  crpx_dli_species_free (s);
  return CRPX_REPORT_STATUS (status);
}
static crpx_node_id
dli_lca (const crpx_dli_species *s, crpx_node_id a, crpx_node_id b)
{
  if (a == b || a == s->root || b == s->root) return s->depth[a] <= s->depth[b] ? a : b;
  if (s->shared_index) {
    /* Node IDs are validated against this immutable index before any message is combined; the query is infallible for these inputs. */
    crpx_node_id result = s->root;
    (void)crpx_ancestry_index_lca (s->shared_index, a, b, &result);
    return result;
  }
  size_t x = s->first[a], y = s->first[b];
  if (x > y) { size_t t = x; x = y; y = t; }
  size_t k = s->logs[y - x + 1];
  a = s->rmq[k * s->euler + x];
  b = s->rmq[k * s->euler + y + 1 - ((size_t)1 << k)];
  return s->depth[a] <= s->depth[b] ? a : b;
}
crpx_status
crpx_dli_workspace_new (crpx_dli_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof (**out));
  return CRPX_REPORT_STATUS (*out ? CRPX_OK : CRPX_ERROR_ALLOCATION);
}
void
crpx_dli_workspace_clear (crpx_dli_workspace *w)
{
  if (!w) return;
  reconcile_graph_clear (&w->graph);
  free (w->root_scores);
  free (w->messages);
  free (w->presence);
  free (w->represented_depth);
  memset (w, 0, sizeof (*w));
}
void
crpx_dli_workspace_free (crpx_dli_workspace *w)
{
  if (w) { crpx_dli_workspace_clear (w); free (w); }
}
size_t
crpx_dli_workspace_storage_size (const crpx_dli_workspace *w)
{
  return w ? sizeof (*w) + w->graph.capacity * (sizeof (reconcile_vertex) + sizeof (crpx_node_id)) +
                 w->gene_capacity * sizeof (dli_message) + 2 * w->species_capacity * sizeof (uint32_t) +
                 w->root_capacity * sizeof (crpx_dli_root_score)
           : 0;
}
static crpx_status
dli_reserve (crpx_dli_workspace *w, size_t g, size_t s)
{
  if (g > SIZE_MAX / sizeof (dli_message)) return CRPX_ERROR_OVERFLOW;
  if (g > w->gene_capacity) {
    dli_message *m = malloc (g * sizeof (*m));
    if (!m) return CRPX_ERROR_ALLOCATION;
    free (w->messages);
    w->messages = m;
    w->gene_capacity = g;
  }
  if (s > w->species_capacity) {
    uint32_t *p = malloc (s * sizeof (*p)), *d = malloc (s * sizeof (*d));
    if (!p || !d) { free (p); free (d); return CRPX_ERROR_ALLOCATION; }
    free (w->presence);
    free (w->represented_depth);
    w->presence = p;
    w->represented_depth = d;
    w->species_capacity = s;
  }
  memset (w->presence, 0, s * sizeof (*w->presence));
  return CRPX_OK;
}
/* At a speciation, the two outgoing species branches account for both child lineages.
   At a duplication, every species edge on either path adds one loss. */
static dli_message
dli_combine_at_ancestor (const crpx_dli_species *species, const crpx_dli_workspace *workspace, crpx_node_id ancestor,
                         dli_message left, dli_message right)
{
  bool duplication = ancestor == left.species || ancestor == right.species;
  uint64_t inherited = duplication ? 0 : 2;
  const uint32_t *full = species->depth, *represented = workspace->represented_depth;
  return (dli_message){
      ancestor, left.duplications + right.duplications + duplication,
      left.full_losses + right.full_losses + (uint64_t)full[left.species] + full[right.species] -
          2 * (uint64_t)full[ancestor] - inherited,
      left.represented_losses + right.represented_losses + (uint64_t)represented[left.species] +
          represented[right.species] - 2 * (uint64_t)represented[ancestor] - inherited};
}
static dli_message
dli_component (const crpx_dli_species *s, crpx_dli_workspace *w, const crpx_node_id *map, crpx_node_id node,
               size_t excluded)
{
  size_t rows[2];
  size_t count = reconcile_graph_inputs (&w->graph, node, excluded, rows);
  if (!count) return (dli_message){map[node], 0, 0, 0};
  dli_message left = w->messages[rows[0]], right = w->messages[rows[1]];
  return dli_combine_at_ancestor (s, w, dli_lca (s, left.species, right.species), left, right);
}
/* Every root edge spans exactly the same species. Its LCA was found in the species postorder. */
static dli_message
dli_root_on_edge (const crpx_dli_workspace *w, crpx_node_id node, size_t slot)
{
  const reconcile_vertex *v = w->graph.v + node;
  const reconcile_vertex *other = w->graph.v + v->adjacent[slot];
  return dli_combine_at_ancestor (w->species, w, w->family_ancestor, w->messages[v->offset + slot],
                                  w->messages[other->offset + v->reverse[slot]]);
}
/* Total crossings equal the losses plus two child edges for each speciation.
   Each occupied species edge carries one lineage before any extras are counted. */
static uint64_t
full_extra_lineages (const crpx_dli_workspace *w, dli_message message)
{
  return message.full_losses + 2 * (w->copies - 1 - message.duplications) - w->occupied_edges;
}
static uint64_t
represented_extra_lineages (const crpx_dli_workspace *w, dli_message message)
{
  return message.represented_losses + 2 * (w->copies - w->represented) - 2 * message.duplications;
}
static bool
valid_loss_scope (crpx_dli_loss_scope scope)
{
  return scope == CRPX_DLI_ALL_SPECIES || scope == CRPX_DLI_REPRESENTED_SPECIES || scope == CRPX_DLI_FROM_SPECIES_ROOT;
}
static void
dli_candidate (crpx_dli_workspace *w, dli_message message, crpx_node_id a, crpx_node_id b,
               crpx_dli_loss_scope scope)
{
  if (b != CRPX_NODE_NONE && a > b) { crpx_node_id t = a; a = b; b = t; }
  uint64_t losses = scope == CRPX_DLI_REPRESENTED_SPECIES ? message.represented_losses : message.full_losses;
  if (scope == CRPX_DLI_FROM_SPECIES_ROOT) losses += w->origin_losses;
  uint64_t extra = w->lineages == CRPX_DLI_FULL_SPECIES_LINEAGES ? full_extra_lineages (w, message)
                                                                 : represented_extra_lineages (w, message);
  crpx_dli_root_score candidate = {a, b, message.duplications, losses, extra};
  crpx_dli_root_score *best[3] = {&w->result.duplication, &w->result.loss, &w->result.ils};
  uint64_t values[3] = {candidate.duplications, candidate.losses, candidate.extra_lineages};
  for (size_t k = 0; k < 3; k++) {
    uint64_t old = k == 0 ? best[k]->duplications : k == 1 ? best[k]->losses : best[k]->extra_lineages;
    bool tie = values[k] == old;
    if (!w->result.rootings || values[k] < old || (tie && k == 0 && candidate.losses < best[k]->losses) ||
        (tie && (k != 0 || candidate.losses == best[k]->losses) &&
         (candidate.first < best[k]->first ||
          (candidate.first == best[k]->first && candidate.second < best[k]->second)))) {
      *best[k] = candidate;
    }
  }
  if (w->store_roots) {
    w->root_scores[w->result.rootings] = candidate;
    w->all_roots.count = w->result.rootings + 1;
  }
  w->result.rootings++;
}
static crpx_status
dli_reconcile (const crpx_tree *gene, const crpx_dli_species *s, const crpx_node_id *map, crpx_dli_loss_scope scope,
               crpx_dli_workspace *w, crpx_dli_result *out, crpx_dli_lineage_scope lineages,
               bool override_root, bool store_roots)
{
  if (w) { w->valid = false; w->all_roots.count = 0; w->store_roots = store_roots; }
  if (!gene || !s || !map || !w || !out || !valid_loss_scope (scope) ||
      (lineages != CRPX_DLI_REPRESENTED_LINEAGES && lineages != CRPX_DLI_FULL_SPECIES_LINEAGES))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = reconcile_graph_prepare (&w->graph, gene, !override_root && crpx_tree_is_rooted (gene));
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  reconcile_graph *g = &w->graph;
  status = dli_reserve (w, g->rooted ? g->nodes : g->directions + 1, s->nodes);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (store_roots) {
    size_t count = g->rooted || g->visited == 1 ? 1 : g->directions / 2;
    if (count > SIZE_MAX / sizeof (crpx_dli_root_score)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
    if (count > w->root_capacity) {
      crpx_dli_root_score *scores = malloc (count * sizeof (*scores));
      if (!scores) return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
      free (w->root_scores);
      w->root_scores = scores;
      w->root_capacity = count;
    }
    w->all_roots.scores = w->root_scores;
  }
  size_t copies = 0, represented = 0;
  for (size_t i = 0; i < g->nodes; i++) if (crpx_tree_first_child (gene, (crpx_node_id)i) == CRPX_NODE_NONE) {
    if (map[i] >= s->nodes || !s->leaf[map[i]]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    copies++;
    if (!w->presence[map[i]]) { w->presence[map[i]] = 1; represented++; }
  }
  w->species = s;
  w->copies = copies;
  w->represented = represented;
  w->lineages = lineages;
  w->family_ancestor = CRPX_NODE_NONE;
  w->occupied_edges = 0;
  /* Binary species preparation is cached; family-specific presence and contracted depths take two linear sweeps. */
  for (size_t i = 0; i < s->nodes; i++) {
    crpx_node_id x = s->post[i], p = s->parent[x];
    /* An occupied edge separates a nonempty proper subset of the represented tips.
       The first node containing every tip in postorder is the family ancestor. */
    uint32_t tips = w->presence[x];
    w->occupied_edges += tips > 0 && tips < represented;
    if (tips == represented && w->family_ancestor == CRPX_NODE_NONE) w->family_ancestor = x;
    if (p != CRPX_NODE_NONE) w->presence[p] += tips;
  }
  for (size_t i = 0; i < s->nodes; i++) {
    crpx_node_id x = s->pre[i], p = s->parent[x];
    uint32_t base = p == CRPX_NODE_NONE ? 0 : w->represented_depth[p];
    /* A retained internal vertex has two represented child sides. A unary retained path inherits its parent's depth. */
    bool branching = !s->leaf[x] && w->presence[s->left[x]] && w->presence[s->right[x]];
    w->represented_depth[x] = base + (w->presence[x] && (s->leaf[x] || branching));
  }
  w->origin_losses = s->depth[w->family_ancestor];
  memset (&w->result, 0, sizeof (w->result));
  /* Descendants first. For a fixed root, each node needs only the message towards its parent. */
  for (size_t i = g->visited; i > 0;) {
    crpx_node_id x = g->order[--i];
    size_t slot = reconcile_graph_slot (g, x, g->v[x].parent);
    if (g->rooted) w->messages[x] = dli_component (s, w, map, x, slot);
    else if (slot != SIZE_MAX) w->messages[g->v[x].offset + slot] = dli_component (s, w, map, x, slot);
  }
  if (!g->rooted && g->visited == 1) w->messages[0] = (dli_message){map[g->root], 0, 0, 0};
  if (g->rooted || g->visited == 1)
    dli_candidate (w, g->rooted ? w->messages[g->root] : (dli_message){map[g->root], 0, 0, 0}, g->root, CRPX_NODE_NONE,
                   scope);
  else {
    /* For each possible root edge combine the two opposing messages. Compute the complementary
       directions in parent-first order so the work for a whole subtree is shared across roots. */
    for (size_t i = 0; i < g->visited; i++) {
      crpx_node_id x = g->order[i];
      reconcile_vertex *v = g->v + x;
      for (size_t k = 0; k < v->degree; k++)
        if (v->adjacent[k] != v->parent) w->messages[v->offset + k] = dli_component (s, w, map, x, k);
    }
    for (size_t i = 0; i < g->nodes; i++) {
      reconcile_vertex *v = g->v + i;
      for (size_t k = 0; k < v->degree; k++) if (i < v->adjacent[k]) {
        dli_message m = dli_root_on_edge (w, (crpx_node_id)i, k);
        dli_candidate (w, m, (crpx_node_id)i, v->adjacent[k], scope);
      }
    }
  }
  w->all_roots.best = w->result;
  w->valid = true;
  *out = w->result;
  return CRPX_OK;
}
size_t
crpx_dli_mapping_size (const crpx_dli_workspace *w)
{
  return w && w->valid
             ? w->graph.nodes + (!w->graph.rooted && w->graph.suppressed == CRPX_NODE_NONE && w->graph.visited > 1)
             : 0;
}

crpx_status
crpx_dli_reconcile (const crpx_tree *gene, const crpx_dli_species *s, const crpx_node_id *map,
                    crpx_dli_loss_scope scope, crpx_dli_workspace *w, crpx_dli_result *out)
{
  return dli_reconcile (gene, s, map, scope, w, out, CRPX_DLI_REPRESENTED_LINEAGES, false, false);
}
crpx_status
crpx_dli_reconcile_with_scopes (const crpx_tree *gene, const crpx_dli_species *species, const crpx_node_id *map,
                                crpx_dli_loss_scope losses, crpx_dli_lineage_scope lineages, crpx_dli_workspace *w,
                                crpx_dli_result *best, const crpx_dli_root_scores **by_root)
{
  if (by_root) *by_root = NULL;
  crpx_status status = dli_reconcile (gene, species, map, losses, w, best, lineages, false, by_root != NULL);
  if (status == CRPX_OK && by_root) *by_root = &w->all_roots;
  return status;
}
crpx_status
crpx_dli_reconcile_all_roots (const crpx_tree *gene, const crpx_dli_species *s, const crpx_node_id *map,
                              crpx_dli_loss_scope scope, crpx_dli_workspace *w, const crpx_dli_root_scores **out)
{
  if (w) { w->valid = false; w->all_roots.count = 0; }
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (gene && crpx_tree_is_rooted (gene))
    crpx_diagnostic_message (CRPX_DIAGNOSTIC_WARNING, __FILE__, __LINE__, __func__,
                             "Explicit all-root reconciliation ignores the supplied gene root without changing it");
  crpx_dli_result summary;
  crpx_status status = dli_reconcile (gene, s, map, scope, w, &summary, CRPX_DLI_REPRESENTED_LINEAGES, true, true);
  if (status == CRPX_OK) *out = &w->all_roots;
  return status;
}
/* For a genuine unrooted edge, both directed messages survive even an optimum-only search. */
static bool
has_root_edge (const reconcile_graph *g, crpx_node_id a, crpx_node_id b)
{
  if (g->rooted || g->visited == 1) return a == g->root && b == CRPX_NODE_NONE;
  return a < g->nodes && b < g->nodes && reconcile_graph_slot (g, a, b) != SIZE_MAX;
}

crpx_status
crpx_dli_get_root_event_counts (const crpx_dli_workspace *w, crpx_node_id a, crpx_node_id b, crpx_dli_event_counts *out)
{
  if (!w || !w->valid || !out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  const reconcile_graph *g = &w->graph;
  if (!has_root_edge (g, a, b)) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
  dli_message root;
  if (b == CRPX_NODE_NONE) root = w->messages[g->rooted ? a : 0];
  else root = dli_root_on_edge (w, a, reconcile_graph_slot (g, a, b));
  *out = (crpx_dli_event_counts){root.duplications, root.represented_losses, root.full_losses,
                                 root.full_losses + w->origin_losses, represented_extra_lineages (w, root),
                                 full_extra_lineages (w, root)};
  return CRPX_OK;
}
crpx_status
crpx_dli_get_root_mapping (crpx_dli_workspace *w, crpx_node_id first, crpx_node_id second, crpx_node_id *map,
                           size_t capacity)
{
  if (!w || !w->valid || !map) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (capacity < crpx_dli_mapping_size (w)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  reconcile_graph *g = &w->graph;
  if (g->rooted || g->visited == 1) {
    if (first != g->root || second != CRPX_NODE_NONE) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
    if (g->rooted) {
      for (size_t i = 0; i < g->nodes; i++) map[i] = w->messages[i].species;
    } else map[g->root] = w->messages[0].species;
    return CRPX_OK;
  }
  if (!has_root_edge (g, first, second)) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
  /* Orient only the output walk, using the retained component maps; the input gene tree is never changed. */
  size_t used = 2;
  g->order[0] = first;
  g->order[1] = second;
  g->v[first].parent = second;
  g->v[second].parent = first;
  for (size_t i = 0; i < used; i++) {
    crpx_node_id x = g->order[i];
    reconcile_vertex *v = g->v + x;
    size_t slot = reconcile_graph_slot (g, x, v->parent);
    map[x] = w->messages[v->offset + slot].species;
    for (size_t k = 0; k < v->degree; k++)
      if (v->adjacent[k] != v->parent) { g->v[v->adjacent[k]].parent = x; g->order[used++] = v->adjacent[k]; }
  }
  map[g->suppressed != CRPX_NODE_NONE ? g->suppressed : g->nodes] = w->family_ancestor;
  return CRPX_OK;
}
crpx_status
crpx_dli_get_mapping (crpx_dli_workspace *w, crpx_dli_objective objective, crpx_node_id *map, size_t capacity)
{
  if (!w || !w->valid || objective < CRPX_DLI_DUPLICATIONS || objective > CRPX_DLI_ILS)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_dli_root_score r = objective == CRPX_DLI_DUPLICATIONS ? w->result.duplication
                          : objective == CRPX_DLI_LOSSES     ? w->result.loss
                                                             : w->result.ils;
  return crpx_dli_get_root_mapping (w, r.first, r.second, map, capacity);
}

crpx_status
crpx_dli_get_root_details (crpx_dli_workspace *w, crpx_node_id first, crpx_node_id second, crpx_dli_details **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = NULL;
  if (!w || !w->valid) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  reconcile_graph *g = &w->graph;
  if (!has_root_edge (g, first, second)) return CRPX_REPORT_STATUS (CRPX_ERROR_NOT_FOUND);
  const crpx_dli_species *s = w->species;
  crpx_dli_details *details;
  int64_t *balance;
  crpx_status status = crpx_dli_details_allocate (crpx_dli_mapping_size (w), s->nodes, &details, &balance);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  status = crpx_dli_get_root_mapping (w, first, second, details->mapping, details->gene_nodes);
  if (status == CRPX_OK) {
    /* The mapping walk oriented both components away from the selected edge. Record ordinary
       branchings first, then the branching inserted at the root edge itself. */
    for (size_t i = 0; i < g->visited; ++i) {
      crpx_node_id node = g->order[i], children[2];
      const reconcile_vertex *v = &g->v[node];
      size_t n = 0;
      for (size_t k = 0; k < v->degree; ++k)
        if (v->adjacent[k] != v->parent) children[n++] = details->mapping[v->adjacent[k]];
      if (n == 2) dli_record_branching (details, node, children[0], children[1], s->depth, balance);
    }
    if (second != CRPX_NODE_NONE) {
      crpx_node_id root = g->suppressed == CRPX_NODE_NONE ? (crpx_node_id)g->nodes : g->suppressed;
      dli_record_branching (details, root, details->mapping[first], details->mapping[second], s->depth, balance);
    }
    for (size_t i = 0; i < s->nodes; ++i) {
      crpx_node_id x = s->post[i];
      dli_count_crossings (details, x, s->parent[x], balance);
    }
    *out = details;
  } else crpx_dli_details_free (details);
  free (balance);
  return status;
}
static uint64_t
root_objective_value (crpx_dli_root_score root, crpx_dli_objective objective)
{
  if (objective == CRPX_DLI_DUPLICATIONS) return root.duplications;
  return objective == CRPX_DLI_LOSSES ? root.losses : root.extra_lineages;
}
crpx_status
crpx_dli_copy_near_optimal_roots (const crpx_dli_root_scores *roots, crpx_dli_objective objective, uint64_t max_excess,
                                  crpx_dli_root_score *output, size_t capacity, size_t *count)
{
  if (!roots || !roots->scores || !roots->count || !count || (!output && capacity) ||
      objective < CRPX_DLI_DUPLICATIONS || objective > CRPX_DLI_ILS)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_dli_root_score best = objective == CRPX_DLI_DUPLICATIONS ? roots->best.duplication :
                             objective == CRPX_DLI_LOSSES ? roots->best.loss : roots->best.ils;
  uint64_t minimum = root_objective_value (best, objective);
  size_t matches = 0;
  /* A complete-vector-sized buffer always suffices. Otherwise count before writing to preserve short buffers. */
  if (!output || capacity < roots->count) {
    for (size_t i = 0; i < roots->count; ++i)
      matches += root_objective_value (roots->scores[i], objective) - minimum <= max_excess;
    *count = matches;
    if (!output) return CRPX_OK;
    if (capacity < matches) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  }
  matches = 0;
  for (size_t i = 0; i < roots->count; ++i)
    if (root_objective_value (roots->scores[i], objective) - minimum <= max_excess) output[matches++] = roots->scores[i];
  *count = matches;
  return CRPX_OK;
}

typedef struct {
  const crpx_dli_species *species;
  const crpx_tree *const *genes;
  const crpx_node_id *const *maps;
  crpx_dli_loss_scope scope;
  crpx_dli_lineage_scope lineages;
  crpx_dli_workspace *const *workspaces;
  crpx_dli_result *results;
} dli_batch;

static crpx_status
reconcile_family (void *data, size_t i, unsigned worker)
{
  const dli_batch *b = data;
  return crpx_dli_reconcile_with_scopes (b->genes[i], b->species, b->maps[i], b->scope, b->lineages,
                                         b->workspaces[worker], b->results + i, NULL);
}

crpx_status
crpx_dli_reconcile_batch_with_scopes (const crpx_dli_species *species, const crpx_tree *const *genes,
                                      const crpx_node_id *const *tip_maps, size_t count, crpx_dli_loss_scope scope,
                                      crpx_dli_lineage_scope lineages, crpx_dli_workspace *const *workspaces,
                                      size_t slots, crpx_dli_result *results, const crpx_execution_options *options,
                                      crpx_status *statuses)
{
  if (!count) return CRPX_OK;
  if (!species || !genes || !tip_maps || !workspaces || !results || !valid_loss_scope (scope) ||
      (lineages != CRPX_DLI_REPRESENTED_LINEAGES && lineages != CRPX_DLI_FULL_SPECIES_LINEAGES))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (count > SIZE_MAX / sizeof (*results)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  /* Estimate family size from one gene. Choose smaller blocks for heterogeneous inputs. */
  size_t grain = crpx_batch_block (512, crpx_tree_node_count (genes[0]));
  crpx_execution_options plan = crpx_batch_plan (options, grain);
  unsigned workers = crpx_batch_workers (count, &plan);
  if (slots < workers) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  for (unsigned i = 0; i < workers; ++i) {
    if (!workspaces[i]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    for (unsigned j = 0; j < i; ++j)
      if (workspaces[i] == workspaces[j]) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  dli_batch batch = {species, genes, tip_maps, scope, lineages, workspaces, results};
  crpx_status status = crpx_batch_run (count, reconcile_family, &batch, &plan, statuses);
  /* Each worker's last family depends on scheduling. Only indexed results have a stable identity. */
  for (unsigned i = 0; i < workers; ++i) {
    workspaces[i]->valid = false;
    workspaces[i]->all_roots.count = 0;
  }
  return status;
}

crpx_status
crpx_dli_reconcile_batch (const crpx_dli_species *species, const crpx_tree *const *genes,
                          const crpx_node_id *const *tip_maps, size_t count, crpx_dli_loss_scope scope,
                          crpx_dli_workspace *const *workspaces, size_t slots, crpx_dli_result *results,
                          const crpx_execution_options *options, crpx_status *statuses)
{
  return crpx_dli_reconcile_batch_with_scopes (species, genes, tip_maps, count, scope, CRPX_DLI_REPRESENTED_LINEAGES,
                                               workspaces, slots, results, options, statuses);
}
