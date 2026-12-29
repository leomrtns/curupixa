/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */
/* The recurrence enumerates only the observed-tree histories defined below; it is not the extinction-aware model of Szöllősi et al. (2013),
   doi:10.1093/sysbio/syt054. */
/* Calculate dated or undated finite-history DTL reconciliation costs with explicit tip correspondence. */
#include "dtl.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* A state is an incoming species branch, or one open time segment thereof. Younger states precede older states. A boundary has zero, one or
   two successors. */
typedef struct {
  crpx_node_id species;
  size_t first, second, interval;
} species_state;
struct crpx_dtl_species {
  size_t nodes, state_count, origin;
  species_state *states;
  size_t *subtree_first, *subtree_last, *interval_first, *interval_end;
  uint8_t *leaves;
  bool dated;
};
typedef enum {
  HISTORY_TIP,
  HISTORY_DESCEND,
  HISTORY_LOSS,
  HISTORY_SPECIATION,
  HISTORY_DUPLICATION,
  HISTORY_TRANSFER
} history_action;
typedef struct {
  size_t first, second;
  history_action action;
} history_step;
typedef struct {
  crpx_node_id gene;
  size_t species;
} history_frame;

static int
compare_ages (const void *first, const void *second)
{
  double left = *(const double *)first, right = *(const double *)second;
  return (left > right) - (left < right);
}

void
crpx_dtl_species_free (crpx_dtl_species *species)
{
  if (!species) return;
  free (species->states);
  free (species->subtree_first);
  free (species->subtree_last);
  free (species->interval_first);
  free (species->interval_end);
  free (species->leaves);
  free (species);
}

crpx_status
crpx_dtl_species_new (const crpx_tree *tree, const double *ages, double origin_age, crpx_dtl_species **result)
{ /* Prepare species branches or dated segments for repeated reconciliations. */
  if (!result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *result = NULL;
  if (!tree || !crpx_tree_node_count (tree)) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_tree_validate_policy (tree, CRPX_TREE_REQUIRE_BINARY | CRPX_TREE_REQUIRE_ROOTED);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  size_t nodes = crpx_tree_node_count (tree);
  if (nodes > (SIZE_MAX / sizeof (size_t)) - 1) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  crpx_node_id root = crpx_tree_root (tree);
  if (ages && (!isfinite (origin_age) || !isfinite (ages[root]) || origin_age <= ages[root]))
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_tree_workspace *traversal = NULL;
  crpx_dtl_species *species = calloc (1, sizeof (*species));
  double *boundaries = ages ? malloc ((nodes + 1) * sizeof (*boundaries)) : NULL;
  size_t *oldest = malloc (nodes * sizeof (*oldest));
  if (!species || !oldest || (ages && !boundaries)) { status = CRPX_ERROR_ALLOCATION; goto done; }
  species->nodes = nodes;
  species->dated = ages != NULL;
  species->subtree_first = malloc (nodes * sizeof (size_t));
  species->subtree_last = malloc (nodes * sizeof (size_t));
  species->leaves = malloc (nodes * sizeof (*species->leaves));
  if (!species->subtree_first || !species->subtree_last || !species->leaves) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &traversal);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (traversal, tree);
  if (status != CRPX_OK) goto done;
  const crpx_node_id *preorder = crpx_tree_workspace_preorder (traversal);
  const crpx_node_id *postorder = crpx_tree_workspace_postorder (traversal);
  for (size_t position = 0; position < nodes; position++) {
    crpx_node_id node = preorder[position], parent = crpx_tree_parent (tree, node);
    species->subtree_first[node] = species->subtree_last[node] = position;
    species->leaves[node] = crpx_tree_first_child (tree, node) == CRPX_NODE_NONE;
    oldest[node] = SIZE_MAX;
    if (ages) {
      if (!isfinite (ages[node]) || ages[node] < 0 || (species->leaves[node] && ages[node] != 0) ||
          (parent != CRPX_NODE_NONE && ages[parent] <= ages[node])) {
        status = CRPX_ERROR_INVALID_ARGUMENT;
        goto done;
      }
      boundaries[position] = ages[node];
    }
  }
  for (size_t position = 0; position < nodes; position++) {
    crpx_node_id node = postorder[position], parent = crpx_tree_parent (tree, node);
    if (parent != CRPX_NODE_NONE && species->subtree_last[node] > species->subtree_last[parent])
      species->subtree_last[parent] = species->subtree_last[node];
  }
  size_t intervals = 1, state_count = nodes;
  if (ages) {
    boundaries[nodes] = origin_age;
    qsort (boundaries, nodes + 1, sizeof (*boundaries), compare_ages);
    size_t distinct = 1;
    for (size_t index = 1; index <= nodes; index++)
      if (boundaries[index] != boundaries[distinct - 1]) boundaries[distinct++] = boundaries[index];
    intervals = distinct - 1;
    state_count = 0;
    for (size_t interval = 0; interval < intervals; interval++)
      for (size_t node = 0; node < nodes; node++) {
        crpx_node_id parent = crpx_tree_parent (tree, (crpx_node_id)node);
        double upper = parent == CRPX_NODE_NONE ? origin_age : ages[parent];
        if (ages[node] <= boundaries[interval] && upper >= boundaries[interval + 1]) {
          if (state_count == SIZE_MAX) { status = CRPX_ERROR_OVERFLOW; goto done; }
          state_count++;
        }
      }
  }
  if (state_count > SIZE_MAX / sizeof (species_state) || intervals > SIZE_MAX / sizeof (size_t)) {
    status = CRPX_ERROR_OVERFLOW;
    goto done;
  }
  species->states = malloc (state_count * sizeof (*species->states));
  species->interval_first = malloc (intervals * sizeof (size_t));
  species->interval_end = malloc (intervals * sizeof (size_t));
  if (!species->states || !species->interval_first || !species->interval_end) {
    status = CRPX_ERROR_ALLOCATION;
    goto done;
  }
  species->state_count = state_count;
  size_t used = 0;
  for (size_t interval = 0; interval < intervals; interval++) {
    species->interval_first[interval] = used;
    for (size_t position = 0; position < nodes; position++) {
      crpx_node_id node = ages ? (crpx_node_id)position : postorder[position];
      crpx_node_id parent = crpx_tree_parent (tree, node);
      if (ages) {
        double upper = parent == CRPX_NODE_NONE ? origin_age : ages[parent];
        if (ages[node] > boundaries[interval] || upper < boundaries[interval + 1]) continue;
      }
      species_state state = {node, SIZE_MAX, SIZE_MAX, interval};
      if (ages && ages[node] < boundaries[interval]) state.first = oldest[node];
      else {
        crpx_node_id child = crpx_tree_first_child (tree, node);
        if (child != CRPX_NODE_NONE) {
          state.first = oldest[child];
          state.second = oldest[crpx_tree_next_sibling (tree, child)];
        }
      }
      species->states[used] = state;
      oldest[node] = used++;
    }
    species->interval_end[interval] = used;
  }
  species->origin = oldest[root];
  *result = species;
  species = NULL;
done:
  free (boundaries);
  free (oldest);
  crpx_tree_workspace_free (traversal);
  crpx_dtl_species_free (species);
  return CRPX_REPORT_STATUS (status);
}

size_t
crpx_dtl_species_states (const crpx_dtl_species *species)
{
  return species ? species->state_count : 0;
}

size_t
crpx_dtl_species_storage_size (const crpx_dtl_species *species)
{
  if (!species) return 0;
  size_t intervals = species->states[species->state_count - 1].interval + 1;
  return sizeof (*species) + species->state_count * sizeof (species_state) +
         species->nodes * (2 * sizeof (size_t) + sizeof (uint8_t)) + 2 * intervals * sizeof (size_t);
}

/* Fast minimum-cost evaluator. Each gene component is calculated once per direction; choosing a root joins its two component vectors. The
   original evaluator above remains available for compatibility and as an independent exhaustive-recipient reference. */
#include "reconciliation_graph_internal.h"
struct crpx_dtl_workspace {
  reconcile_graph graph;
  const crpx_dtl_species *species;
  crpx_dtl_costs costs;
  double *values;
  size_t *left, *right, *recipient_left, *recipient_right, *temporary;
  crpx_node_id *node, *tip_map;
  history_frame *stack;
  history_step *scratch;
  size_t cell_capacity, row_capacity, state_capacity, best_row;
  crpx_dtl_result result;
  bool valid;
};
crpx_status
crpx_dtl_workspace_new (crpx_dtl_workspace **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof (**out));
  return CRPX_REPORT_STATUS (*out ? CRPX_OK : CRPX_ERROR_ALLOCATION);
}
void
crpx_dtl_workspace_clear (crpx_dtl_workspace *w)
{
  if (!w) return;
  reconcile_graph_clear (&w->graph);
  free (w->values);
  free (w->left);
  free (w->right);
  free (w->node);
  free (w->tip_map);
  free (w->stack);
  free (w->recipient_left);
  free (w->recipient_right);
  free (w->temporary);
  free (w->scratch);
  memset (w, 0, sizeof (*w));
}
void
crpx_dtl_workspace_free (crpx_dtl_workspace *w)
{
  if (w) { crpx_dtl_workspace_clear (w); free (w); }
}
size_t
crpx_dtl_workspace_storage_size (const crpx_dtl_workspace *w)
{
  return w ? sizeof (*w) + w->graph.capacity * (sizeof (reconcile_vertex) + sizeof (crpx_node_id)) +
                 w->cell_capacity * sizeof (double) +
                 w->row_capacity * (2 * sizeof (size_t) + 2 * sizeof (crpx_node_id) + sizeof (history_frame)) +
                 w->state_capacity * (3 * sizeof (size_t) + sizeof (history_step))
           : 0;
}
static crpx_status
dtl_reserve (crpx_dtl_workspace *w, size_t rows, size_t states)
{
  if (rows > SIZE_MAX / states || rows * states > SIZE_MAX / sizeof (double) ||
      rows > SIZE_MAX / sizeof (history_frame) || states > SIZE_MAX / sizeof (history_step))
    return CRPX_ERROR_OVERFLOW;
  if (rows * states > w->cell_capacity) {
    double *v = malloc (rows * states * sizeof (*v));
    if (!v) return CRPX_ERROR_ALLOCATION;
    free (w->values);
    w->values = v;
    w->cell_capacity = rows * states;
  }
  if (rows > w->row_capacity) {
    size_t *a = malloc (rows * sizeof (*a)), *b = malloc (rows * sizeof (*b));
    crpx_node_id *n = malloc (rows * sizeof (*n)), *t = malloc (rows * sizeof (*t));
    history_frame *f = malloc (rows * sizeof (*f));
    if (!a || !b || !n || !t || !f) {
      free (a);
      free (b);
      free (n);
      free (t);
      free (f);
      return CRPX_ERROR_ALLOCATION;
    }
    free (w->left);
    free (w->right);
    free (w->node);
    free (w->tip_map);
    free (w->stack);
    w->left = a;
    w->right = b;
    w->node = n;
    w->tip_map = t;
    w->stack = f;
    w->row_capacity = rows;
  }
  if (states > w->state_capacity) {
    size_t *a = malloc (states * sizeof (*a)), *b = malloc (states * sizeof (*b)), *t = malloc (states * sizeof (*t));
    history_step *h = malloc (states * sizeof (*h));
    if (!a || !b || !t || !h) {
      free (a);
      free (b);
      free (t);
      free (h);
      return CRPX_ERROR_ALLOCATION;
    }
    free (w->recipient_left);
    free (w->recipient_right);
    free (w->temporary);
    free (w->scratch);
    w->recipient_left = a;
    w->recipient_right = b;
    w->temporary = t;
    w->scratch = h;
    w->state_capacity = states;
  }
  return CRPX_OK;
}
/* Minimise a vector, breaking ties by state ID. SIZE_MAX represents an unavailable transfer recipient. */
static size_t
cheaper_state (const double *values, size_t a, size_t b)
{
  if (a == SIZE_MAX) return b;
  if (b == SIZE_MAX) return a;
  return values[a] < values[b] || (values[a] == values[b] && a < b) ? a : b;
}
static void
dtl_best_recipients (crpx_dtl_workspace *w, const double *values, size_t *out)
{
  const crpx_dtl_species *s = w->species;
  size_t state_count = s->state_count;
  if (s->dated) {
    /* The donor cannot receive its own transfer. Keep the runner-up for the cheapest donor. */
    for (size_t i = 0; i < state_count;) {
      size_t end = s->interval_end[s->states[i].interval], first = SIZE_MAX, second = SIZE_MAX;
      for (size_t j = i; j < end; j++) {
        size_t best = cheaper_state (values, first, j);
        if (best == j) {
          second = first;
          first = j;
        } else second = cheaper_state (values, second, j);
      }
      for (size_t j = i; j < end; j++) out[j] = j == first ? second : first;
      i = end;
    }
  } else {
    /* Incomparable recipients lie in a sibling subtree of some ancestor. Subtree minima then a downward outside pass exclude both donor
       descendants and its ancestors, without scanning every recipient for every donor. */
    for (size_t i = 0; i < state_count; i++) {
      size_t best = i;
      species_state state = s->states[i];
      if (state.first != SIZE_MAX) best = cheaper_state (values, best, w->temporary[state.first]);
      if (state.second != SIZE_MAX) best = cheaper_state (values, best, w->temporary[state.second]);
      w->temporary[i] = best;
      out[i] = SIZE_MAX;
    }
    for (size_t i = state_count; i > 0;) {
      species_state state = s->states[--i];
      if (state.first != SIZE_MAX)
        out[state.first] =
            cheaper_state (values, out[i], state.second == SIZE_MAX ? SIZE_MAX : w->temporary[state.second]);
      if (state.second != SIZE_MAX) out[state.second] = cheaper_state (values, out[i], w->temporary[state.first]);
    }
  }
}
/* Keep the first minimum on ties; alternative histories are not summed in reconciliation. */
static void
consider_minimum (double candidate, history_step step, double *value, history_step *chosen)
{
  if (candidate < *value) { *value = candidate; *chosen = step; }
}

static void
dtl_minimum_row (crpx_dtl_workspace *w, size_t row_id, history_step *steps)
{
  const crpx_dtl_species *s = w->species;
  size_t state_count = s->state_count, left_row = w->left[row_id], right_row = w->right[row_id];
  bool internal = left_row != SIZE_MAX;
  double *row = w->values + row_id * state_count;
  const double *left = internal ? w->values + left_row * state_count : NULL;
  const double *right = internal ? w->values + right_row * state_count : NULL;
  if (internal) {
    dtl_best_recipients (w, left, w->recipient_left);
    dtl_best_recipients (w, right, w->recipient_right);
  }
  for (size_t i = 0; i < state_count; i++) {
    species_state state = s->states[i];
    double best = INFINITY;
    history_step choice = {SIZE_MAX, SIZE_MAX, HISTORY_TIP};
    if (state.first == SIZE_MAX) {
      if (!internal && w->tip_map[w->node[row_id]] == state.species) best = 0;
    } else if (state.second == SIZE_MAX)
      consider_minimum (row[state.first], (history_step){state.first, SIZE_MAX, HISTORY_DESCEND}, &best, &choice);
    else {
      consider_minimum (w->costs.loss + row[state.first], (history_step){state.first, SIZE_MAX, HISTORY_LOSS}, &best,
                        &choice);
      consider_minimum (w->costs.loss + row[state.second], (history_step){state.second, SIZE_MAX, HISTORY_LOSS}, &best,
                        &choice);
      if (internal) {
        consider_minimum (left[state.first] + right[state.second],
                          (history_step){state.first, state.second, HISTORY_SPECIATION}, &best, &choice);
        consider_minimum (left[state.second] + right[state.first],
                          (history_step){state.second, state.first, HISTORY_SPECIATION}, &best, &choice);
      }
    }
    if (internal) {
      consider_minimum (w->costs.duplication + left[i] + right[i], (history_step){i, i, HISTORY_DUPLICATION}, &best,
                        &choice);
      /* Either child can transfer. The other stays on the donor branch i. */
      size_t right_recipient = w->recipient_right[i], left_recipient = w->recipient_left[i];
      if (right_recipient != SIZE_MAX)
        consider_minimum (w->costs.transfer + left[i] + right[right_recipient],
                          (history_step){i, right_recipient, HISTORY_TRANSFER}, &best, &choice);
      if (left_recipient != SIZE_MAX)
        consider_minimum (w->costs.transfer + left[left_recipient] + right[i],
                          (history_step){left_recipient, i, HISTORY_TRANSFER}, &best, &choice);
    }
    row[i] = best;
    if (steps) steps[i] = choice;
  }
}
static void
dtl_component (crpx_dtl_workspace *w, crpx_node_id node, size_t excluded, size_t row)
{
  size_t children[2], count = reconcile_graph_inputs (&w->graph, node, excluded, children);
  w->node[row] = node;
  w->left[row] = count ? children[0] : SIZE_MAX;
  w->right[row] = count ? children[1] : SIZE_MAX;
  dtl_minimum_row (w, row, NULL);
}
static void
dtl_trace_mapping (crpx_dtl_workspace *w, crpx_dtl_mapping *mapping, crpx_dtl_counts *counts)
{
  size_t used = 1;
  w->stack[0] = (history_frame){(crpx_node_id)w->best_row, w->species->origin};
  *counts = (crpx_dtl_counts){0, 0, 0};
  while (used) {
    history_frame f = w->stack[--used];
    size_t row = f.gene;
    dtl_minimum_row (w, row, w->scratch);
    history_step step = w->scratch[f.species];
    while (step.action == HISTORY_DESCEND || step.action == HISTORY_LOSS) {
      counts->losses += step.action == HISTORY_LOSS;
      f.species = step.first;
      step = w->scratch[f.species];
    }
    crpx_dtl_mapping m = {CRPX_DTL_TIP, w->species->states[f.species].species, CRPX_NODE_NONE};
    if (step.action != HISTORY_TIP) {
      if (step.action == HISTORY_SPECIATION) m.event = CRPX_DTL_SPECIATION;
      else if (step.action == HISTORY_DUPLICATION) {
        m.event = CRPX_DTL_DUPLICATION;
        counts->duplications++;
      } else {
        m.event = CRPX_DTL_TRANSFER;
        counts->transfers++;
        size_t recipient = step.first == f.species ? step.second : step.first;
        m.recipient = w->species->states[recipient].species;
      }
      w->stack[used++] = (history_frame){(crpx_node_id)w->left[row], step.first};
      w->stack[used++] = (history_frame){(crpx_node_id)w->right[row], step.second};
    }
    if (mapping) mapping[w->node[row]] = m;
  }
}
crpx_status
crpx_dtl_reconcile (const crpx_tree *gene, const crpx_dtl_species *s, const crpx_node_id *map,
                    const crpx_dtl_costs *costs, crpx_dtl_workspace *w, crpx_dtl_result *out)
{
  if (w) w->valid = false;
  if (!gene || !s || !map || !costs || !w || !out || !isfinite (costs->duplication) || costs->duplication < 0 ||
      !isfinite (costs->transfer) || costs->transfer < 0 || !isfinite (costs->loss) || costs->loss < 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = reconcile_graph_prepare (&w->graph, gene, crpx_tree_is_rooted (gene));
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  reconcile_graph *g = &w->graph;
  size_t rows = g->rooted ? g->nodes : g->directions + 1;
  /* Frame row IDs use the public fixed-width node type; reject sizes beyond its range rather than truncate. */
  if (rows >= CRPX_NODE_NONE) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  status = dtl_reserve (w, rows, s->state_count);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  w->species = s;
  w->costs = *costs;
  for (size_t i = 0; i < g->nodes; i++) {
    w->tip_map[i] = crpx_tree_first_child (gene, (crpx_node_id)i) == CRPX_NODE_NONE ? map[i] : CRPX_NODE_NONE;
    if (crpx_tree_first_child (gene, (crpx_node_id)i) == CRPX_NODE_NONE && (map[i] >= s->nodes || !s->leaves[map[i]]))
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  }
  for (size_t i = g->visited; i > 0;) {
    crpx_node_id x = g->order[--i];
    size_t slot = reconcile_graph_slot (g, x, g->v[x].parent);
    if (g->rooted) dtl_component (w, x, slot, x);
    else if (slot != SIZE_MAX) dtl_component (w, x, slot, g->v[x].offset + slot);
  }
  w->result = (crpx_dtl_result){.cost = INFINITY};
  if (g->rooted || g->visited == 1) {
    if (!g->rooted) dtl_component (w, g->root, SIZE_MAX, 0);
    w->best_row = g->rooted ? g->root : 0;
    w->result.cost = w->values[w->best_row * s->state_count + s->origin];
    w->result.first = g->root;
    w->result.second = CRPX_NODE_NONE;
    w->result.rootings = 1;
  } else {
    for (size_t i = 0; i < g->visited; i++) {
      crpx_node_id x = g->order[i];
      reconcile_vertex *v = g->v + x;
      for (size_t j = 0; j < v->degree; j++) if (v->adjacent[j] != v->parent) dtl_component (w, x, j, v->offset + j);
    }
    size_t virtual_row = g->directions, best_left = 0, best_right = 0;
    for (size_t i = 0; i < g->nodes; i++) {
      reconcile_vertex *v = g->v + i;
      for (size_t j = 0; j < v->degree; j++) if (i < v->adjacent[j]) {
        size_t left = v->offset + j, right = g->v[v->adjacent[j]].offset + v->reverse[j];
        w->left[virtual_row] = left;
        w->right[virtual_row] = right;
        dtl_minimum_row (w, virtual_row, NULL);
        double value = w->values[virtual_row * s->state_count + s->origin];
        w->result.rootings++;
        if (value < w->result.cost) {
          w->result.cost = value;
          w->result.first = (crpx_node_id)i;
          w->result.second = v->adjacent[j];
          best_left = left;
          best_right = right;
        }
      }
    }
    w->left[virtual_row] = best_left;
    w->right[virtual_row] = best_right;
    w->node[virtual_row] = g->suppressed != CRPX_NODE_NONE ? g->suppressed : (crpx_node_id)g->nodes;
    w->best_row = virtual_row;
    dtl_minimum_row (w, virtual_row, NULL);
  }
  if (!isfinite (w->result.cost)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  dtl_trace_mapping (w, NULL, &w->result.counts);
  w->valid = true;
  *out = w->result;
  return CRPX_OK;
}
size_t
crpx_dtl_mapping_size (const crpx_dtl_workspace *w)
{
  return w && w->valid
             ? w->graph.nodes + (!w->graph.rooted && w->graph.suppressed == CRPX_NODE_NONE && w->graph.visited > 1)
             : 0;
}
crpx_status
crpx_dtl_get_mapping (crpx_dtl_workspace *w, crpx_dtl_mapping *map, size_t capacity, crpx_dtl_counts *output_counts)
{
  if (!w || !w->valid || !map) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (capacity < crpx_dtl_mapping_size (w)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  crpx_dtl_counts counts;
  dtl_trace_mapping (w, map, &counts);
  if (output_counts) *output_counts = counts;
  return CRPX_OK;
}

/* Partition evaluation has a distinct name and fixed-root contract. It shares storage with reconciliation but never searches roots. Retain
   the recipient-enumerating sum recurrence because its partition output is a separate capability from minimum-cost reconciliation. */
static void
add_log_weight (double log_weight, double *log_total)
{
  if (log_weight == -INFINITY) return;
  if (*log_total == -INFINITY) *log_total = log_weight;
  else {
    double high = fmax (*log_total, log_weight), low = fmin (*log_total, log_weight);
    *log_total = high + log1p (exp (low - high));
  }
}
static bool
partition_transfer_allowed (const crpx_dtl_species *s, size_t donor, size_t recipient)
{
  if (donor == recipient) return false;
  if (s->dated) return true;
  crpx_node_id a = s->states[donor].species, b = s->states[recipient].species;
  return !(s->subtree_first[a] <= s->subtree_first[b] && s->subtree_first[b] <= s->subtree_last[a]) &&
         !(s->subtree_first[b] <= s->subtree_first[a] && s->subtree_first[a] <= s->subtree_last[b]);
}
crpx_status
crpx_dtl_log_partition (const crpx_tree *gene, const crpx_dtl_species *s, const crpx_node_id *map,
                        const crpx_dtl_costs *costs, crpx_dtl_workspace *w, double *out)
{
  if (w) w->valid = false;
  if (!gene || !s || !map || !costs || !w || !out || !isfinite (costs->duplication) || costs->duplication < 0 ||
      !isfinite (costs->transfer) || costs->transfer < 0 || !isfinite (costs->loss) || costs->loss < 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_tree_validate_policy (gene, CRPX_TREE_REQUIRE_ROOTED);
  if (status == CRPX_OK) status = reconcile_graph_prepare (&w->graph, gene, true);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  reconcile_graph *g = &w->graph;
  size_t state_count = s->state_count;
  status = dtl_reserve (w, g->nodes, state_count);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  for (size_t p = g->visited; p > 0;) {
    crpx_node_id node = g->order[--p];
    size_t children[2];
    size_t count = reconcile_graph_inputs (g, node, reconcile_graph_slot (g, node, g->v[node].parent), children);
    if (!count && (map[node] >= s->nodes || !s->leaves[map[node]]))
      return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
    double *row = w->values + node * state_count;
    const double *left = count ? w->values + children[0] * state_count : NULL,
                 *right = count ? w->values + children[1] * state_count : NULL;
    for (size_t i = 0; i < state_count; i++) {
      species_state state = s->states[i];
      double log_total = -INFINITY;
      if (state.first == SIZE_MAX) {
        if (!count && map[node] == state.species) log_total = 0;
      } else if (state.second == SIZE_MAX) add_log_weight (row[state.first], &log_total);
      else {
        add_log_weight (-costs->loss + row[state.first], &log_total);
        add_log_weight (-costs->loss + row[state.second], &log_total);
        if (count) {
          add_log_weight (left[state.first] + right[state.second], &log_total);
          add_log_weight (left[state.second] + right[state.first], &log_total);
        }
      }
      if (count) {
        add_log_weight (-costs->duplication + left[i] + right[i], &log_total);
        /* Every admissible recipient contributes to the sum, including suboptimal histories. */
        for (size_t j = s->interval_first[state.interval]; j < s->interval_end[state.interval]; j++)
          if (partition_transfer_allowed (s, i, j)) {
            add_log_weight (-costs->transfer + left[i] + right[j], &log_total);
            add_log_weight (-costs->transfer + left[j] + right[i], &log_total);
          }
      }
      row[i] = log_total;
    }
  }
  double value = w->values[g->root * state_count + s->origin];
  if (!isfinite (value)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  *out = value;
  return CRPX_OK;
}
