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
struct crpx_dtl_workspace {
  double *values;
  history_step *steps;
  crpx_node_id *first_child, *second_child;
  history_frame *stack;
  size_t cell_capacity, gene_capacity, gene_nodes;
  crpx_node_id root;
  const crpx_dtl_species *species;
  crpx_tree_workspace *traversal;
  crpx_dtl_mode mode;
  bool valid;
};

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

crpx_status
crpx_dtl_workspace_new (crpx_dtl_workspace **result)
{
  if (!result) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *result = calloc (1, sizeof (**result));
  return CRPX_REPORT_STATUS (*result ? CRPX_OK : CRPX_ERROR_ALLOCATION);
}

void
crpx_dtl_workspace_clear (crpx_dtl_workspace *workspace)
{
  if (!workspace) return;
  free (workspace->values);
  free (workspace->steps);
  free (workspace->first_child);
  free (workspace->second_child);
  free (workspace->stack);
  crpx_tree_workspace_free (workspace->traversal);
  memset (workspace, 0, sizeof (*workspace));
}

void
crpx_dtl_workspace_free (crpx_dtl_workspace *workspace)
{
  if (!workspace) return;
  crpx_dtl_workspace_clear (workspace);
  free (workspace);
}

size_t
crpx_dtl_workspace_storage_size (const crpx_dtl_workspace *workspace)
{
  if (!workspace) return 0;
  return sizeof (*workspace) + crpx_tree_workspace_storage_size (workspace->traversal) +
         workspace->cell_capacity * (sizeof (double) + sizeof (history_step)) +
         workspace->gene_capacity * (2 * sizeof (crpx_node_id) + sizeof (history_frame));
}

static crpx_status
reserve_dtl (crpx_dtl_workspace *workspace, size_t gene_nodes, size_t species_states)
{
  if (gene_nodes > SIZE_MAX / species_states) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  size_t cells = gene_nodes * species_states;
  if (cells > SIZE_MAX / sizeof (history_step) || cells > SIZE_MAX / sizeof (double) ||
      gene_nodes > SIZE_MAX / sizeof (history_frame))
    return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  if (cells > workspace->cell_capacity) {
    double *values = malloc (cells * sizeof (*values));
    history_step *steps = malloc (cells * sizeof (*steps));
    if (!values || !steps) { free (values); free (steps); return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION); }
    free (workspace->values);
    free (workspace->steps);
    workspace->values = values;
    workspace->steps = steps;
    workspace->cell_capacity = cells;
  }
  if (gene_nodes > workspace->gene_capacity) {
    crpx_node_id *first = malloc (gene_nodes * sizeof (*first));
    crpx_node_id *second = malloc (gene_nodes * sizeof (*second));
    history_frame *stack = malloc (gene_nodes * sizeof (*stack));
    if (!first || !second || !stack) {
      free (first);
      free (second);
      free (stack);
      return CRPX_REPORT_STATUS (CRPX_ERROR_ALLOCATION);
    }
    free (workspace->first_child);
    free (workspace->second_child);
    free (workspace->stack);
    workspace->first_child = first;
    workspace->second_child = second;
    workspace->stack = stack;
    workspace->gene_capacity = gene_nodes;
  }
  return CRPX_OK;
}

/* Both modes enumerate exactly the same histories; only addition of alternative histories differs. Products are sums of costs, or sums of
   log weights. */
static void
consider_history (crpx_dtl_mode mode, double candidate, history_step step, double *value, history_step *chosen)
{
  if (mode == CRPX_DTL_MINIMUM_COST) {
    if (candidate < *value) { *value = candidate; *chosen = step; }
  } else if (candidate != -INFINITY) {
    if (*value == -INFINITY) *value = candidate;
    else {
      double larger = *value > candidate ? *value : candidate;
      double smaller = *value > candidate ? candidate : *value;
      *value = larger + log1p (exp (smaller - larger));
    }
  }
}

static bool
transfer_allowed (const crpx_dtl_species *species, size_t donor, size_t recipient)
{
  if (donor == recipient) return false;
  if (species->dated) return true;
  crpx_node_id first = species->states[donor].species, second = species->states[recipient].species;
  bool second_below_first = species->subtree_first[first] <= species->subtree_first[second] &&
                            species->subtree_first[second] <= species->subtree_last[first];
  bool first_below_second = species->subtree_first[second] <= species->subtree_first[first] &&
                            species->subtree_first[first] <= species->subtree_last[second];
  return !second_below_first && !first_below_second;
}

crpx_status
crpx_dtl_evaluate (const crpx_tree *gene, const crpx_dtl_species *species, const crpx_node_id *tip_map,
                   const crpx_dtl_costs *costs, crpx_dtl_mode mode, crpx_dtl_workspace *workspace, double *value)
{ /* Score the same finite histories by minimisation or log-summation; gene copies keep distinct identities. */
  if (workspace) workspace->valid = false;
  if (!gene || !species || !tip_map || !costs || !workspace || !value ||
      (mode != CRPX_DTL_MINIMUM_COST && mode != CRPX_DTL_LOG_PARTITION) || !isfinite (costs->duplication) ||
      costs->duplication < 0 || !isfinite (costs->transfer) || costs->transfer < 0 || !isfinite (costs->loss) ||
      costs->loss < 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = crpx_tree_validate_policy (gene, CRPX_TREE_REQUIRE_BINARY | CRPX_TREE_REQUIRE_ROOTED);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  size_t gene_nodes = crpx_tree_node_count (gene), states = species->state_count;
  if (!gene_nodes) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  status = reserve_dtl (workspace, gene_nodes, states);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  if (!workspace->traversal) status = crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &workspace->traversal);
  if (status == CRPX_OK) status = crpx_tree_workspace_refresh (workspace->traversal, gene);
  if (status != CRPX_OK) { crpx_tree_workspace_reset (workspace->traversal); return CRPX_REPORT_STATUS (status); }
  const crpx_node_id *postorder = crpx_tree_workspace_postorder (workspace->traversal);
  double duplication_weight = mode == CRPX_DTL_MINIMUM_COST ? costs->duplication : -costs->duplication;
  double transfer_weight = mode == CRPX_DTL_MINIMUM_COST ? costs->transfer : -costs->transfer;
  double loss_weight = mode == CRPX_DTL_MINIMUM_COST ? costs->loss : -costs->loss;
  for (size_t position = 0; position < gene_nodes; position++) {
    crpx_node_id node = postorder[position], first = crpx_tree_first_child (gene, node);
    crpx_node_id second = first == CRPX_NODE_NONE ? CRPX_NODE_NONE : crpx_tree_next_sibling (gene, first);
    workspace->first_child[node] = first;
    workspace->second_child[node] = second;
    if (first == CRPX_NODE_NONE && (tip_map[node] >= species->nodes || !species->leaves[tip_map[node]])) {
      status = CRPX_ERROR_INVALID_ARGUMENT;
      goto done;
    }
    double *row = workspace->values + node * states;
    const double *left = first == CRPX_NODE_NONE ? NULL : workspace->values + first * states;
    const double *right = second == CRPX_NODE_NONE ? NULL : workspace->values + second * states;
    for (size_t state_id = 0; state_id < states; state_id++) {
      species_state state = species->states[state_id];
      double best = mode == CRPX_DTL_MINIMUM_COST ? INFINITY : -INFINITY;
      history_step chosen = {SIZE_MAX, SIZE_MAX, HISTORY_TIP};
      if (state.first == SIZE_MAX) {
        if (first == CRPX_NODE_NONE && tip_map[node] == state.species) best = 0;
      } else if (state.second == SIZE_MAX) {
        consider_history (mode, row[state.first], (history_step){state.first, SIZE_MAX, HISTORY_DESCEND}, &best,
                          &chosen);
      } else {
        consider_history (mode, loss_weight + row[state.first], (history_step){state.first, SIZE_MAX, HISTORY_LOSS},
                          &best, &chosen);
        consider_history (mode, loss_weight + row[state.second], (history_step){state.second, SIZE_MAX, HISTORY_LOSS},
                          &best, &chosen);
        if (first != CRPX_NODE_NONE) {
          consider_history (mode, left[state.first] + right[state.second],
                            (history_step){state.first, state.second, HISTORY_SPECIATION}, &best, &chosen);
          consider_history (mode, left[state.second] + right[state.first],
                            (history_step){state.second, state.first, HISTORY_SPECIATION}, &best, &chosen);
        }
      }
      if (first != CRPX_NODE_NONE) {
        consider_history (mode, duplication_weight + left[state_id] + right[state_id],
                          (history_step){state_id, state_id, HISTORY_DUPLICATION}, &best, &chosen);
        for (size_t recipient = species->interval_first[state.interval];
             recipient < species->interval_end[state.interval]; recipient++) {
          if (!transfer_allowed (species, state_id, recipient)) continue;
          consider_history (mode, transfer_weight + left[state_id] + right[recipient],
                            (history_step){state_id, recipient, HISTORY_TRANSFER}, &best, &chosen);
          consider_history (mode, transfer_weight + left[recipient] + right[state_id],
                            (history_step){recipient, state_id, HISTORY_TRANSFER}, &best, &chosen);
        }
      }
      row[state_id] = best;
      workspace->steps[node * states + state_id] = chosen;
    }
  }
  {
    crpx_node_id root = crpx_tree_root (gene);
    double result = workspace->values[root * states + species->origin];
    if (!isfinite (result)) { status = CRPX_ERROR_OVERFLOW; goto done; }
    workspace->root = root;
    workspace->gene_nodes = gene_nodes;
    workspace->species = species;
    workspace->mode = mode;
    workspace->valid = true;
    *value = result;
  }
done:
  crpx_tree_workspace_reset (workspace->traversal);
  return CRPX_REPORT_STATUS (status);
}

crpx_status
crpx_dtl_traceback (crpx_dtl_workspace *workspace, crpx_dtl_mapping *mapping, size_t capacity, crpx_dtl_counts *counts)
{ /* Recover one minimum-cost event history from the most recent evaluation. */
  if (!workspace || !workspace->valid || workspace->mode != CRPX_DTL_MINIMUM_COST || !mapping || !counts)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (capacity < workspace->gene_nodes) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  const crpx_dtl_species *species = workspace->species;
  crpx_dtl_counts total = {0, 0, 0};
  size_t used = 1;
  workspace->stack[0] = (history_frame){workspace->root, species->origin};
  while (used) {
    history_frame frame = workspace->stack[--used];
    history_step step = workspace->steps[frame.gene * species->state_count + frame.species];
    while (step.action == HISTORY_DESCEND || step.action == HISTORY_LOSS) {
      if (step.action == HISTORY_LOSS) total.losses++;
      frame.species = step.first;
      step = workspace->steps[frame.gene * species->state_count + frame.species];
    }
    crpx_dtl_mapping entry = {CRPX_DTL_TIP, species->states[frame.species].species, CRPX_NODE_NONE};
    if (step.action != HISTORY_TIP) {
      if (step.action == HISTORY_SPECIATION) entry.event = CRPX_DTL_SPECIATION;
      else if (step.action == HISTORY_DUPLICATION) {
        entry.event = CRPX_DTL_DUPLICATION;
        total.duplications++;
      } else {
        entry.event = CRPX_DTL_TRANSFER;
        total.transfers++;
        size_t recipient = step.first == frame.species ? step.second : step.first;
        entry.recipient = species->states[recipient].species;
      }
      workspace->stack[used++] = (history_frame){workspace->first_child[frame.gene], step.first};
      workspace->stack[used++] = (history_frame){workspace->second_child[frame.gene], step.second};
    }
    mapping[frame.gene] = entry;
  }
  *counts = total;
  return CRPX_OK;
}

/* Fast minimum-cost evaluator. Each gene component is calculated once per direction; choosing a root joins its two component vectors. The
   original evaluator above remains available for compatibility and as an independent exhaustive-recipient reference. */
#include "reconciliation_graph_internal.h"
struct crpx_dtl_optimiser {
  reconcile_graph graph;
  const crpx_dtl_species *species;
  crpx_dtl_costs costs;
  double *values;
  size_t *left, *right, *recipient_left, *recipient_right, *temporary;
  crpx_node_id *node, *tip_map;
  history_frame *stack;
  history_step *scratch;
  size_t cell_capacity, row_capacity, state_capacity, best_row;
  crpx_dtl_optimum result;
  bool valid;
};
crpx_status
crpx_dtl_optimiser_new (crpx_dtl_optimiser **out)
{
  if (!out) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  *out = calloc (1, sizeof (**out));
  return CRPX_REPORT_STATUS (*out ? CRPX_OK : CRPX_ERROR_ALLOCATION);
}
void
crpx_dtl_optimiser_free (crpx_dtl_optimiser *w)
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
  free (w);
}
size_t
crpx_dtl_optimiser_storage_size (const crpx_dtl_optimiser *w)
{
  return w ? sizeof (*w) + w->graph.capacity * (sizeof (reconcile_vertex) + sizeof (crpx_node_id)) +
                 w->cell_capacity * sizeof (double) +
                 w->row_capacity * (2 * sizeof (size_t) + 2 * sizeof (crpx_node_id) + sizeof (history_frame)) +
                 w->state_capacity * (3 * sizeof (size_t) + sizeof (history_step))
           : 0;
}
static crpx_status
optimise_reserve (crpx_dtl_optimiser *w, size_t rows, size_t states)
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
optimise_recipients (crpx_dtl_optimiser *w, const double *values, size_t *out)
{
  const crpx_dtl_species *s = w->species;
  size_t n = s->state_count;
  if (s->dated) {
    for (size_t i = 0; i < n;) {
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
    for (size_t i = 0; i < n; i++) {
      size_t best = i;
      species_state st = s->states[i];
      if (st.first != SIZE_MAX) best = cheaper_state (values, best, w->temporary[st.first]);
      if (st.second != SIZE_MAX) best = cheaper_state (values, best, w->temporary[st.second]);
      w->temporary[i] = best;
      out[i] = SIZE_MAX;
    }
    for (size_t i = n; i > 0;) {
      species_state st = s->states[--i];
      if (st.first != SIZE_MAX)
        out[st.first] = cheaper_state (values, out[i], st.second == SIZE_MAX ? SIZE_MAX : w->temporary[st.second]);
      if (st.second != SIZE_MAX) out[st.second] = cheaper_state (values, out[i], w->temporary[st.first]);
    }
  }
}
static void
optimise_row (crpx_dtl_optimiser *w, size_t row_id, history_step *steps)
{
  const crpx_dtl_species *s = w->species;
  size_t k = s->state_count, a = w->left[row_id], b = w->right[row_id];
  bool internal = a != SIZE_MAX;
  double *row = w->values + row_id * k;
  const double *left = internal ? w->values + a * k : NULL, *right = internal ? w->values + b * k : NULL;
  if (internal) {
    optimise_recipients (w, left, w->recipient_left);
    optimise_recipients (w, right, w->recipient_right);
  }
  for (size_t i = 0; i < k; i++) {
    species_state st = s->states[i];
    double best = INFINITY;
    history_step choice = {SIZE_MAX, SIZE_MAX, HISTORY_TIP};
    if (st.first == SIZE_MAX) {
      if (!internal && w->tip_map[w->node[row_id]] == st.species) best = 0;
    } else if (st.second == SIZE_MAX)
      consider_history (CRPX_DTL_MINIMUM_COST, row[st.first], (history_step){st.first, SIZE_MAX, HISTORY_DESCEND},
                        &best, &choice);
    else {
      consider_history (CRPX_DTL_MINIMUM_COST, w->costs.loss + row[st.first],
                        (history_step){st.first, SIZE_MAX, HISTORY_LOSS}, &best, &choice);
      consider_history (CRPX_DTL_MINIMUM_COST, w->costs.loss + row[st.second],
                        (history_step){st.second, SIZE_MAX, HISTORY_LOSS}, &best, &choice);
      if (internal) {
        consider_history (CRPX_DTL_MINIMUM_COST, left[st.first] + right[st.second],
                          (history_step){st.first, st.second, HISTORY_SPECIATION}, &best, &choice);
        consider_history (CRPX_DTL_MINIMUM_COST, left[st.second] + right[st.first],
                          (history_step){st.second, st.first, HISTORY_SPECIATION}, &best, &choice);
      }
    }
    if (internal) {
      consider_history (CRPX_DTL_MINIMUM_COST, w->costs.duplication + left[i] + right[i],
                        (history_step){i, i, HISTORY_DUPLICATION}, &best, &choice);
      size_t x = w->recipient_right[i], y = w->recipient_left[i];
      if (x != SIZE_MAX)
        consider_history (CRPX_DTL_MINIMUM_COST, w->costs.transfer + left[i] + right[x],
                          (history_step){i, x, HISTORY_TRANSFER}, &best, &choice);
      if (y != SIZE_MAX)
        consider_history (CRPX_DTL_MINIMUM_COST, w->costs.transfer + left[y] + right[i],
                          (history_step){y, i, HISTORY_TRANSFER}, &best, &choice);
    }
    row[i] = best;
    if (steps) steps[i] = choice;
  }
}
static void
optimise_component (crpx_dtl_optimiser *w, crpx_node_id node, size_t excluded, size_t row)
{
  size_t children[2], count = reconcile_graph_inputs (&w->graph, node, excluded, children);
  w->node[row] = node;
  w->left[row] = count ? children[0] : SIZE_MAX;
  w->right[row] = count ? children[1] : SIZE_MAX;
  optimise_row (w, row, NULL);
}
static void
optimise_trace (crpx_dtl_optimiser *w, crpx_dtl_mapping *mapping, crpx_dtl_counts *counts)
{
  size_t used = 1;
  w->stack[0] = (history_frame){(crpx_node_id)w->best_row, w->species->origin};
  *counts = (crpx_dtl_counts){0, 0, 0};
  while (used) {
    history_frame f = w->stack[--used];
    size_t row = f.gene;
    optimise_row (w, row, w->scratch);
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
crpx_dtl_optimise (const crpx_tree *gene, const crpx_dtl_species *s, const crpx_node_id *map,
                   const crpx_dtl_costs *costs, crpx_dtl_optimiser *w, crpx_dtl_optimum *out)
{
  if (w) w->valid = false;
  if (!gene || !s || !map || !costs || !w || !out || !isfinite (costs->duplication) || costs->duplication < 0 ||
      !isfinite (costs->transfer) || costs->transfer < 0 || !isfinite (costs->loss) || costs->loss < 0)
    return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  crpx_status status = reconcile_graph_prepare (&w->graph, gene);
  if (status != CRPX_OK) return CRPX_REPORT_STATUS (status);
  reconcile_graph *g = &w->graph;
  size_t rows = g->rooted ? g->nodes : g->directions + 1;
  /* Frame row IDs use the public fixed-width node type; reject sizes beyond its range rather than truncate. */
  if (rows >= CRPX_NODE_NONE) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  status = optimise_reserve (w, rows, s->state_count);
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
    if (g->rooted) optimise_component (w, x, slot, x);
    else if (slot != SIZE_MAX) optimise_component (w, x, slot, g->v[x].offset + slot);
  }
  w->result = (crpx_dtl_optimum){.cost = INFINITY};
  if (g->rooted || g->visited == 1) {
    if (!g->rooted) optimise_component (w, g->root, SIZE_MAX, 0);
    w->best_row = g->rooted ? g->root : 0;
    w->result.cost = w->values[w->best_row * s->state_count + s->origin];
    w->result.first = g->root;
    w->result.second = CRPX_NODE_NONE;
    w->result.rootings = 1;
  } else {
    for (size_t i = 0; i < g->visited; i++) {
      crpx_node_id x = g->order[i];
      reconcile_vertex *v = g->v + x;
      for (size_t j = 0; j < v->degree; j++)
        if (v->adjacent[j] != v->parent) optimise_component (w, x, j, v->offset + j);
    }
    size_t virtual_row = g->directions, best_left = 0, best_right = 0;
    for (size_t i = 0; i < g->nodes; i++) {
      reconcile_vertex *v = g->v + i;
      for (size_t j = 0; j < v->degree; j++) if (i < v->adjacent[j]) {
        size_t left = v->offset + j, right = g->v[v->adjacent[j]].offset + v->reverse[j];
        w->left[virtual_row] = left;
        w->right[virtual_row] = right;
        optimise_row (w, virtual_row, NULL);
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
    optimise_row (w, virtual_row, NULL);
  }
  if (!isfinite (w->result.cost)) return CRPX_REPORT_STATUS (CRPX_ERROR_OVERFLOW);
  optimise_trace (w, NULL, &w->result.counts);
  w->valid = true;
  *out = w->result;
  return CRPX_OK;
}
size_t
crpx_dtl_optimum_mapping_size (const crpx_dtl_optimiser *w)
{
  return w && w->valid
             ? w->graph.nodes + (!w->graph.rooted && w->graph.suppressed == CRPX_NODE_NONE && w->graph.visited > 1)
             : 0;
}
crpx_status
crpx_dtl_optimum_mapping (crpx_dtl_optimiser *w, crpx_dtl_mapping *map, size_t capacity)
{
  if (!w || !w->valid || !map) return CRPX_REPORT_STATUS (CRPX_ERROR_INVALID_ARGUMENT);
  if (capacity < crpx_dtl_optimum_mapping_size (w)) return CRPX_REPORT_STATUS (CRPX_ERROR_OUT_OF_RANGE);
  crpx_dtl_counts counts;
  optimise_trace (w, map, &counts);
  return CRPX_OK;
}
