/* SPDX-License-Identifier: GPL-2.0-or-later */
#include "bench.h"
#include <curupixa/gene_species.h>
#include <curupixa/sampling.h>
#include <curupixa/spr_distance.h>
#include <curupixa/reconciliation_roots.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define OK(x)                                                                                                          \
  do {                                                                                                                 \
    crpx_status status_ = (x);                                                                                         \
    if (status_ != CRPX_OK) {                                                                                          \
      fprintf (stderr, "%s: %s\n", #x, crpx_status_string (status_));                                                  \
      abort ();                                                                                                        \
    }                                                                                                                  \
  } while (0)
typedef struct {
  crpx_tree *t;
  crpx_node_id *tips;
} tree;
typedef struct {
  crpx_spr_workspace *spr;
  crpx_splitset *species_splits;
  crpx_ancestry_index *species;
  crpx_reconciliation_workspace *rec;
  crpx_node_id *mapping;
  tree *target;
} pair;
static void *
create (const fixture *f)
{
  tree *t = calloc (1, sizeof (*t));
  OK (crpx_tree_from_binary_history (f->tips, f->children, 2 * f->tips - 2, NULL, NULL, &t->t));
  OK (crpx_tree_set_rooted (t->t, 0));
  t->tips = calloc (f->tips, sizeof (*t->tips));
  for (size_t i = 0; i < crpx_tree_node_count (t->t); i++)
    if (crpx_tree_first_child (t->t, (crpx_node_id)i) == CRPX_NODE_NONE)
      t->tips[strtoul (crpx_tree_label (t->t, (crpx_node_id)i), NULL, 10)] = (crpx_node_id)i;
  return t;
}
static void
destroy (void *p)
{
  tree *t = p;
  crpx_tree_free (t->t);
  free (t->tips);
  free (t);
}
static uint64_t
walk (const crpx_tree *t, crpx_node_id v, uint64_t *sum)
{
  uint64_t count = 0;
  for (crpx_node_id c = crpx_tree_first_child (t, v); c != CRPX_NODE_NONE; c = crpx_tree_next_sibling (t, c))
    count += walk (t, c, sum);
  if (!count) count = 1;
  *sum += count;
  return count;
}
static uint64_t
links (void *p)
{
  tree *t = p;
  uint64_t sum = 0;
  walk (t->t, crpx_tree_root (t->t), &sum);
  return sum;
}
typedef struct {
  crpx_tree_workspace *w;
  uint64_t *counts;
} traversal;
static void *
traversal_new (void *p)
{
  traversal *x = calloc (1, sizeof (*x));
  tree *t = p;
  OK (crpx_tree_workspace_new (CRPX_TREE_WORKSPACE_TRAVERSAL, &x->w));
  x->counts = calloc (crpx_tree_node_count (t->t), sizeof (*x->counts));
  return x;
}
static void
traversal_free (void *p)
{
  traversal *x = p;
  if (x) { crpx_tree_workspace_free (x->w); free (x->counts); free (x); }
}
static void
refresh (void *p, void *w)
{
  OK (crpx_tree_workspace_refresh (((traversal *)w)->w, ((tree *)p)->t));
}
static uint64_t
cached (void *p, void *w)
{
  tree *t = p;
  traversal *x = w;
  const crpx_node_id *order = crpx_tree_workspace_postorder (x->w);
  uint64_t sum = 0;
  for (size_t i = 0; i < crpx_tree_node_count (t->t); i++) {
    crpx_node_id v = order[i], c = crpx_tree_first_child (t->t, v);
    uint64_t n = 0;
    for (; c != CRPX_NODE_NONE; c = crpx_tree_next_sibling (t->t, c)) n += x->counts[c];
    x->counts[v] = n ? n : 1;
    sum += x->counts[v];
  }
  return sum;
}
static void
move (void *p, size_t a, size_t b)
{
  tree *t = p;
  OK (crpx_tree_spr (t->t, t->tips[a], t->tips[b], .5));
}
/* mode: 0=full dSPR, 1=RF, 2=prepared split dSPR, 3=all-root reconciliation. */
static void *
pair_new (void *g, void *s, int mode)
{
  tree *gene = g, *sp = s;
  pair *p = calloc (1, sizeof (*p));
  p->target = sp;
  if (mode == 3) {
    OK (crpx_tree_set_rooted (sp->t, 1));
    OK (crpx_ancestry_index_new (sp->t, &p->species));
    OK (crpx_reconciliation_workspace_new (&p->rec));
    size_t n = crpx_tree_node_count (gene->t);
    p->mapping = malloc (n * sizeof (*p->mapping));
    for (size_t i = 0; i < n; i++) p->mapping[i] = CRPX_NODE_NONE;
    for (size_t i = 0; i < crpx_tree_leaf_count (gene->t); i++) p->mapping[gene->tips[i]] = sp->tips[i];
  } else {
    OK (crpx_spr_workspace_new (&p->spr));
    if (mode == 2) OK (crpx_splitset_from_tree (sp->t, sp->tips, crpx_tree_leaf_count (sp->t), &p->species_splits));
  }
  return p;
}
static void
pair_free (void *v)
{
  pair *p = v;
  crpx_spr_workspace_free (p->spr);
  crpx_splitset_free (p->species_splits);
  crpx_ancestry_index_free (p->species);
  crpx_reconciliation_workspace_free (p->rec);
  free (p->mapping);
  free (p);
}
static scores
compare (void *v, void *g, int mode)
{
  pair *p = v;
  tree *t = g;
  scores out = {0};
  crpx_spr_result result;
  if (mode == 3) {
    /* IDs are stable across the controlled move chains. Rebuild mapping for independent trees, whose preorder IDs differ. */
    for (size_t i = 0; i < crpx_tree_node_count (t->t); i++) p->mapping[i] = CRPX_NODE_NONE;
    for (size_t i = 0; i < crpx_tree_leaf_count (t->t); i++) p->mapping[t->tips[i]] = p->target->tips[i];
    const crpx_root_reconciliations *r;
    size_t d, l, c;
    OK (crpx_reconcile_all_roots_into (t->t, p->species, p->mapping, CRPX_RECONCILE_REPRESENTED_SPECIES, p->rec, &r));
    OK (crpx_root_reconciliations_minima (r, &d, &l, &c));
    out.dup = r->scores[d].duplications;
    out.loss = r->scores[l].losses;
    out.coal = r->scores[c].extra_lineages;
  } else if (mode == 1) {
    size_t rf;
    OK (crpx_tree_rf_distance (t->t, p->target->t, 0, &rf));
    out.rf = rf;
  } else {
    if (mode == 2) {
      crpx_splitset *gene;
      OK (crpx_splitset_from_tree (t->t, t->tips, crpx_tree_leaf_count (t->t), &gene));
      OK (crpx_splitset_spr_distance (gene, p->species_splits, p->spr, &result));
      crpx_splitset_free (gene);
    } else OK (crpx_tree_spr_distance (t->t, p->target->t, p->spr, &result));
    out.rf = result.rf;
    out.spr = result.spr;
    out.extra = result.spr_extra;
    out.hdist = result.hdist;
  }
  return out;
}
static size_t
storage (void *p)
{
  return crpx_tree_storage_size (((tree *)p)->t);
}
const adapter curupixa_adapter = {"curupixa", create, destroy,  links,     traversal_new, traversal_free, refresh,
                                  cached,     move,   pair_new, pair_free, compare,       storage};
