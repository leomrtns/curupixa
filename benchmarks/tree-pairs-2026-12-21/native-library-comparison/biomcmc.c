/* SPDX-License-Identifier: GPL-2.0-or-later */
/* Separate translation unit: upstream's unsigned-char bool typedef cannot coexist with stdbool.h. */
#include "bench.h"
#include <biomcmc.h>
#include <splitset_distances.h>
#include <reconciliation.h>
typedef struct {
  topology t;
} tree;
typedef struct {
  speciestree species;
  reconciliation rec;
  splitset splits;
  struct genetree_struct gene;
} pair;
static void *
create (const fixture *f)
{
  tree *p = calloc (1, sizeof (*p));
  topology t = p->t = new_topology ((int)f->tips);
  for (size_t i = 0; i < f->tips - 1; i++)
    create_parent_node_from_children (t, (int)(f->tips + i), (int)f->children[2 * i], (int)f->children[2 * i + 1]);
  t->root = t->nodelist[t->nnodes - 1];
  t->root->up = NULL;
  t->root->sister = t->root;
  t->taxlabel = new_char_vector ((int)f->tips);
  for (size_t i = 0; i < f->tips; i++) {
    char name[32];
    snprintf (name, sizeof (name), "%zu", i);
    char_vector_add_string_at_position (t->taxlabel, name, (int)i);
  }
  return p;
}
static void
destroy (void *p)
{
  tree *t = p;
  del_topology (t->t);
  free (t);
}
static uint64_t
walk (topol_node v, uint64_t *sum)
{
  uint64_t n = v->internal ? walk (v->left, sum) + walk (v->right, sum) : 1;
  *sum += n;
  return n;
}
static uint64_t
links (void *p)
{
  uint64_t sum = 0;
  walk (((tree *)p)->t->root, &sum);
  return sum;
}
static void *
traversal_new (void *p)
{
  return calloc ((size_t)((tree *)p)->t->nnodes, sizeof (uint64_t));
}
static void
traversal_free (void *p)
{
  free (p);
}
static void
refresh (void *p, void *w)
{
  (void)w;
  update_topology_traversal (((tree *)p)->t);
}
static uint64_t
cached (void *p, void *w)
{
  uint64_t *counts = w;
  tree *x = p;
  topology t = x->t;
  uint64_t sum = (uint64_t)t->nleaves;
  for (int i = 0; i < t->nleaves; i++) counts[i] = 1;
  for (int i = 0; i < t->nleaves - 1; i++) {
    topol_node v = t->postorder[i];
    counts[v->id] = counts[v->left->id] + counts[v->right->id];
    sum += counts[v->id];
  }
  return sum;
}
static void
move (void *p, size_t a, size_t b)
{
  topology t = ((tree *)p)->t;
  apply_spr_at_nodes (t, t->nodelist[a], t->nodelist[b], false);
}
static void *
pair_new (void *g, void *s, int mode)
{
  topology gene = ((tree *)g)->t, sp = ((tree *)s)->t;
  if (!gene->traversal_updated) update_topology_traversal (gene);
  if (!sp->traversal_updated) update_topology_traversal (sp);
  pair *p = calloc (1, sizeof (*p));
  /* Explicit identity ordering prevents upstream's optional lexical reordering of species IDs. */
  int *order = malloc ((size_t)sp->nleaves * sizeof (*order));
  for (int i = 0; i < sp->nleaves; i++) order[i] = i;
  if (mode == 3) p->species = new_speciestree (sp, order);
  else {
    free (order);
    p->species = calloc (1, sizeof (*p->species));
    p->species->ref_counter = 1;
    p->species->t = sp;
    sp->ref_counter++;
  }
  p->rec = new_reconciliation (gene->nleaves, sp->nleaves);
  for (int i = 0; i < gene->nleaves; i++) { p->rec->sp_id[i] = i; p->rec->map_d[i] = sp->nodelist[i]; }
  initialize_reconciliation_sp_count (p->rec, sp->nleaves, gene->nleaves);
  p->gene.t = gene;
  p->gene.rec = p->rec;
  p->gene.sptre = p->species;
  if (mode != 3) p->splits = new_splitset_genespecies (gene, sp, p->rec);
  return p;
}
static void
pair_free (void *v)
{
  pair *p = v;
  del_splitset (p->splits);
  del_reconciliation (p->rec);
  del_speciestree (p->species);
  free (p);
}
static scores
compare (void *v, void *g, int mode)
{
  pair *p = v;
  topology t = ((tree *)g)->t;
  scores out = {0};
  if (!t->traversal_updated) update_topology_traversal (t);
  if (mode == 3) {
    p->gene.t = t;
    reconciliation_gene_tree_reconcile (&p->gene, p->species);
    out.dup = (uint64_t)p->rec->ndups;
    out.loss = (uint64_t)p->rec->nloss;
    out.coal = (uint64_t)p->rec->ndcos;
  } else {
    if (mode == 1) dSPR_gene_species_rf (t, p->species->t, p->splits);
    else dSPR_gene_species (t, p->species->t, p->splits);
    out.rf = (uint64_t)p->splits->rf;
    out.spr = (uint64_t)p->splits->spr;
    out.extra = (uint64_t)p->splits->spr_extra;
    out.hdist = (uint64_t)p->splits->hdist;
  }
  return out;
}
static size_t
storage (void *p)
{
  (void)p;
  return 0;
} /* No upstream owned-size API; the separate allocator run measures all allocations. */
const adapter biomcmc_adapter = {"biomcmc", create, destroy,  links,     traversal_new, traversal_free, refresh,
                                 cached,    move,   pair_new, pair_free, compare,       storage};
