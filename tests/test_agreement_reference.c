/* Copyright (C) 2026 Leonardo de Oliveira Martins; SPDX-License-Identifier: MIT */
/* Compare polynomial agreement dynamic programmes with independent exhaustive taxon-subset searches. Repeat each unrooted case under a
   different storage orientation so the metadata cannot conceal a rooting dependency. */
#include "tree_representatives.h"
#include "topology_randomise.h"
#include "random_stream.h"
#include <assert.h>
#include <stdio.h>
#include <string.h>
#define OK(x) assert ((x) == CRPX_OK)
static uint64_t
word (void *p)
{
  return crpx_rng_stream_next (p);
}
static void
compare (crpx_tree_space *space, crpx_tree_space *reroot, size_t n)
{
  crpx_representative_options dp = {.exhaustive_taxa_limit = 1};
  crpx_tree_representatives *a, *b, *ka, *kb, *other;
  OK (crpx_tree_space_find_mast (space, NULL, &a));
  OK (crpx_tree_space_find_mast (space, &dp, &b));
  assert (a->exact && b->exact && a->objective == b->objective);
  for (size_t j = 0; j < b->count; j++) {
    int found = 0;
    for (size_t i = 0; i < a->count; i++) found |= !memcmp (a->retained + i * n, b->retained + j * n, n);
    assert (found);
  }
  OK (crpx_tree_space_find_kast (space, NULL, &ka));
  OK (crpx_tree_space_find_kast (space, &dp, &kb));
  assert (ka->exact && kb->exact && ka->objective == kb->objective);
  assert (!memcmp (ka->retained, kb->retained, n));
  if (reroot) {
    OK (crpx_tree_space_find_kast (reroot, &dp, &other));
    assert (other->objective == kb->objective && !memcmp (other->retained, kb->retained, n));
    crpx_tree_representatives_free (other);
    OK (crpx_tree_space_find_mast (reroot, &dp, &other));
    assert (other->objective == b->objective);
    crpx_tree_representatives_free (other);
  }
  crpx_tree_representatives_free (a);
  crpx_tree_representatives_free (b);
  crpx_tree_representatives_free (ka);
  crpx_tree_representatives_free (kb);
}
int
main (void)
{
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, 38755, 0);
  const char *labels[] = {"A", "B", "C", "D", "E", "F", "G"};
  size_t cases = 0;
  for (size_t n = 6; n <= 7; n++)
    for (size_t rooted = 0; rooted < 2; rooted++)
      for (size_t rep = 0; rep < 40; rep++) {
        crpx_tree_space *space, *reroot = NULL;
        OK (crpx_tree_space_new (&space));
        OK (crpx_tree_space_set_rooted (space, rooted));
        if (!rooted) OK (crpx_tree_space_new (&reroot));
        size_t samples = 2 + rep % 3;
        for (size_t i = 0; i < samples; i++) {
          crpx_tree *tree;
          OK (crpx_tree_new_random_binary (n, labels, word, &stream, &tree));
          OK (crpx_tree_set_rooted (tree, rooted));
          OK (crpx_tree_space_add (space, tree, 1));
          if (!rooted) {
            crpx_node_id leaf = 0, out;
            while (crpx_tree_first_child (tree, leaf) != CRPX_NODE_NONE) leaf++;
            OK (crpx_tree_reroot_edge (tree, leaf, .5, CRPX_TREE_REUSE_BINARY_ROOT, &out));
            OK (crpx_tree_set_rooted (tree, false));
            OK (crpx_tree_space_add (reroot, tree, 1));
          }
          crpx_tree_free (tree);
        }
        compare (space, reroot, n);
        cases++;
        crpx_tree_space_free (space);
        crpx_tree_space_free (reroot);
      }
  printf ("%zu rooted/unrooted 6/7-tip DP-reference cases passed, including reroot invariance\n", cases);
}
