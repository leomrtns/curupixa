# `<curupixa/newick_space.h>`
Store collections of trees parsed from Newick data.

Include `<curupixa/newick_space.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/newick_space.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`tree.h`](tree.md) | Included automatically. |
## Public functions
[`crpx_tree_space_add()`](#crpx_tree_space_add), [`crpx_tree_space_add_newick()`](#crpx_tree_space_add_newick), [`crpx_tree_space_add_trees()`](#crpx_tree_space_add_trees), [`crpx_tree_space_add_trees_with_rooting()`](#crpx_tree_space_add_trees_with_rooting), [`crpx_tree_space_clone()`](#crpx_tree_space_clone), [`crpx_tree_space_compact()`](#crpx_tree_space_compact), [`crpx_tree_space_free()`](#crpx_tree_space_free), [`crpx_tree_space_frequency()`](#crpx_tree_space_frequency), [`crpx_tree_space_get()`](#crpx_tree_space_get), [`crpx_tree_space_is_rooted()`](#crpx_tree_space_is_rooted), [`crpx_tree_space_merge()`](#crpx_tree_space_merge), [`crpx_tree_space_new()`](#crpx_tree_space_new), [`crpx_tree_space_read_file()`](#crpx_tree_space_read_file), [`crpx_tree_space_read_file_with_rooting()`](#crpx_tree_space_read_file_with_rooting), [`crpx_tree_space_select()`](#crpx_tree_space_select), [`crpx_tree_space_set_rooted()`](#crpx_tree_space_set_rooted), [`crpx_tree_space_size()`](#crpx_tree_space_size), [`crpx_tree_space_total_weight()`](#crpx_tree_space_total_weight), [`crpx_tree_space_weight()`](#crpx_tree_space_weight), [`crpx_tree_space_write_file()`](#crpx_tree_space_write_file).
### crpx_tree_space_add
```c
crpx_status crpx_tree_space_add (crpx_tree_space *space, const crpx_tree *tree, uint64_t weight);
```
### crpx_tree_space_add_newick
Appending a list is transactional: errors preserve the original collection. Empty input/trailing whitespace/comments are allowed; each tree requires a semicolon.

```c
crpx_status crpx_tree_space_add_newick (crpx_tree_space *space, const char *text, size_t *error_offset);
```
### crpx_tree_space_add_trees
Auto-detect Newick or NEXUS (#NEXUS, TREES blocks, TREE/UTREE and TRANSLATE). NEXUS tree names are not retained. Explicit [R]/[&R]/[U]/[&U] declarations are preserved; unannotated trees default to rooted, including polytomies. UTREE declares unrooted interpretation.

```c
crpx_status crpx_tree_space_add_trees (crpx_tree_space *space, const char *text, size_t *error_offset);
```
### crpx_tree_space_add_trees_with_rooting
As add_trees, with a caller-declared input context (tree.h). Contradictory annotations/UTREE declarations return INVALID_ARGUMENT; failures preserve the collection. Empty input leaves its interpretation unchanged.

```c
crpx_status crpx_tree_space_add_trees_with_rooting (crpx_tree_space *space, const char *text,
                                                    crpx_tree_read_rooting rooting, size_t *error_offset);
```
### crpx_tree_space_clone
```c
crpx_status crpx_tree_space_clone (const crpx_tree_space *space, crpx_tree_space **result);
```
### crpx_tree_space_compact
Merge topologically identical entries, retaining the first tree's labels/lengths and summing weights. Requires unique, matching leaf-label sets. Rooted/unrooted comparison uses exact RF distance. Transactional and O(entries^2) RF comparisons; use for modest collections, not an index for huge samples.

```c
crpx_status crpx_tree_space_compact (crpx_tree_space *space, bool rooted);
```
### crpx_tree_space_free
```c
void crpx_tree_space_free (crpx_tree_space *space);
```
### crpx_tree_space_frequency
```c
crpx_status crpx_tree_space_frequency (const crpx_tree_space *space, size_t index, double *frequency);
```
### crpx_tree_space_get
```c
const crpx_tree *crpx_tree_space_get (const crpx_tree_space *space, size_t index);
```
### crpx_tree_space_is_rooted
Defaults to rooted. The first entry establishes an empty, undeclared collection's interpretation; subsequent entries must agree. Explicitly setting the flag applies it to all owned trees, invalidating their prepared analyses.

```c
bool crpx_tree_space_is_rooted (const crpx_tree_space *space);
```
### crpx_tree_space_merge
Transactionally append independent copies, multiplying integer weights. Self-merge is supported.

```c
crpx_status crpx_tree_space_merge (crpx_tree_space *space, const crpx_tree_space *from, uint64_t multiplier);
```
### crpx_tree_space_new
Collections own independent tree copies. Concurrent readers may share a const collection; mutation requires caller synchronisation. Returned views live until collection mutation/free.

```c
crpx_status crpx_tree_space_new (crpx_tree_space **result);
```
### crpx_tree_space_read_file
File reading detects Newick/NEXUS and compression through crpx_file_open(AUTO), streaming one tree at a time. A failed read destroys the partial result. Offsets count decompressed bytes from the start.

```c
crpx_status crpx_tree_space_read_file (const char *path, crpx_tree_space **result, size_t *error_offset);
```
### crpx_tree_space_read_file_with_rooting
As read_file, using a caller-declared input context. An empty file retains that context (rooted for FROM_INPUT).

```c
crpx_status crpx_tree_space_read_file_with_rooting (const char *path, crpx_tree_read_rooting rooting,
                                                    crpx_tree_space **result, size_t *error_offset);
```
### crpx_tree_space_select
Select original entry indices burnin, burnin+thin, ... before compaction. thin must be positive. Entry weights are retained; selection counts entries rather than expanding weighted repetitions.

```c
crpx_status crpx_tree_space_select (const crpx_tree_space *space, size_t burnin, size_t thin, crpx_tree_space **result);
```
### crpx_tree_space_set_rooted
```c
crpx_status crpx_tree_space_set_rooted (crpx_tree_space *space, bool rooted);
```
### crpx_tree_space_size
```c
size_t crpx_tree_space_size (const crpx_tree_space *space);
```
### crpx_tree_space_total_weight
```c
uint64_t crpx_tree_space_total_weight (const crpx_tree_space *space);
```
### crpx_tree_space_weight
```c
crpx_status crpx_tree_space_weight (const crpx_tree_space *space, size_t index, uint64_t *weight);
```
### crpx_tree_space_write_file
Writes one representative per entry; weights are available separately and are not encoded in Newick. Compression follows the filename suffix, subject to available optional compression libraries.

```c
crpx_status crpx_tree_space_write_file (const crpx_tree_space *space, const char *path);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CRPX_NEWICK_SPACE_H
#define CRPX_NEWICK_SPACE_H
#include "tree.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_tree_space crpx_tree_space;
/* Collections own independent tree copies. Concurrent readers may share a const collection; mutation requires caller synchronisation.
   Returned views live until collection mutation/free. */
crpx_status crpx_tree_space_new (crpx_tree_space **result);
void crpx_tree_space_free (crpx_tree_space *space);
crpx_status crpx_tree_space_clone (const crpx_tree_space *space, crpx_tree_space **result);
size_t crpx_tree_space_size (const crpx_tree_space *space);
/* Defaults to rooted. The first entry establishes an empty, undeclared collection's interpretation; subsequent entries must agree.
   Explicitly setting the flag applies it to all owned trees, invalidating their prepared analyses. */
bool crpx_tree_space_is_rooted (const crpx_tree_space *space);
crpx_status crpx_tree_space_set_rooted (crpx_tree_space *space, bool rooted);
uint64_t crpx_tree_space_total_weight (const crpx_tree_space *space);
const crpx_tree *crpx_tree_space_get (const crpx_tree_space *space, size_t index);
crpx_status crpx_tree_space_weight (const crpx_tree_space *space, size_t index, uint64_t *weight);
crpx_status crpx_tree_space_add (crpx_tree_space *space, const crpx_tree *tree, uint64_t weight);
/* Appending a list is transactional: errors preserve the original collection. Empty input/trailing whitespace/comments are allowed; each
   tree requires a semicolon. */
crpx_status crpx_tree_space_add_newick (crpx_tree_space *space, const char *text, size_t *error_offset);
/* Auto-detect Newick or NEXUS (#NEXUS, TREES blocks, TREE/UTREE and TRANSLATE). NEXUS tree names are not retained. Explicit
   [R]/[&R]/[U]/[&U] declarations are preserved; unannotated trees default to rooted, including polytomies. UTREE declares unrooted
   interpretation. */
crpx_status crpx_tree_space_add_trees (crpx_tree_space *space, const char *text, size_t *error_offset);
/* As add_trees, with a caller-declared input context (tree.h). Contradictory annotations/UTREE declarations return INVALID_ARGUMENT;
   failures preserve the collection. Empty input leaves its interpretation unchanged. */
crpx_status crpx_tree_space_add_trees_with_rooting (crpx_tree_space *space, const char *text,
                                                    crpx_tree_read_rooting rooting, size_t *error_offset);
/* File reading detects Newick/NEXUS and compression through crpx_file_open(AUTO), streaming one tree at a time. A failed read destroys the
   partial result. Offsets count decompressed bytes from the start. */
crpx_status crpx_tree_space_read_file (const char *path, crpx_tree_space **result, size_t *error_offset);
/* As read_file, using a caller-declared input context. An empty file retains that context (rooted for FROM_INPUT). */
crpx_status crpx_tree_space_read_file_with_rooting (const char *path, crpx_tree_read_rooting rooting,
                                                    crpx_tree_space **result, size_t *error_offset);
/* Writes one representative per entry; weights are available separately and are not encoded in Newick. Compression follows the filename
   suffix, subject to available optional compression libraries. */
crpx_status crpx_tree_space_write_file (const crpx_tree_space *space, const char *path);
/* Merge topologically identical entries, retaining the first tree's labels/lengths and summing weights. Requires unique, matching
   leaf-label sets. Rooted/unrooted comparison uses exact RF distance. Transactional and O(entries^2) RF comparisons; use for modest
   collections, not an index for huge samples. */
crpx_status crpx_tree_space_compact (crpx_tree_space *space, bool rooted);
/* Select original entry indices burnin, burnin+thin, ... before compaction. thin must be positive. Entry weights are retained; selection
   counts entries rather than expanding weighted repetitions. */
crpx_status crpx_tree_space_select (const crpx_tree_space *space, size_t burnin, size_t thin, crpx_tree_space **result);
/* Transactionally append independent copies, multiplying integer weights. Self-merge is supported. */
crpx_status crpx_tree_space_merge (crpx_tree_space *space, const crpx_tree_space *from, uint64_t multiplier);
crpx_status crpx_tree_space_frequency (const crpx_tree_space *space, size_t index, double *frequency);

#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
