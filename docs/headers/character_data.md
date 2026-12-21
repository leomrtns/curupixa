# `<curupixa/character_data.h>`
Prepare named discrete observations and repeated patterns for likelihood, parsimony and ancestral states.

Include `<curupixa/character_data.h>` and link `curupixa::phylogenetics`. [Public header](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_data.h) · [Header index](../header-reference.md) · [File dependency graphs](../dependencies.md).

Scientific and implementation guides: [ROOTEDNESS](../ROOTEDNESS.md), [tree design](../tree-design.md), [comparison and inference](../comparison-and-inference.md).
## Included public interfaces
| Header | Declaration coverage |
| --- | --- |
| [`alignment.h`](alignment.md) | Included automatically. |
| [`tree.h`](tree.md) | Included automatically. |
## Public functions
[`crpx_character_data_find_taxon()`](#crpx_character_data_find_taxon), [`crpx_character_data_free()`](#crpx_character_data_free), [`crpx_character_data_from_alignment_dna()`](#crpx_character_data_from_alignment_dna), [`crpx_character_data_from_binary()`](#crpx_character_data_from_binary), [`crpx_character_data_from_masks()`](#crpx_character_data_from_masks), [`crpx_character_data_from_states()`](#crpx_character_data_from_states), [`crpx_character_data_from_tip_likelihoods()`](#crpx_character_data_from_tip_likelihoods), [`crpx_character_data_map_tips()`](#crpx_character_data_map_tips), [`crpx_character_data_name()`](#crpx_character_data_name), [`crpx_character_data_pattern_data()`](#crpx_character_data_pattern_data), [`crpx_character_data_pattern_weights()`](#crpx_character_data_pattern_weights), [`crpx_character_data_patterns()`](#crpx_character_data_patterns), [`crpx_character_data_retain()`](#crpx_character_data_retain), [`crpx_character_data_site_patterns()`](#crpx_character_data_site_patterns), [`crpx_character_data_sites()`](#crpx_character_data_sites), [`crpx_character_data_states()`](#crpx_character_data_states), [`crpx_character_data_taxa()`](#crpx_character_data_taxa), [`crpx_character_data_total_weight()`](#crpx_character_data_total_weight).
### crpx_character_data_find_taxon
```c
crpx_status crpx_character_data_find_taxon (const crpx_character_data *data, const char *name, size_t *taxon);
```
### crpx_character_data_free
```c
void crpx_character_data_free (crpx_character_data *data);
```
### crpx_character_data_from_alignment_dna
```c
crpx_status crpx_character_data_from_alignment_dna (const crpx_alignment *alignment, bool compact,
                                                    crpx_character_data **out);
```
### crpx_character_data_from_binary
```c
crpx_status crpx_character_data_from_binary (const char *const *names, size_t taxa, size_t sites,
                                             const uint8_t *observations, const size_t *weights, bool compact,
                                             crpx_character_data **out);
```
### crpx_character_data_from_masks
```c
crpx_status crpx_character_data_from_masks (const char *const *names, size_t taxa, size_t sites, size_t states,
                                            const uint64_t *masks, const size_t *weights, bool compact,
                                            crpx_character_data **out);
```
### crpx_character_data_from_states
Immutable owned data with unique nonempty names and any positive state count. Input observations are site-major [site*taxa+taxon]. SIZE_MAX denotes unknown in from_states; binary observations accept 0,1 and UINT8_MAX (unknown). Masks require states<=64 and nonzero masks; use all valid bits for unknown. weights may be NULL (all one), including zero site weights is permitted. Exact repeated columns optionally share a pattern and sum their checked weights. No input arrays are retained. All constructor failure outputs become NULL.

```c
crpx_status crpx_character_data_from_states (const char *const *names, size_t taxa, size_t sites, size_t states,
                                             const size_t *observations, const size_t *weights, bool compact,
                                             crpx_character_data **out);
```
### crpx_character_data_from_tip_likelihoods
Tip likelihoods are nonnegative finite observation weights, NOT normalised probabilities: at least one state per tip/site must be positive. Input layout is [site][taxon][state]. Unknown observations use all ones. Parsimony treats positive entries as allowed states and ignores their magnitudes.

```c
crpx_status crpx_character_data_from_tip_likelihoods (const char *const *names, size_t taxa, size_t sites,
                                                      size_t states, const double *values, const size_t *weights,
                                                      bool compact, crpx_character_data **out);
```
### crpx_character_data_map_tips
Map data taxa to unique, exactly matching tree leaf labels. Output remains unchanged on failure. Neither tree nor output is retained by this function.

```c
crpx_status crpx_character_data_map_tips (const crpx_character_data *data, const crpx_tree *tree,
                                          crpx_node_id *taxa_to_nodes, size_t capacity);
```
### crpx_character_data_name
```c
const char *crpx_character_data_name (const crpx_character_data *data, size_t taxon);
```
### crpx_character_data_pattern_data
Borrowed read-only arrays, valid until free. Dense layout [pattern][taxon][state]. Storage is O(patterns*taxa*states), independent of tree and numerical workspaces.

```c
const double *crpx_character_data_pattern_data (const crpx_character_data *data);
```
### crpx_character_data_pattern_weights
```c
const size_t *crpx_character_data_pattern_weights (const crpx_character_data *data);
```
### crpx_character_data_patterns
```c
size_t crpx_character_data_patterns (const crpx_character_data *data);
```
### crpx_character_data_retain
Optional shared ownership of this immutable object. Each successful retain requires one free; the caller already owns a live reference when retaining. Prepared likelihood bindings use this to avoid copying observations.

```c
crpx_status crpx_character_data_retain (const crpx_character_data *data);
```
### crpx_character_data_site_patterns
```c
const size_t *crpx_character_data_site_patterns (const crpx_character_data *data);
```
### crpx_character_data_sites
```c
size_t crpx_character_data_sites (const crpx_character_data *data);
```
### crpx_character_data_states
```c
size_t crpx_character_data_states (const crpx_character_data *data);
```
### crpx_character_data_taxa
```c
size_t crpx_character_data_taxa (const crpx_character_data *data);
```
### crpx_character_data_total_weight
```c
size_t crpx_character_data_total_weight (const crpx_character_data *data);
```
## Declarations and contracts
The following declarations and comments are generated from the public header. They retain ownership, failure, conditioning and complexity contracts beside the functions to which they apply. Supporting references appear in these comments and in the linked guides.

```c
#ifndef CURUPIXA_CHARACTER_DATA_H
#define CURUPIXA_CHARACTER_DATA_H
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include "alignment.h"
#include "tree.h"
#ifdef __cplusplus
extern "C" {
#endif

typedef struct crpx_character_data crpx_character_data;
/* Immutable owned data with unique nonempty names and any positive state count. Input observations are site-major [site*taxa+taxon].
   SIZE_MAX denotes unknown in from_states; binary observations accept 0,1 and UINT8_MAX (unknown). Masks require states<=64 and nonzero
   masks; use all valid bits for unknown. weights may be NULL (all one), including zero site weights is permitted. Exact repeated columns
   optionally share a pattern and sum their checked weights. No input arrays are retained. All constructor failure outputs become NULL. */
crpx_status crpx_character_data_from_states (const char *const *names, size_t taxa, size_t sites, size_t states,
                                             const size_t *observations, const size_t *weights, bool compact,
                                             crpx_character_data **out);
crpx_status crpx_character_data_from_masks (const char *const *names, size_t taxa, size_t sites, size_t states,
                                            const uint64_t *masks, const size_t *weights, bool compact,
                                            crpx_character_data **out);
crpx_status crpx_character_data_from_binary (const char *const *names, size_t taxa, size_t sites,
                                             const uint8_t *observations, const size_t *weights, bool compact,
                                             crpx_character_data **out);
/* Tip likelihoods are nonnegative finite observation weights, NOT normalised probabilities: at least one state per tip/site must be
   positive. Input layout is [site][taxon][state]. Unknown observations use all ones. Parsimony treats positive entries as allowed states
   and ignores their magnitudes. */
crpx_status crpx_character_data_from_tip_likelihoods (const char *const *names, size_t taxa, size_t sites,
                                                      size_t states, const double *values, const size_t *weights,
                                                      bool compact, crpx_character_data **out);
crpx_status crpx_character_data_from_alignment_dna (const crpx_alignment *alignment, bool compact,
                                                    crpx_character_data **out);
void crpx_character_data_free (crpx_character_data *data);
/* Optional shared ownership of this immutable object. Each successful retain requires one free; the caller already owns a live reference
   when retaining. Prepared likelihood bindings use this to avoid copying observations. */
crpx_status crpx_character_data_retain (const crpx_character_data *data);
size_t crpx_character_data_taxa (const crpx_character_data *data);
size_t crpx_character_data_sites (const crpx_character_data *data);
size_t crpx_character_data_states (const crpx_character_data *data);
size_t crpx_character_data_patterns (const crpx_character_data *data);
size_t crpx_character_data_total_weight (const crpx_character_data *data);
const char *crpx_character_data_name (const crpx_character_data *data, size_t taxon);
crpx_status crpx_character_data_find_taxon (const crpx_character_data *data, const char *name, size_t *taxon);
/* Borrowed read-only arrays, valid until free. Dense layout [pattern][taxon][state]. Storage is O(patterns*taxa*states), independent of
   tree and numerical workspaces. */
const double *crpx_character_data_pattern_data (const crpx_character_data *data);
const size_t *crpx_character_data_pattern_weights (const crpx_character_data *data);
const size_t *crpx_character_data_site_patterns (const crpx_character_data *data);
/* Map data taxa to unique, exactly matching tree leaf labels. Output remains unchanged on failure. Neither tree nor output is retained by
   this function. */
crpx_status crpx_character_data_map_tips (const crpx_character_data *data, const crpx_tree *tree,
                                          crpx_node_id *taxa_to_nodes, size_t capacity);
#ifdef __cplusplus
}
#endif
#endif
```

This page is generated by `python3 tools/dependency_graph.py`. Edit the public header or its associated scientific guide, then regenerate; do not edit this generated declaration copy.
