# Logical rootedness in model APIs
Every tree has a storage root, but directed biological operations require `crpx_tree_is_rooted(tree)` to be true. Ordinary constructors default to unrooted. Explicit ages and biological prior generators establish rootedness; generic topology constructors preserve or default the flag as documented. Failures use recoverable statuses and the diagnostic callback, never process termination.

## Directed models
| Source | Root contract and reason |
| --- | --- |
| `reconciliation.c` | Fixed-root LCA duplication, loss and lineage counts require rooted gene and species trees. |
| `reconciliation_roots.c` | The species ancestry snapshot must be rooted. The gene may be unrooted: the existing two-pass directed-edge messages evaluate every gene root without repeated tree construction. Rooted gene input emits a warning and remains unchanged. |
| `dtl.c`, `inference.c` | Directed species preparation and gene DTL evaluation require rooted input. The finite-history model has no declared prior over root placements, so an unrooted event likelihood is not silently fabricated. The inference wrapper inherits these guards. |
| `clock.c`, `molecular_clock.c` | Ages, parent–child durations and autocorrelated rates require biological direction. Rootless inputs fail before output writes. |
| `tree_prior.c` | Rooted PDA, Yule, birth–death and coalescent samples are explicitly marked rooted. Their densities reject unrooted input. |
| `paralog_quartets.c` | Tagged gene-copy preparation needs biological rootedness because duplication/speciation and triple LCAs are directional. Candidate species quartets are unrooted. |

The all-root reconciliation method remains the inexpensive unrooted extension of fixed-root reconciliation: each directed edge message is prepared once, then candidate root scores combine the two opposing messages. This extends the duplication/loss/extra-lineage computations without an independent complete traversal for every candidate root. General species-tree root optimisation and continuous-time DTL root marginalisation remain separate scientific problems.

## Topology construction and search
`sampling.c` leaves parent-array and undated binary-history imports unrooted. A binary history supplied with node ages has explicit ancestral time and is marked rooted. Constraint resolution preserves the input interpretation. An incoming-edge tip insertion preserves it too; inserting *above* a root requires a biological root.

A degree-$d$ unrooted root polytomy has $(2d-5)!!$ distinct binary resolutions. Local rooted resolution generates each of these with the same $2d-3$ artificial-root multiplicity. The matching density therefore uses the unrooted count at the storage root and ordinary rooted local counts elsewhere. Compatibility is checked through unrooted splits. Rooted constraints use clade compatibility and $(2d-3)!!$ at every polytomy.

`tree_search.c` dispatches default NNI search from logical rootedness. The explicit unrooted entry point also supports degree-three storage roots by adding one computational degree-two root in its copy. It warns when deliberately ignoring an existing biological root and returns an unrooted result. This is local objective optimisation, without a claim of a global optimum.

`topology_randomise.c` retains the historical rooted random laws for explicitly rooted trees. Unrooted convenience moves use the existing transactional directed-edge NNI/SPR kernels. Those kernels accept arbitrary binary storage roots and reject a proposal kind inconsistent with the logical flag. They currently require topology-only input: a general unrooted SPR branch-length transport policy is not silently invented. This restriction returns `CRPX_ERROR_UNSUPPORTED` with a diagnostic and leaves the tree unchanged. The explicit local `crpx_tree_nni` exchange is a combinatorial node operation that preserves interpretation; it does not claim to enumerate the complete unrooted neighbourhood.

## Root-independent preparation
`tip_correspondence.c` and `taxon_map.c` identify tips and labels without ancestral interpretation. `gene_species_distances.c` delegates rooted comparison checks to the shared comparison preparation; its ordinary split distances are unrooted. Tanglegram preparation requires explicitly rooted inputs because its permitted embeddings preserve the supplied rooted subtrees. Internal LCA traversals used solely to calculate root-independent paths remain legitimate on unrooted storage trees.

`amalgamation.c` is audited with the tree-distribution sampling interfaces: its original CCP model is rooted, while unrooted distributions orient temporary copies computationally and return unrooted samples.

## References and migration
Duplication/loss reconciliation follows the fixed-tree mapping conventions documented in `reconciliation.h`; alternative roots use `reconciliation_roots.h`. Binary tree counting and NNI/SPR terminology follow Semple and Steel (2003), *Phylogenetics*, Oxford University Press. Biological tree-prior conditioning follows Gernhard (2008), doi:10.1016/j.jtbi.2008.04.005, and Kingman (1982), doi:10.1016/0304-4149(82)90011-4.

Downstream programs that previously interpreted a Newick storage root as biological must now call `crpx_tree_set_rooted(tree, true)` after establishing that interpretation, or read an explicit rooted annotation. Programs using default random topology moves receive unrooted kernels unless they set the flag. Existing rooted model tests establish their intended roots explicitly; additional rejection tests verify that unmarked inputs cannot silently reach directed calculations.
