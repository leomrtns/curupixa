# Source references and attribution

Curupixá distributes its own code under MIT. See `LICENSES/` for the terms of the incorporated third-party code and [history](history.md) for earlier licence reviews.

Copyright (C) 2022–present Leonardo de Oliveira Martins.

## Methods by subject

- [Random numbers and hashing](generators.md#original-sources-and-licence-notices), [numerical distributions](probability.md#source-provenance) and [clustering](graphs.md). Implementations, algorithms and attribution.
- [Least squares](numerics.md#non-negative-least-squares), [linkage](graphs.md#binary-merges-and-linkage) and [neighbour joining](graphs.md#neighbour-joining). Constrained fitting, merge rules and distance reduction.
- [Tree distances](distances.md), [branch lengths](rooting.md#assigning-branch-lengths) and [root location](rooting.md#references). Definitions and numerical conventions.
- [Tree summaries](summaries.md), [gene reconciliation](reconciliation.md#references) and [transfer models](dtl.md). Optimisation objectives and search limits.
- [Discrete models](characters.md#likelihood-reference-audit), [comparative methods](traits.md), [priors and clocks](priors.md#references). Assumptions and units.

### Trees and character models

- [Robinson and Foulds (1981)](https://doi.org/10.1016/0025-5564(81)90043-2). Symmetric difference between sets of tree relationships.
- [Saitou and Nei (1987)](https://doi.org/10.1093/oxfordjournals.molbev.a040454). Neighbour joining.
- [Felsenstein (1981)](https://doi.org/10.1007/BF01734359). Pruning and the pulley principle for reversible likelihoods.
- [Hasegawa, Kishino and Yano (1985)](https://doi.org/10.1007/BF02101694). Transition and transversion rates in HKY.
- Tavaré (1986), *Some probabilistic and statistical problems in the analysis of DNA sequences*, Lectures on Mathematics in the Life Sciences 17, 57–86. General time-reversible nucleotide substitution models.
- Sankoff (1975), *Minimal mutation trees of sequences*, SIAM Journal on Applied Mathematics 28, 35–42. Dynamic programming for state-change costs.
- [Felsenstein (1985)](https://doi.org/10.1086/284325). Phylogenetically independent contrasts.
- [Maddison, Swofford and Maddison (1997)](https://doi.org/10.1093/sysbio/46.4.590). NEXUS data blocks.
- Semple and Steel (2003), *Phylogenetics*, Oxford University Press. Tree counts and topology rearrangements.

## Source libraries and historical influences

The following sources record the history of the algorithms. See [current notices and versions](generators.md#original-sources-and-licence-notices) for the code distributed today.

- [TestingRNG](https://github.com/lemire/testingRNG) (Apache-2.0). Implementations for comparing generators.
- [Jenkins](http://burtleburtle.net/bob/rand/smallprng.html) (CC0). Small-state generator design.
- [Blackman and Vigna](https://prng.di.unimi.it) (CC0). Generator family and [xoroshiro128++](http://prng.di.unimi.it/xoroshiro128plusplus.c) reference implementation.
- [Portable-lib](https://github.com/opencoff/portable-lib) (GPL-2.0) and [Mailund](https://github.com/mailund/hash/) (GPL-3.0). Historical byte-hash implementations.
- [SipHash](https://github.com/veorq/SipHash), [retter](https://github.com/maciejczyzewski/retter) and [Murmur3](https://github.com/PeterScott/murmur3) (CC0). Keyed and unkeyed byte hashes.
- [Bit Twiddling Hacks](https://graphics.stanford.edu/~seander/bithacks.html) (CC0) and [geohash-int](https://github.com/yinqiwen/geohash-int/blob/master/geohash.c) (BSD-3-Clause). Bit manipulation and interleaving.
- [qlibc](https://github.com/wolkykim/qlibc/blob/master/src/utilities/qhash.c) (BSD-like). Hash routines.
- [Hash-prospector](https://github.com/skeeto/hash-prospector) (historically listed as CC0). Integer permutations and inverses.
- [GSL](https://www.gnu.org/software/gsl/) and [qrng](https://github.com/cran/qrng/) (GPL-3.0). Historical numerical and quasi-random references.

## Algorithm and historical references

Historical sources include [biomcmc-lib](https://github.com/quadram-institute-bioscience/biomcmc-lib). The [migration inventory](developer.md#migration-coverage) distinguishes current implementations from source influences; incorporated-code notices remain in the source and `LICENSES/`.

### Hash functions

- [Harvey Mudd College](http://www.cs.hmc.edu/~geoff/classes/hmc.cs070.200101/homework10/hashfuncs.html) and [York University](http://www.cse.yorku.ca/~oz/hash.html). Examples of string and integer hashes.
- [Jenkins](http://burtleburtle.net/bob/hash/integer.html) and [Wang](http://www.concentric.net/~Ttwang/tech/inthash.htm) ([archived text](https://gist.github.com/badboy/6267743)). Integer mixing.
- [Lemire](https://lemire.me/blog/2018/08/15/fast-strongly-universal-64-bit-hashing-everywhere/). Strongly universal 64-bit hashing.
- [SMHasher](https://github.com/Cyan4973/smhasher). Empirical checks of distribution and collisions.
- [Linclust / MMseqs2](https://github.com/soedinglab/MMseqs2). Rolling hashes over a reduced amino-acid alphabet. Curupixa provides separate interfaces for [byte hashes and canonical DNA windows](sequences.md).

### Hash table

- Historical biomcmc-lib hash table: [Rec-I-DCM3](https://web.njit.edu/~usman/RecIDCM3.html), released under the GPL (Copyright (C) 2004 The University of Texas at Austin). Curupixa now uses independently owned byte keys and open addressing.

### Command-line parsing

- Biomcmc-lib command-line utility: [argtable3](https://www.argtable.org/) command-line parser. Curupixa leaves this third-party utility outside its phylogenetic API.

### Clustering

- [GOPTICS](https://github.com/guineri/GOPTICS). Source of the OPTICS clustering approach.

### Selection and quantiles

- [Devillard (1998)](http://ndevilla.free.fr/median). Public-domain selection routines.

- *Numerical Recipes in C*, section 8.5 (ISBN 0-521-43108-5). Quickselect.
- Wirth (1976), *Algorithms + Data Structures = Programs*, Prentice-Hall. Selection by partitioning.

### Line reading

- [CvsGui](http://www.wincvs.org/): legacy reader attribution. Current buffered streams distinguish EOF, IO and allocation failure.

### Hungarian method

- Historical Hungarian implementation source: http://www.informatik.uni-freiburg.de/~stachnis/misc.html. The current checked rectangular assignment API uses a separate shortest-augmenting-path implementation.

The original libhungarian distribution carried this permission statement.

```
 libhungarian by Cyrill Stachniss, 2004  Solving the Minimum Assignment Problem using the
 Hungarian Method.         ** This file may be freely copied and distributed! **
 Parts of the used code was originally provided by the "Stanford GraphGase", but I made changes to this code.
 As asked by  the copyright node of the "Stanford GraphGase", I hereby proclaim that this file are *NOT* part of the
 "Stanford GraphGase" distribution!
```

### Probability distributions

- Historical probability kernels: the [R project for Statistical Computing](https://www.r-project.org/), version 2.9.1, under GPL. The [current probability kernels](probability.md#probability-kernels-and-provenance) use the later replacements and recorded permissive numerical sources.
- Historical discrete sampler: the [GNU Scientific Library](https://www.gnu.org/software/gsl/), version 1.14. The current opaque sampler builds a Walker alias table and uses an explicit caller-owned stream.

### Random number generation

- [GSL 1.14](https://www.gnu.org/software/gsl/): historical RNG collection.
- [SPRNG](http://www.sprng.org/): historical motivation for parallel streams; this is not a guarantee that arbitrary Curupixa seeds give disjoint sequences.
- [Current RNG/hash sources](generators.md#generators-and-hashes): replacements and recorded grants.

### Historical generator references

* http://www.mcs.anl.gov/~itf/dbpp/text/node119.html (random tree method)
* http://ianbullard.squarespace.com/journal/2009/4/28/why-you-should-never-use-rand.html (gamerand)
* http://www.springerlink.com/content/ek34q1jwla5b6438
* http://www.iro.umontreal.ca/~lecuyer/myftp/papers/tausme2.ps (L'ecuyer list of Tausworthe parameters)
- [Richard Brent](http://wwwmaths.anu.edu.au/~brent/random.html). Generalisations of Marsaglia’s xorshift.
* http://prng.di.unimi.it/xoroshiro128plusplus.c and http://xoroshiro.di.unimi.it/xoroshiro128plus.c (xoroshiro128)
* https://github.com/FastFilter/xor_singleheader/blob/master/include/xorfilter.h (splitmix)
* http://www.math.sci.hiroshima-u.ac.jp/~m-mat/MT/emt.html (MT19937)

See [original sources and licence notices](generators.md#original-sources-and-licence-notices) for the terms of each incorporated generator.

### Split distances and all-root reconciliation

- Leonardo de Oliveira Martins's `topology_splitset.c` and `topology_mrca.c` from [guenomu](https://bitbucket.org/leomrtns/guenomu) and the newer [genefam-dist](https://github.com/leomrtns/genefam-dist), originally released under GPL-2.0-or-later and relicensed here under MIT with the author’s confirmed rights. Curupixa replaces attached scratch fields, the quadratic MRCA cache and all-pairs disagreement bitsets with separate analysis objects. The [distance guide](paralogs.md#mapped-tree-distances) records conventions, corrections and heuristic differences.

### DL/ILS reconciliation

Leonardo de Oliveira Martins implemented the reconciliation algorithms. See the [DL and ILS guide](reconciliation.md#dlils-reconciliation) for the counting convention and independent root minima.

- [SIAM Journal on Computing (2000)](https://doi.org/10.1137/S0097539798343362) and [IEEE/ACM TCBB (2010)](http://dx.doi.org/10.1109/TCBB.2010.14). Duplication and loss counting.
- [PLoS Computational Biology (2009)](http://dx.doi.org/10.1371/journal.pcbi.1000501) and [Molecular Phylogenetics and Evolution (1997)](http://dx.doi.org/10.1006/mpev.1997.0434). Deep coalescences and ancestral polymorphism.
- [Zmasek and Eddy (2001)](http://dx.doi.org/10.1093/bioinformatics/17.9.821). Classifying duplications and speciations using the least common ancestor.

### Substring indexing

The [substring index](files.md#substring-and-edit-distance) uses a suffix array and longest-common-prefix table. Earlier investigations reviewed the following suffix-tree repositories.

- `git@github.com:JGAntunes/longest-substrings.git`
- `git@github.com:ScottBogen/mcc.git`
- `git@github.com:shysaur/shysaur-suffixtrees.git`
- `git@github.com:mattporritt/suffix_tree.git`
- `git@github.com:Jodh/Ukkonen_Algorithm.git`

### SVD

- [SVDLIBC](https://github.com/lucasmaystre/svdlibc): Doug Rohde's historical sparse SVD implementation; BSD licence recorded from version 1.4.
- Current SVD: independent scaled dense Jacobi, including materialised sparse inputs; the historical LAS2 algorithm and scalability contract are not retained.

### HyperLogLog

- Historical sketch investigation: Ivan Vitjuk's [libhll](https://github.com/ivitjuk/libhll), released under an ISC licence. The current implementation follows the classic estimator in [Flajolet, Fusy, Gandouet and Meunier (2007)](https://algo.inria.fr/flajolet/Publications/FlFuGaMe07.pdf).

### File formats and tree construction

- [Sequence Ontology GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md) defines GFF coordinates, attributes and escaping. The parser implements the subset and validation limits described in its public header.
- [Gascuel (1997)](https://academic.oup.com/mbe/article-pdf/14/7/685/11165731/1gasc.pdf): BioNJ; the [distance-based construction guide](distances.md#distance-based-construction) records corrections to the local legacy implementation.

### Tree summaries, rooting and minimum-cost DTL

- Margush and McMorris (1981), *Consensus n-trees*: majority-rule consensus and compatibility.
- [Baele et al. (2025), HIPSTR](https://doi.org/10.1093/bioinformatics/btaf488): independent posterior subtree reconstruction; unrooted directional adaptation is specified in the guide.
- Finden and Gordon (1985), *Obtaining common pruned trees*: MAST.
- Swenson, Chen, Pattengale and Sankoff (2012), *The Kernel of Maximum Agreement Subtrees*: KAST and ambiguity across tied MASTs.
- [Cranston and Rannala (2007)](https://doi.org/10.1080/10635150701485091): posterior-supported agreement-subtree pruning / MAPminer.
- [Schubert and Rousseeuw (2021)](https://doi.org/10.1016/j.is.2021.101804): medoid exchange methods; the guide distinguishes PAM with observation weights from the generic FastPAM implementation.
- Bender and Farach-Colton (2000), *The LCA Problem Revisited*: Euler-tour LCA/RMQ reduction. The prepared DLI interface uses a sparse table or a caller-shared ancestry index.
- Doyon, Scornavacca, Gorbunov, Szöllősi, Ranwez and Berry (2010), *An Efficient Algorithm for Gene/Species Trees Parsimonious Reconciliation with Losses, Duplications and Transfers*, WABI: DTL dynamic programming. The implemented event space and origin convention are explicit in [dtl.h's guide](dtl.md).
- [Mai, Sayyari and Mirarab (2017)](https://doi.org/10.1371/journal.pone.0182238): midpoint/minimum-variance rooting.
- [Tria, Landan and Dagan (2017)](https://doi.org/10.1038/s41559-017-0193): minimal ancestor deviation; [authors' algorithm manuscript](https://www.mikrobio.uni-kiel.de/de/ag-dagan/ressourcen/mad-preprint.pdf).
- [Larget (2013)](https://doi.org/10.1093/sysbio/syt014) describes conditional clade probabilities for tree estimation.
- [Szöllősi et al. (2013)](https://doi.org/10.1093/sysbio/syt054) describe recombination of observed divisions in ALE.
- [Berling et al. (2025)](https://doi.org/10.1371/journal.pcbi.1012789) distinguish the CCD variants. See [tree distributions](tree-distributions.md) for the implemented CCD1 estimator.

### Comparative methods and sampling additions

The [regression implementation](traits.md#continuous-traits-and-regression) uses Cholesky whitening and Householder QR. The pairing tests use exhaustive enumeration as a reference. The calculation of D follows the adjusted branch convention in `caper`.

- Kendall–Colijn tree metric: [Kendall and Colijn (2016)](https://doi.org/10.1093/molbev/msw124).
- Contrasting binary-trait pairs: [Brynildsrud et al. (2016), Scoary](https://doi.org/10.1186/s13059-016-1108-8).
- Binary phylogenetic signal D: [Fritz and Purvis (2010)](https://doi.org/10.1111/j.1523-1739.2010.01455.x); [caper reference source](https://cran.r-project.org/package=caper).
- Penalised quasi-likelihood: [Breslow and Clayton (1993)](https://doi.org/10.2307/2290687).
- Endpoint-conditioned CTMC histories: [Hobolth and Stone (2009)](https://doi.org/10.1214/09-AOAS247).
- Conditioned reconstructed birth–death trees: [Gernhard (2008)](https://doi.org/10.1016/j.jtbi.2008.04.005).
- Kingman coalescent: [Kingman (1982)](https://doi.org/10.1016/0304-4149(82)90011-4).
- Sobol sequence direction numbers: [Bratley and Fox (1988)](https://doi.org/10.1145/42288.214372).

See [comparative methods](traits.md) and [tree sampling](priors.md#tree-priors) for conditioning assumptions and limits.

[Curupixa source repository](https://github.com/leomrtns/curupixa)

### Optional branch-length assignment

- Cavalli-Sforza and Edwards (1967), doi:[10.1111/j.1558-5646.1967.tb03411.x](https://doi.org/10.1111/j.1558-5646.1967.tb03411.x): least-squares tree estimation; fixed-topology QR fitting and conditional feature means are described in [tree_lengths.h](rooting.md#assigning-branch-lengths).

### Stationary trait covariance

- Hansen and Martins (1996), *Translating between microevolutionary process and macroevolutionary patterns: the correlation structure of interspecific data*, Evolution 50:1404–1417: OU covariance interpretation. The [implementation guide](distances.md#stable-path-coordinates-and-repeated-comparisons) specifies positive-path evaluation, scaling and numerical limits.
