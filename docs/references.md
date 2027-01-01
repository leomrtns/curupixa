# Source references and attribution

Use the subject links to find assumptions and examples in the manual. The bibliography below identifies publications behind the methods and earlier sources considered during development. A citation can refer to an algorithm even when Curupixá implements it independently.

Curupixá distributes its own code under MIT. For the terms covering incorporated third-party code, see the [licence notices](https://github.com/leomrtns/curupixa/tree/main/LICENSES) and the [history of the licence review](history.md).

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

These projects influenced earlier versions of the code. See [current notices and versions](generators.md#original-sources-and-licence-notices) for the code distributed today.

- [TestingRNG](https://github.com/lemire/testingRNG) (Apache-2.0). Implementations for comparing generators.
- [Jenkins](http://burtleburtle.net/bob/rand/smallprng.html) (public domain). Small-state generator design.
- [Blackman and Vigna](https://prng.di.unimi.it) (public domain). Generator family and [xoroshiro128++](http://prng.di.unimi.it/xoroshiro128plusplus.c) reference implementation.
- [Portable-lib](https://github.com/opencoff/portable-lib) (GPL-2.0) and [Mailund](https://github.com/mailund/hash/) (GPL-3.0). Historical byte-hash implementations.
- [SipHash](https://github.com/veorq/SipHash), [retter](https://github.com/maciejczyzewski/retter) and [Murmur3](https://github.com/PeterScott/murmur3). Historical sources for keyed and unkeyed byte hashes. The distributed SipHash adaptation uses CC0. The MurmurHash3 implementation derives from Austin Appleby’s public-domain source.
- [Bit Twiddling Hacks](https://graphics.stanford.edu/~seander/bithacks.html) (individual snippets in the public domain) and [geohash-int](https://github.com/yinqiwen/geohash-int/blob/master/geohash.c) (BSD-3-Clause). Bit manipulation and interleaving.
- [qlibc](https://github.com/wolkykim/qlibc/blob/master/src/utilities/qhash.c) (BSD-like). Hash routines.
- [Hash-prospector](https://github.com/skeeto/hash-prospector) (Unlicense). Integer permutations and inverses.
- [GSL](https://www.gnu.org/software/gsl/) and [qrng](https://github.com/cran/qrng/) (GPL-3.0). Historical numerical and quasi-random references.

## Algorithm and historical references

Historical sources include [biomcmc-lib](https://github.com/quadram-institute-bioscience/biomcmc-lib). The [migration inventory](developer.md#migration-coverage) distinguishes current implementations from earlier approaches. Source files and `LICENSES/` retain the notices for incorporated code.

### Hash functions

- [Harvey Mudd College](http://www.cs.hmc.edu/~geoff/classes/hmc.cs070.200101/homework10/hashfuncs.html) and [York University](http://www.cse.yorku.ca/~oz/hash.html). Examples of string and integer hashes.
- [Jenkins](http://burtleburtle.net/bob/hash/integer.html) and [Wang](http://www.concentric.net/~Ttwang/tech/inthash.htm) ([archived text](https://gist.github.com/badboy/6267743)). Integer mixing.
- [Lemire](https://lemire.me/blog/2018/08/15/fast-strongly-universal-64-bit-hashing-everywhere/). Strongly universal 64-bit hashing.
- [SMHasher](https://github.com/Cyan4973/smhasher). Empirical checks of distribution and collisions.
- [Linclust / MMseqs2](https://github.com/soedinglab/MMseqs2). Rolling hashes over a reduced amino-acid alphabet. For the current interfaces see [byte hashes](containers.md) and [canonical DNA windows](sequences.md).

### Hash table

- [Rec-I-DCM3](https://web.njit.edu/~usman/RecIDCM3.html), released under the GPL (Copyright (C) 2004 The University of Texas at Austin), provided the historical biomcmc-lib hash table. Curupixá uses independently owned byte keys and open addressing.

### Command-line parsing

- Biomcmc-lib used [argtable3](https://www.argtable.org/) to parse command-line arguments. Applications using it with Curupixá link it separately.

### Clustering

- Ankerst, Breunig, Kriegel and Sander (1999), [OPTICS](https://doi.org/10.1145/304182.304187), describe ordering observations to reveal clusters at different densities. The historical implementation reference was [GOPTICS](https://github.com/guineri/GOPTICS).

### Selection and quantiles

- [Devillard (1998)](http://ndevilla.free.fr/median). Public-domain selection routines.
- *Numerical Recipes in C*, section 8.5 (ISBN 0-521-43108-5). Quickselect.
- Wirth (1976), *Algorithms + Data Structures = Programs*, Prentice-Hall. Selection by partitioning.

### Line reading

- [CvsGui](http://www.wincvs.org/) was credited for the legacy line reader. The [buffered stream interface](files.md) distinguishes the end of input, an input error and allocation failure.

### Hungarian method

- [Cyrill Stachniss](http://www.informatik.uni-freiburg.de/~stachnis/misc.html) provided the historical implementation of the Hungarian method for minimum-cost assignment. The [rectangular assignment interface](graphs.md) finds shortest augmenting paths.

The original libhungarian distribution carried this permission statement.

```
 libhungarian by Cyrill Stachniss, 2004  Solving the Minimum Assignment Problem using the
 Hungarian Method.         ** This file may be freely copied and distributed! **
 Parts of the used code was originally provided by the "Stanford GraphGase", but I made changes to this code.
 As asked by  the copyright node of the "Stanford GraphGase", I hereby proclaim that this file are *NOT* part of the
 "Stanford GraphGase" distribution!
```

### Probability distributions

- The [R project for Statistical Computing](https://www.r-project.org/), version 2.9.1 under the GPL, supplied earlier probability functions. See the [numerical sources](probability.md#probability-kernels-and-provenance) for the replacements.
- The [GNU Scientific Library](https://www.gnu.org/software/gsl/), version 1.14, supplied an earlier discrete sampler. Curupixá builds a Walker alias table for repeated draws and takes a random stream supplied by the caller.

### Random number generation

- [GSL 1.14](https://www.gnu.org/software/gsl/) provided a historical collection of random number generators.
- [SPRNG](http://www.sprng.org/) motivated the use of parallel streams. Two arbitrary seeds in Curupixá can still produce overlapping sequences.
- [Generators and hashes](generators.md#generators-and-hashes) lists the available implementations and their source permissions.

### Historical generator references

- [Random tree method](http://www.mcs.anl.gov/~itf/dbpp/text/node119.html) for parallel generation.
- [GameRand](http://ianbullard.squarespace.com/journal/2009/4/28/why-you-should-never-use-rand.html) discusses limitations of `rand()`.
- [Springer archival link](http://www.springerlink.com/content/ek34q1jwla5b6438) retained from the original bibliography. The original entry gives no title.
- [L’Ecuyer](http://www.iro.umontreal.ca/~lecuyer/myftp/papers/tausme2.ps) lists parameters for Tausworthe generators.
- [Richard Brent](http://wwwmaths.anu.edu.au/~brent/random.html) describes generalisations of Marsaglia’s xorshift.
- Blackman and Vigna provide reference code for [xoroshiro128++](http://prng.di.unimi.it/xoroshiro128plusplus.c) and [xoroshiro128+](http://xoroshiro.di.unimi.it/xoroshiro128plus.c).
- [FastFilter](https://github.com/FastFilter/xor_singleheader/blob/master/include/xorfilter.h) illustrates SplitMix.
- [Matsumoto and Nishimura](http://www.math.sci.hiroshima-u.ac.jp/~m-mat/MT/emt.html) describe the Mersenne Twister, including MT19937.

See [original sources and licence notices](generators.md#original-sources-and-licence-notices) for the terms of each incorporated generator.

### Split distances and all-root reconciliation

- Leonardo de Oliveira Martins's `topology_splitset.c` and `topology_mrca.c` from [guenomu](https://bitbucket.org/leomrtns/guenomu) and the newer [genefam-dist](https://github.com/leomrtns/genefam-dist), originally released under GPL-2.0-or-later and relicensed here under MIT with the author’s confirmed rights. Curupixá keeps temporary arrays in separate analysis objects. It uses an ancestor index in place of a quadratic table of most recent common ancestors and computes split disagreements when needed. The [distance guide](paralogs.md#distances-between-a-gene-tree-and-a-species-tree) records conventions, corrections and heuristic differences.

### DL/ILS reconciliation

Leonardo de Oliveira Martins implemented the reconciliation algorithms. See the [guide to duplication, loss and incomplete lineage sorting](reconciliation.md#dlils-reconciliation) for the counting convention and independent root minima.

- [SIAM Journal on Computing (2000)](https://doi.org/10.1137/S0097539798343362) and [IEEE/ACM TCBB (2010)](https://doi.org/10.1109/TCBB.2010.14). Duplication and loss counting.
- [PLoS Computational Biology (2009)](https://doi.org/10.1371/journal.pcbi.1000501) and [Molecular Phylogenetics and Evolution (1997)](https://doi.org/10.1006/mpev.1997.0434). Deep coalescences and ancestral polymorphism.
- [Zmasek and Eddy (2001)](https://doi.org/10.1093/bioinformatics/17.9.821). Classifying duplications and speciations using the least common ancestor.

### Substring indexing

The [substring index](files.md#substring-and-edit-distance) uses a suffix array and longest-common-prefix table. Earlier investigations reviewed the following suffix-tree repositories.

- [JGAntunes/longest-substrings](https://github.com/JGAntunes/longest-substrings)
- [ScottBogen/mcc](https://github.com/ScottBogen/mcc)
- [shysaur/shysaur-suffixtrees](https://github.com/shysaur/shysaur-suffixtrees)
- [mattporritt/suffix_tree](https://github.com/mattporritt/suffix_tree)
- [Jodh/Ukkonen_Algorithm](https://github.com/Jodh/Ukkonen_Algorithm)

### SVD

- Doug Rohde’s [SVDLIBC](https://github.com/lucasmaystre/svdlibc) supplied the historical sparse singular value decomposition (SVD). The licence record covers version 1.4 under BSD terms.
- Curupixá uses a [scaled Jacobi method](numerics.md#linear-algebra) for SVD. It converts sparse input into a dense matrix, so memory requirements differ from the earlier LAS2 algorithm.

### HyperLogLog

- Ivan Vitjuk’s [libhll](https://github.com/ivitjuk/libhll) was considered under an ISC licence. The current estimator follows [Flajolet, Fusy, Gandouet and Meunier (2007)](https://algo.inria.fr/flajolet/Publications/FlFuGaMe07.pdf).

### File formats and tree construction

- [Sequence Ontology GFF3 specification](https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md) defines GFF coordinates, attributes and escaping. The parser implements the subset and validation limits described in its public header.
- [Gascuel (1997)](https://academic.oup.com/mbe/article-pdf/14/7/685/11165731/1gasc.pdf) describes BioNJ. The [distance-based construction guide](distances.md#distance-based-construction) records corrections to the legacy implementation.

### Tree summaries, rooting and minimum-cost DTL

See [tree summaries](summaries.md) for the relationship between clade support, agreement subtrees and the choice of representative trees. The [reconciliation guide](dtl.md) defines the costs of duplication, transfer and loss (DTL).

- Margush and McMorris (1981), *Consensus n-trees*. Majority-rule consensus and compatibility.
- [Baele et al. (2025), HIPSTR](https://doi.org/10.1093/bioinformatics/btaf488). Highest independent posterior subtree reconstruction. The summary guide explains the extension to unrooted splits.
- Finden and Gordon (1985), *Obtaining common pruned trees*. Maximum agreement subtrees (MAST).
- Swenson, Chen, Pattengale and Sankoff (2012), *The Kernel of Maximum Agreement Subtrees*. Tips shared by every maximum agreement subtree (KAST).
- [Cranston and Rannala (2007)](https://doi.org/10.1080/10635150701485091). Pruning taxa to increase posterior support for an agreement subtree in MAPminer.
- [Schubert and Rousseeuw (2021)](https://doi.org/10.1016/j.is.2021.101804). Exchanges in partitioning around medoids (PAM). The manual distinguishes PAM with observation weights from the general FastPAM implementation.
- Bender and Farach-Colton (2000), *The LCA Problem Revisited*. Finding the least common ancestor by a range minimum query over an Euler tour. The prepared reconciliation interface uses a sparse table or a shared ancestry index.
- Doyon, Scornavacca, Gorbunov, Szöllősi, Ranwez and Berry (2010), *An Efficient Algorithm for Gene/Species Trees Parsimonious Reconciliation with Losses, Duplications and Transfers*, WABI. Dynamic programming for DTL. See [allowed events and origins](dtl.md).
- [Mai, Sayyari and Mirarab (2017)](https://doi.org/10.1371/journal.pone.0182238). Midpoint and minimum-variance rooting.
- [Tria, Landan and Dagan (2017)](https://doi.org/10.1038/s41559-017-0193) describe minimal ancestor deviation. See the [authors' algorithm manuscript](https://www.mikrobio.uni-kiel.de/de/ag-dagan/ressourcen/mad-preprint.pdf).
- [Larget (2013)](https://doi.org/10.1093/sysbio/syt014) describes conditional clade probabilities for tree estimation.
- [Szöllősi et al. (2013)](https://doi.org/10.1093/sysbio/syt054) describe how amalgamated likelihood estimation (ALE) can combine observed clade divisions.
- [Berling et al. (2025)](https://doi.org/10.1371/journal.pcbi.1012789) distinguish variants of the conditional clade distribution (CCD). See [tree distributions](tree-distributions.md) for the implemented CCD1 estimator.

### Comparative methods and sampling additions

The [regression implementation](traits.md#continuous-traits-and-regression) uses Cholesky whitening and Householder QR. The pairing tests use exhaustive enumeration as a reference. The calculation of the binary phylogenetic signal statistic D follows the adjusted branch length convention in `caper`, an R package for comparative analyses.

- [Kendall and Colijn (2016)](https://doi.org/10.1093/molbev/msw124). Kendall–Colijn tree metric.
- [Brynildsrud et al. (2016), Scoary](https://doi.org/10.1186/s13059-016-1108-8). Contrasting binary-trait pairs.
- [Fritz and Purvis (2010)](https://doi.org/10.1111/j.1523-1739.2010.01455.x) and the [caper reference source](https://cran.r-project.org/package=caper). Binary phylogenetic signal D.
- [Breslow and Clayton (1993)](https://doi.org/10.2307/2290687). Penalised quasi-likelihood.
- [Hobolth and Stone (2009)](https://doi.org/10.1214/09-AOAS247). Histories of a continuous-time Markov chain given both endpoint states.
- [Gernhard (2008)](https://doi.org/10.1016/j.jtbi.2008.04.005). Conditioned reconstructed birth–death trees.
- [Kingman (1982)](https://doi.org/10.1016/0304-4149(82)90011-4). Kingman coalescent.
- [Mallo, de Oliveira Martins and Posada (2016)](https://doi.org/10.1093/sysbio/syv082). SimPhy simulates species, locus and gene trees. See the [finite-population APIs](priors.md#finite-population-branches) for independently reusable lineage-count and bounded-coalescent calculations.
- [Bratley and Fox (1988)](https://doi.org/10.1145/42288.214372). Sobol sequence direction numbers.

See [comparative methods](traits.md) and [tree sampling](priors.md#tree-priors) for conditioning assumptions and limits.

### Optional branch-length assignment

- Cavalli-Sforza and Edwards (1967), [10.1111/j.1558-5646.1967.tb03411.x](https://doi.org/10.1111/j.1558-5646.1967.tb03411.x). Least-squares tree estimation. See [fitting lengths to a fixed topology and averaging lengths of observed splits](rooting.md#assigning-branch-lengths).

### Stationary trait covariance

- Hansen and Martins (1996), *Translating between microevolutionary process and macroevolutionary patterns: the correlation structure of interspecific data*, Evolution 50:1404–1417. Covariance under an Ornstein–Uhlenbeck process. The [implementation guide](distances.md#stable-path-coordinates-and-repeated-comparisons) specifies positive-path evaluation, scaling and numerical limits.
