# Historical validation and licence records

These are records of earlier releases. For the current distribution see [licence terms and notices](#mit-transition-and-incorporated-code). The [first audit](#mit-relicensing-feasibility-audit) and [intermediate review](#provenance-review-after-the-numerical-and-rng-replacements) explain how the project reached those terms.

The [test results](#local-validation) apply to the builds named in each section. In particular, the [default for trees without a rooting declaration changed in 0.3.1](#rooted-input-default-031). See [reading trees](trees.md) for the current rules.

## MIT relicensing feasibility audit

The 7 November 2026 review covered commit `a1adfc4`. Leonardo de Oliveira Martins confirmed control of the rights to his contributions, including employer-owned work and code he imported from biomcmc-lib, guenomu, genefam-dist and branchtraits. Third-party code in those projects required separate review.

At that revision, several third-party implementations required replacement, permission or verification of their original terms before an MIT release. The findings below predate the [numerical replacements](probability.md#probability-kernels-and-provenance), [generator and hash revisions](generators.md#generators-and-hashes) and [subsequent provenance review](#provenance-review-after-the-numerical-and-rng-replacements).

The [findings CSV](https://github.com/leomrtns/curupixa/blob/main/docs/261107.licence-provenance-findings.csv) lists 41 locations in that revision. Each entry gives a line number and nearby symbol. The review preserved the [historical references](references.md) and licence notices. Commit authorship alone cannot establish ownership of incorporated code.

### What changing a licence requires

A copyright holder may offer the same work under a different licence. The GPL permissions already granted to earlier users still apply. For a third-party GPL adaptation, releasing under MIT requires permission from the relevant holders or a replacement written independently or obtained under compatible terms. Renaming variables, translating C into C++ or changing an interface alone cannot establish independent authorship. See the [GNU licensing FAQ](https://www.gnu.org/licenses/gpl-faq.en.html) and [GPLv3 section 5](https://www.gnu.org/licenses/gpl-3.0.html#section5).

[US Copyright Office Circular 61](https://www.copyright.gov/circs/circ61.pdf) distinguishes program expression from functional algorithms. Assessing a particular port requires tracing its source, specification and implementation history under the applicable law.

The [MIT licence](https://opensource.org/license/mit) requires retention of copyright and permission notices. Components distributed under compatible BSD, Apache or CC0 terms retain their own conditions.

### Sources flagged in November 2026

| Area | Evidence at the first audit | Proposed action | Expected effort |
| --- | --- | --- | --- |
| `lib/prob_distribution.c` | Lines 1–4 attributed code to R Core Team and R 2.9.1 Rmath. The roughly 1,282 lines included normal, gamma and Poisson distribution functions, quantiles, auxiliary series, approximations and later additions. | Obtain permission or replace the affected routines and review their coefficients and comments. For tails and quantiles beyond the standard C functions, document an independent implementation or verify the licence of a suitable source. | Largest task because of the required numerical validation. |
| `lib/index_arrangement.[ch]` | About 307 lines with an attribution to the GNU Scientific Library (GSL) and Brian Gough. | Reimplement permutations, combinations, iteration, ranks and auxiliary functions from specifications. Preserve the interface and tested boundary conventions where appropriate. | Small to moderate. |
| `lib/quasi_random.[ch]` | About 160 lines citing GSL, O. Teytaud and the R package qrng. | Implement Halton sequences, radical inverses and Korobov operations from mathematical definitions or a verified permissive source. | Small to moderate, including documenting changes to scrambling and sequences. |
| `lib/quasi_random_constants.h` | The prime list included instructions for regenerating it. A disabled `#if 0` block cited GSL and Trolltech. | Record the derivation of the primes and remove redundant historical source from the release. | Small. |
| `lib/global/hash_functions_generators.c` | About 827 lines with mixed origins, including portable-lib and mailund/hash citations and algorithms from permissive sources. | Check the original version and terms for each function and macro. Replace portions of uncertain origin. | Moderate overall, with some very small functions. |
| `lib/global/random_number_generators.c` | About 414 lines of mixed origin, including portable-lib and testingRNG citations. | Verify the grants covering each generator variant. Replace changes introduced by intermediate sources or remove unused variants. | Moderate, including checks on seeding and reproducibility. |
| `lib/global/random_number.c` | The integer reduction function cited portable-lib fasthash. | Check the function and the older sampling routines separately from the new generator interface. | Small to moderate. |
| `lib/global/maths_and_bits.c` | `crpx_ordered_combination_n_k` cited Stack Overflow. Other functions cited bit manipulation and geohash sources. | Check for any code taken from the answer, replacing it independently or complying with its terms. Verify the grants for bit manipulation and geohash functions. | Small, requiring checks beyond the GPL sources. |

The local citations to GSL, qrng and R prompted checks of the implementation history behind each formula.

### Hash and generator sources

The terms covering an original hash implementation may differ from the terms covering modifications in an intermediary project. The following table records the sources considered for each replacement.

| Current family or source | Evidence and next action |
| --- | --- |
| Mailund helpers | `crpx_hash_jenkins_mailund_seed32`, `crpx_hash_mailund_seed32`, `crpx_hash_rotating_seed32` explicitly cite mailund/hash. Its [repository identifies GPL-3.0](https://github.com/mailund/hash). Seek original-author permission, independently implement the specification, or replace/remove the helpers. Jenkins' algorithm name alone does not clear the Mailund adaptation. |
| portable-lib helpers | FNV, fasthash/fastmix, Hsieh, MetroHash variants and several RNGs cite [portable-lib](https://github.com/opencoff/portable-lib), identified as GPL-2.0 at repository level. Individual files may have different grants. The cited revisions were unavailable at the first audit. |
| SipHash | Its [original project](https://github.com/veorq/SipHash) explicitly offers CC0, MIT and Apache-with-LLVM-exception options. Curupixa retains original-author attribution. Compare the exact incorporated variant and preserve the chosen licence notice. |
| xoroshiro/xoshiro | [The original xoroshiro128+ source](https://prng.di.unimi.it/xoroshiro128plus.c) grants public-domain dedication with a permissive fallback. Re-source the required historical variant and remove any separately licensed intermediary additions. Check every other generator separately. |
| MurmurHash/FNV and simple mixers | Curupixa comments identify public-domain/CC0 origins for several of these. Verify the exact original files, constants, helper macros and any added code before retaining them under a permissive release. |
| MetroHash | The [current original project's licence](https://github.com/jandrewrogers/MetroHash/blob/master/LICENSE) is Apache-2.0. Compare the variants and retain the Apache notices for any incorporated code. |
| Fast-hash | The [original project](https://github.com/ztanml/fast-hash) exists separately from portable-lib. Inspect and preserve its exact source-file licence before reuse. |
| PCG/testingRNG/other collections | [PCG's minimal C download](https://www.pcg-random.org/download.html) labels its example Apache-2.0. Do not infer an entire collection's copied-file rights from its root licence or from another implementation of the same algorithm. |

For exact replacements, test byte outputs, endian handling, seeds/state layout and random sequences. If a different algorithm is chosen, rename/version its interface and document changed reproducibility. Hash speed and statistical quality need separate validation from copyright provenance.

### Phylogenetic algorithms and earlier replacements

The author’s confirmation covered his contributions to tree operations, lowest common ancestor (LCA) queries, reconciliation, approximate subtree prune and regraft distance (dSPR), likelihood, ancestral state reconstruction (ASR), comparative methods and data models. Their mathematical references identify the scientific sources.

The review traced the hash table, suffix array, dense singular value decomposition (SVD), simplex and assignment code separately. For example, the hash table used open addressing and the simplex source documented the replacement of an incomplete GSL draft. Citations to Rec-I-DCM3, GOPTICS, SVDLIBC or the Hungarian library identified earlier sources to check against the implementation history.

### Distribution beyond the runtime library

The November review also covered files distributed with the library.

- Each of the four `m4/ax_*.m4` macros had its own permissive copying notice. The review called for retaining these notices and checking the exceptions for generated Autotools helpers in release archives.
- The distribution included `lib/global/__unused.c` and disabled source blocks. Unresolved copies could be removed from later archives while retaining Git history and the original notices.
- The reviewers distinguished the use of external testing tools such as libcheck and Dieharder from the distribution of copied code in `tests/check_*` and `tests/dieharder*`. The latter required a separate review.
- The optional zlib, bzip2 and liblzma libraries retained their respective licensing terms when redistributed.
- The README documented the origin of the logo. Images and documentation by other authors remained subject to their own terms.

### Proposed sequence at the time of the audit

1. Record the ownership confirmation, preserve the GPL release and identify the upstream source revision and grant for each retained third-party contribution.
2. Obtain permissively licensed originals for hashes and random number generators (RNGs). Replace helpers of uncertain origin, remove redundant copies and retain the historical bibliography alongside the new third-party notices.
3. Implement the combinatorial and quasi-random routines from mathematical descriptions. Document any changes in generated sequences relative to GSL and `qrng`.
4. Replace the probability routines derived from R. Compare log tail probabilities, quantiles, convergence and error handling against high-precision calculations and earlier tests.
5. Review sources, headers, tests, distribution archives and notices together. Update the licence, file notices, documentation, package metadata and release notes. Test the numerical results, packages, headers and downstream applications.

### Scope and limitations

The review covered tracked files and selected source histories. Missing upstream files and ownership records limited the analysis. At this point there was no complete third-party licence manifest. Exhaustive source comparison, legal clearance and patent analysis lay outside its scope.

## MIT transition and incorporated code

Curupixa's own code is now offered under MIT. Leonardo de Oliveira Martins confirmed control of the rights needed for this change, including employer contributions and his own code imported from biomcmc-lib, guenomu, genefam-dist and branchtraits. Earlier GPL releases retain their original permissions. The transition does not erase historical attributions or relicense third-party components exclusively as MIT.

### Review scope and findings

The review builds on the [numerical replacement record](probability.md#probability-kernels-and-provenance), [RNG/hash replacement record](generators.md#generators-and-hashes), and the historical [7 November audit](#mit-relicensing-feasibility-audit). Active library sources, public/internal headers, tests, examples, build definitions and distributed notices were inspected for retained third-party implementations and conflicting licence declarations. phyloSMC's particle management, proposals, process backend and documentation were reviewed separately.

No remaining third-party GPL implementation was identified in the tracked runtime sources within this review. The identified R/GSL/qrng and GPL-intermediary RNG/hash implementations had already been replaced or removed. This review also removed the unresolved blog-derived integer mixers and their generator variants.

The owner-controlled notices were changed to MIT only after those removals and the grant checks below. Files incorporating third-party implementations retain their attribution and applicable licence terms. Mixed source files use compound SPDX expressions where appropriate. Scientific citations describe mathematical provenance separately from permission to incorporate particular source code.

### Remaining components and notices

| Incorporated source | Applicable notice and scope |
| --- | --- |
| SciPy/Xsf numerical approximations and coefficients, modified Jonker–Volgenant assignment | SciPy and Cephes BSD-3-Clause notices, including the assignment source notice, remain in `LICENSES/`. See [numerical sources](probability.md) and [graph algorithms](graphs.md) for the source versions. |
| ntHash DNA constants and split-rotation lineage | MIT notice retained in `LICENSES/ntHash-MIT.txt`. See [sequence hashing](sequences.md) for the source version and output compatibility. |
| MetroHash, Pelican and TestingRNG adaptations | Apache-2.0 text and named attributions retained in `LICENSES/Apache-2.0.txt` and `RNG-hash-NOTICE.txt`. These portions remain subject to those terms. |
| FastHash, PCG, SuperFastHash and MT19937 | Respective MIT or BSD notices retained in `LICENSES/`, with original authors and source records in the [generator and hash guide](generators.md). |
| SipHash and hash-prospector | CC0 and Unlicense grants retained. Jenkins, Murmur, FNV, Romu and Blackman/Vigna generator grants are recorded in the existing notices and source records. |
| Wang Yi's wyhash/wyrand family | Original [Unlicense grant](https://github.com/wangyi-fudan/wyhash/blob/master/LICENSE) additionally shipped as `LICENSES/Wyhash-Unlicense.txt`. |
| Interleave/deinterleave helpers | The original [geohash-int BSD-3-Clause grant](https://github.com/yinqiwen/geohash-int/blob/master/LICENSE), Copyright 2013 yinqiwen, is shipped as `LICENSES/Geohash-BSD-3-Clause.txt`. The bit-reversal snippets also have Sean Eron Anderson's explicit [individual-snippet public-domain grant](https://graphics.stanford.edu/~seander/bithacks.html). |

The ordered-combination implementation counts lexicographic suffixes. Its source comment now describes this calculation. The audit found no retained code from the Stack Overflow answer cited in an earlier comment.

### Removed variants

RRMixer, NASAM, Moremur and the distinct historical Stafford `entropy` mixer had blog descriptions without an established original permission record. Their active implementations and declarations were removed. Context generator IDs 2 and 13 are now rejected rather than reassigned, joining previously retired ID 19. The default xoshiro256++ streams and retained generator outputs are unchanged. The [historical descriptions](#variants-removed-pending-permission) preserve the mathematics, pseudocode and original links for possible reinstatement if permission is obtained. See [integer mixers](generators.md#integer-mixers-and-small-state-generators) for alternatives in the current API.

### Build tools and other material

The four tracked Autoconf Archive macros and the Free Software Foundation’s `INSTALL` file retain their own permissive copying notices. Generated Autotools support files in a source distribution retain their original licences and distribution exceptions. A source distribution can therefore contain GPL-labelled build helpers with exceptions while the runtime code is offered under MIT and the recorded permissive component terms.

Optional compression libraries retain their own terms. The README records the public-domain origin of the owl image. The references to former GPL implementations document how the project replaced them. Source packages and installed notices both include `LICENSES/`.

Retain those notices when redistributing relevant binary or source components. The top-level MIT licence applies to the project's own contributions, with incorporated third-party terms preserved.

## Provenance review after the numerical and RNG replacements

At this intermediate stage the repository still carried GPL-3.0-or-later notices. The [MIT transition record](#mit-transition-and-incorporated-code) documents the subsequent licence change. The [numerical](probability.md#probability-kernels-and-provenance) and [generator](generators.md#generators-and-hashes) reviews cover the R, GSL, portable-lib, Mailund and Xorgens replacements.

The assignment adapter used SciPy’s BSD source and the split-rotation hash used MIT-licensed ntHash code. The distribution included both notices. The graph, medoid and density-hierarchy routines followed published algorithm descriptions. The polynomial byte-window implementation in `rolling_hash.c` replaced the earlier MMseqs2 approach. Review of OPTICS, the hash table, dense SVD and assignment identified no further third-party GPL function bodies in these modules.

The review removed `lib/global/__unused.c` because its origins remained uncertain. It contained a pilot entropy and seeding function, two Brent/STD61-style generators and a duplicate FastHash mixer. These functions had no public declarations or callers.

### Remaining records to establish

The following issues were open at this stage. The [subsequent review](#mit-transition-and-incorporated-code) records the decisions on individual components.

| Area | Evidence at the intermediate review |
| --- | --- |
| Evensen and Stafford blog mixers | The sources for `crpx_hashint_rrmixer64`, `crpx_hashint_nasam64`, `crpx_hashint_moremur64`, `crpx_hashint_entropy` and the corresponding RRMixer and Moremur generators cited blog posts. The review found no GPL origin and requested explicit permission or replacement. |
| `global/maths_and_bits.c` | The bit interleaving, deinterleaving and ordered-combination functions cited bit manipulation techniques, geohash and Stack Overflow. The review called for tracing the origins and permissions for each, including the separate terms for Stack Overflow. |
| Source distributions | Retain all third-party notices, review generated Autotools helpers under their own exceptions, and keep image/documentation rights separate. The four tracked `m4/ax_*.m4` files have permissive copying notices. |

The [7 November inventory](#mit-relicensing-feasibility-audit) lists the code present before these changes.

## Local validation

Each record gives the number of test suites available at that revision. The tests covered different configurations as the library evolved. The sanitised builds used AddressSanitizer (ASan) for memory errors and UndefinedBehaviorSanitizer (UBSan) for undefined operations. The test environment traced processes, which prevented LeakSanitizer from running in the builds indicated below.

### Hosted macOS runner selection

The portable-core matrix uses the standard `macos-15-intel` runner for x64 macOS coverage. Two earlier `macos-latest` jobs ended before acquiring a runner, with the annotation “The job was not acquired by Runner of type hosted even after multiple attempts” and an ARM64 capacity notice. [Later run](https://github.com/leomrtns/curupixa/actions/runs/49923800488) · [Earlier run](https://github.com/leomrtns/curupixa/actions/runs/49870375691)

GitHub lists `macos-15-intel` among its standard hosted runners, which are free for public repositories. The matrix completes platform jobs independently with `fail-fast: false`. [GitHub hosted-runner specifications](https://docs.github.com/en/actions/reference/runners/github-hosted-runners#standard-github-hosted-runners-for-public-repositories)

### Optional tree edits, sessions and metadata

All 51 CTest suites passed in static and shared Release builds with Core, Runtime, General phylogenetics, Gene and species trees and Inference enabled. Compression and optional processor instructions were disabled.

Tests checked that an edit could be undone after allocation failures. For rooted trees and unrooted trees oriented from a reference tip, the tests checked how to reverse a move and how likely each ordered choice of edges was. Other checks compared incremental and complete likelihood calculations, tracked original taxa through pruning and verified optional NEXUS metadata.

The 85 installed headers passed 176 C17 and C++17 compilation checks with strict warnings. Tests included each header alone, repeatedly and in combination with others. The include graph contained no cycles. The discrete-character examples gave the same likelihood and parsimony results with static and shared installations. The examples of tree edits and alignments also compiled and ran. See [trying and undoing changes](moves.md#trying-and-undoing-changes).

### Probability and GSL-derived replacements, 22 November 2026

The replacement probability functions passed all 37 suites in strict static, shared and ASan/UBSan builds. The build with General phylogenetics alone passed 27 suites. All five phyloSMC suites passed against the updated checkout. The 74 installed public headers passed 154 C17 and C++17 checks. The Autotools build passed 37 suites and produced an archive containing the new sources, private coefficient tables and BSD notices.

With leak detection disabled under process tracing, the tests included 5,000 evaluations of the logarithm of the gamma cumulative distribution function (log CDF) and 1,000 gamma quantiles against SciPy and mpmath. Relative errors excluded cases where the reference value underflowed. The largest scaled log CDF discrepancy in the tested shape range was `1.15e-14`. Separate high-precision tests covered large shapes and small tail probabilities.

The Poisson tests compared both the sample mean and variance with their expected values for means of 1, 100 and one million. The [numerical guide](probability.md#probability-kernels-and-provenance) describes the sources, changes to random sequences, timings and the cost of evaluating inverse functions.

### Molecular clocks and phyloSMC integration, 22 November 2026

All 37 suites passed in strict C17 static, shared and ASan/UBSan builds. The shared build with General phylogenetics alone passed 27 suites, and Autotools passed 37. The 74 installed public headers passed 154 C17 and C++17 checks, individually, repeatedly and in combination.

Clock densities agreed with independent lognormal and exponential formulae. Sampled rates reproduced the specified arithmetic means. Further tests covered tip dates, invalid time proposals, the single allowed rate of a strict clock, normalisation of log weights, temperatures chosen by conditional effective sample size and resampling with zero weights.

The separate phyloSMC engine passed tests for analytic evidence and sequential weight updates using these functions. Installed CMake and Python programs called its shared libraries. On Linux the installed executable found neighbouring libraries through relative search paths. This test covered neither macOS nor large datasets. Leak detection was disabled.

### Comparative methods and sampling, 22 November 2026

All 36 suites passed in strict C17 static, shared and ASan/UBSan builds. The shared build with General phylogenetics alone passed 27 suites. Process tracing prevented leak checks. The 71 installed public headers passed 148 C17 and C++17 checks individually, repeatedly and in combination. The Python example used all three libraries. Additional `ctypes` calls tested Sobol sequences, tree sampling and prior densities.

For a non-reversible four-state model, exhaustive enumeration of node states gave independent checks on the likelihood, marginal ancestral state probabilities, most likely joint assignment and conditional samples. For a two-state process, independent calculations verified transitions and integration over exponential branch lengths. Histories sampled conditional on their endpoints satisfied the specified endpoints and change constraints. Their mean number of events agreed with the analytic conditional mean.

- Scoary pairings agreed with exhaustive enumeration of edge-disjoint paths for every assignment of categories to four tips.
- Gaussian fits and conditional moments under the Ornstein–Uhlenbeck model agreed with independent calculations.
- Distance tests checked invariance to the storage root and known differences in split lengths. For example, one pair of trees gave an ordinary Robinson–Foulds (RF) distance of 2 and a length-weighted RF distance of 10. The ordinary distance agreed with the separate RF calculation. Triplet tests distinguished resolved and unresolved topologies.
- Two-tip birth–death densities integrated correctly for the tested rates, including critical and subcritical cases. The tests distinguished tree shape frequencies under the uniform distribution over labelled topologies (PDA), Yule and coalescent models.
- Tests of constrained trees checked topology probabilities, rejected invalid parent graphs and resolved a polytomy with 4,000 tips. Comparisons using gene-to-species mappings retained every gene copy and reported how many species were absent.

The tests of exact values and distributions used small examples. See the [comparative guide](traits.md) for the limits of dense regression, [tree distances](distances.md) for triplet and quartet enumeration and [sampling assumptions](priors.md#tree-priors) for prior conditioning. The transition calculations also imposed a finite limit on the uniformisation series.

All 36 Autotools suites passed. The distribution check built, tested, installed, uninstalled and cleaned the release archive.

### Three-library branch, 21 November 2026

All 33 suites passed in strict C17 static, shared and ASan/UBSan builds with leak detection disabled. A shared build with General phylogenetics alone passed 25 suites. At that revision this library contained likelihood, parsimony, phylogenetic comparative methods and ancestral state reconstruction. The exported symbols of General phylogenetics excluded the gene-to-species adapters and reconciliation by lowest common ancestor (LCA) mapping.

The 61 installed public headers passed 128 C17 and C++17 compilation checks individually, repeatedly and in combination. CMake and pkg-config clients used the static, shared and single-library installations both before and after relocation. The full and single-library Autotools builds passed 33 and 25 suites respectively. The distribution check included installation, removal and cleanup. After the archive was updated, the final unrooted nearest-neighbour interchange (NNI) implementation passed the static, shared and sanitised suites.

Tests of duplication, transfer and loss (DTL) checked analytic sums over finite histories, dated transfer restrictions and independent reconstructions of root mappings. Other tests counted quartet resolutions, classified quartets with paralogues, checked that conditional clade probabilities summed to one and sampled previously unseen combinations of clades. For star trees with two and three tips, the tanglegram optimum agreed with exhaustive permutation searches for every possible subset of links.

The tests addressed these individual calculations. Comparing large datasets, continuous-time DTL models or the full ASTRAL search would require separate experiments. See [paralogy-aware quartet comparisons](paralogs.md#paralogy-aware-quartet-objective).

### Downstream trait API update, 7 November 2026

The update for branchtraits passed 26 suites in both a strict static Debug ASan/UBSan build and a strict shared Release build with all three compression formats available at the time. The five unchanged branchtraits suites passed, including the command line, Python and C examples. Builds and test data stayed inside `build/`.

The 51 installed public headers passed 108 C17 and C++17 checks individually, repeatedly and in combination. The include graph was acyclic. Private headers stayed in the source tree. The complete trait example ran as C17 and C++17 against the installed shared library. Autotools passed its bootstrap, strict build, 26 test suites, installation and distribution checks with XZ enabled.

Tests enumerated discrete node states and global parsimony optima on small trees. Independent calculations with dense Gaussian covariance and precision matrices checked the Brownian likelihood and every ancestral mean and variance. Tests of phylogenetically independent contrasts included hand calculations.

Cases included zero, missing and signed lengths, unknown states and uncertain observations, directed costs, polytomies, unary nodes, ties and alphabets of one or 70 states. Tests also covered destruction of stored trees and simultaneous workers.

Rooting tests tracked identifiers, labels, taxa and all pairwise tip distances. Each allocation during a rooting operation was forced to fail in turn. On annotated star trees with 1,000, 2,000 and 4,000 tips, appending to a validated tree required no new allocations for validation, even after changes to labels and lengths.

Linker instrumentation recorded no allocations, mappings or validations in 100 calls after preparation. The ordinary calls required 1,000 allocations, 100 mappings and 100 validations. The unstripped shared object measured 381,760 bytes on disk and occupied 120 KiB of resident memory immediately after loading. Tree-only clients linked the same amount of code and data with individual and umbrella headers. In both cases the linker omitted the new ancestral reconstruction and comparative methods.

The measurements covered one platform and process. Multi-process MPI runs and leak checks were outside this test. ASan used `detect_leaks=0` under `ptrace`. See the [comparative methods](traits.md) and [footprint measurements](developer.md#headers-and-memory-footprint).

### Earlier migration/build validation

Validated on 6–7 November 2026 with GCC 13.3.0, CMake 3.28.3 and Python 3.12.8 on Linux. All generated builds, test fixtures and temporary consumers stayed inside this checkout's `build/` directory.

### Build and regression matrix

| Configuration | Result |
| --- | --- |
| Static Release, optional dependencies disabled (6 November) | 19/19 CTest suites passed. |
| Static Release, zlib 1.3, bzip2 1.0.8 and liblzma 5.4.5 enabled | 19/19 suites passed. |
| Shared Release, all three codecs enabled, strict warnings (7 November) | 21/21 suites passed. |
| Debug, optional codecs disabled, `-Wall -Wextra -Wpedantic -Werror`, AddressSanitizer and UndefinedBehaviorSanitizer (7 November) | 21/21 suites passed. Earlier all-codec sanitised run passed the then-current 19 suites. |
| OpenMP 4.5, Release, all codecs enabled | 19/19 suites passed. |
| Autotools, all codecs, OpenMP and strict warnings (7 November) | 21/21 `make check` suites passed. Bootstrap, installation and XZ-enabled `make distcheck` passed. |
| CMake build from the Autotools release tarball, XZ enabled (7 November) | 21/21 suites passed. |

The suites cover containers, trees, runtime ownership/threading, statistics, probability functions, hashing, suffix indexing, topology operations/construction/collections, alignment patterns and distances, compression, GFF3, parsimony/reconciliation, minimisation, SVD, clustering, assignment/edit/split distances, analytic substitution models, generic character data and phylogenetic likelihoods.

Scientific regressions include probability tails and quantile support, BioNJ branch distances, OPTICS border points, weighted parsimony overflow, mapped multi-copy splits and scaled matrix reconstruction. Parser tests cover malformed input, quotes/comments, deep trees, large polytomies, locale-independent decimal scores and compressed-stream integrity. Cladistic regressions compare RF and assignment costs with independent implementations, test one-pair assignments, polytomies, repeated copies, word boundaries and workspace reuse. A legacy genefam-dist driver and curupixa agreed on every RF and non-degenerate h-distance for 160 seeded binary-tree pairs. See the corrections for single pairs and differences in tie breaking in the [distance guide](distances.md#greedy-dspr-and-hdist-conventions).

All-root reconciliation tests rebuild every edge-rooted gene tree independently and compare duplication/full-loss scores with the existing rooted reconciler, and represented-loss/extra-lineage scores with independently pruned species trees. Cases include unequal species depths, absent species, repeated gene copies, one-tip inputs and unsupported polytomies. Ancestry snapshots match parent-walk LCA for all node pairs in the test tree and remain usable after destroying that tree.

New model tests compare analytic kernels against independently constructed generators, uniformisation exponentials and pivoted resolvents. Likelihood tests enumerate complete small-tree state assignments independently of pruning, check fixed and sitewise exponential modes, artificial-root semantics, partial vectors, and deep-tree log-space stability. Generic character/parsimony tests cover more than 64 states, custom costs, ambiguous observations, overflow and concurrent workers sharing immutable inputs. The XZ, gzip and bzip2 tests covered concatenated members, empty streams, alternating line and block reads, truncated data, trailing garbage and corrupted payloads. XZ-specific tests also cover valid four-byte padding between/after streams.

Curupixá and Python’s `gzip`, `bz2` and `lzma` modules successfully read each other’s output for a 1,000,003-byte input. The sanitised run checked memory access and undefined behaviour with `ASAN_OPTIONS=detect_leaks=0` because process tracing prevented leak detection.

### Consumer and package checks

- Fresh installed static/shared libraries linked and ran from separate C and C++ consumer projects. The new gene/species example compiled and ran as C17 and C++17 against both installed variants.
- All 49 installed headers compiled independently and repeatedly as C17 and C++17 with strict warnings. The 104 compilation checks included combining headers in forward, reverse and shuffled order. Both source and installed header dependency graphs were acyclic. Private runtime, constant and substitution-model headers were absent from the installed API.
- The public discrete-character example compiled and ran against freshly installed static/shared CMake packages as both C17 and C++17, including fixed/sitewise likelihood and the same-data parsimony interface.
- A Python `ctypes` smoke test evaluated binary likelihood and parsimony and destroyed all objects. The fixed example returned log likelihood `-5.3920926373562` and parsimony score `3`.
- Installed OpenMP-built static/shared packages worked from C++-only CMake projects with OpenMP discovery disabled. An installed all-codec shared consumer also worked with codec package discovery disabled. Building the library itself required codec development headers.
- A parent project built and ran through `add_subdirectory()` and `curupixa::curupixa`, with curupixa tests and installation disabled by default.
- CMake and pkg-config consumers worked with an overridden installation prefix. pkg-config also worked after moving a prefix with a nested relative library directory, and with a separately configured absolute library directory.
- The default shared object measured 345,624 bytes on disk and 120 KiB resident immediately after loading in the measured process. Static tree-only clients had identical text/data/bss sizes with narrow and umbrella includes, and no likelihood/reconciliation/SPR/SVD/GFF3 symbols. See [memory measurements](developer.md#headers-and-memory-footprint).
- `git diff --check` passed. Git tracked the required CMake templates and ignored generated files.

### Reproduce the default checks

Run the following commands from the checkout root.

```sh
cmake -S . -B build/cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build/cmake --parallel
(cd build/cmake && ctest --output-on-failure)
```

The parenthesised CTest invocation also works with the declared CMake 3.16 minimum. Separate build directories preserve other configurations. Optional feature switches and installation instructions appear in [building and installing](build-systems.md).

### Limits of this validation

The build used Autoconf 2.71, Automake 1.16.5, Libtool 2.4.7 and liblzma 5.4.5. Running Autotools on an isolated copy of the sources inside `build/` kept generated scripts out of the working tree. A strict build revealed a problem in the test for the maths library. Using the declared prototype for `sqrt` and a volatile function pointer prevented declaration warnings under `-Werror` and stopped the optimiser removing the call. See the [build-system decision](build-systems.md).

Optional codecs remain disabled by default. No system packages were installed. This run did not test an MPI application across ranks, macOS, Windows, another compiler architecture or a cross-compiled runtime. Threaded tests exercised arbitrary POSIX worker threads and explicit streams. The library itself introduces no MPI runtime dependency. Algorithmic limits and remaining biomcmc-lib functionality are recorded separately in the [migration inventory](developer.md#migration-coverage).

### Logical rootedness and tree distributions (0.3.0)

In 0.3.0 a tree without a rooting declaration was treated as unrooted. [Version 0.3.1](#rooted-input-default-031) changed this default. Tests distinguished the biological root from the node used to traverse the tree in memory. They covered explicit annotations, cloning, consistency within a collection, invalidation after changes and restoration after undo. Reconciliation still used two passes for unrooted gene trees.

All 59 suites passed in Release shared and static builds and a Debug ASan/UBSan build. ThreadSanitizer checks covered Runtime, concurrent likelihoods and mappings, representative trees and sampling from shared distributions. The numerical build passed its four suites. The build with General phylogenetics alone passed its configured tests. Installed headers passed 186 individual, repeated and combined C17 and C++17 checks. Installed C and C++ clients and the Python example ran successfully.

- Tests of highest independent posterior subtree reconstruction (HIPSTR) included a reconstructed topology absent from the sample. Quartet tests checked improvements by local search. Inputs included changes of storage root and sample order, taxon sets spanning several 64-bit words, very small weights and explicit search limits.
- On binary trees, dynamic programming for maximum agreement subtrees (MAST) and their common kernel (KAST) agreed with exhaustive searches on 60 five-tip cases and 160 independent collections of six or seven tips. The checks covered alternative orientations of unrooted trees and every returned subtree. Searches on multifurcating trees had finite budgets.
- Tests compared empirical and conditional clade probability (CCP) samples with the probabilities calculated by the corresponding evaluators. Combining duplicate observations preserved topology probabilities. Four workers sharing immutable distributions reproduced the serial results.
- Tests of a common rooting considered terminal edges. MAPminer used a heuristic to search large sets of taxa for removal. See the [summary methods](summaries.md) for what each search guarantees.

### Rooted input default (0.3.1)

From 0.3.1 the reader treats unmarked binary and multifurcating trees as rooted by default. Tests covered explicit rooting declarations, comments, quoted labels, conflicting annotations and NEXUS `TREE` and `UTREE` commands. Input tests checked trees spanning the 4,096-byte buffer, writing and rereading files, empty input and failures while appending to a collection.

Changing the logical flag to unrooted preserved connectivity, labels, lengths and identifiers. Calculations depending on the previous flag had to be repeated. Tests for neighbour joining and BioNJ confirmed unrooted output for ordinary and degenerate cases. Tests of rooting requirements declared unrooted examples explicitly. A second review covered constructors, copies, metadata of derived trees and checks on the logical root. The module map and dependency graph were up to date at this revision.

All 59 suites passed in Release shared and static builds and under ASan/UBSan with leak detection disabled. Five ThreadSanitizer suites passed, covering rootedness, representative trees, sampling from a collection, Runtime and concurrency. All 90 installed headers passed 186 individual, repeated and combined C17 and C++17 checks. Separate C17 and C++17 clients tested the default rooted trifurcation, warning callback, logical unrooting and choice of reading policy. The Python example also ran against the installation.

### Native tree-pair benchmark

The [benchmark report](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/tree-pairs-2026-12-21/REPORT.md) compares Curupixá with biomcmc-lib on trees of 50 and 500 tips. Five Release repetitions measured construction, traversal, 1,000 controlled subtree prune and regraft (SPR) moves, Robinson–Foulds (RF) distance, approximate SPR distance (dSPR) and two-pass reconciliation. Separate runs measured the effect of link-time optimisation, counted allocations and collected `gprof` profiles. The comparison excluded preliminary runs without optimisation.

The two libraries agreed on all 292 RF values and all 292 reconciliation minima. The report lists dSPR differences for each completed pair. For some independently generated 500-tip pairs, Curupixá exceeded the 20-second process limit. The corresponding records give a lower bound on the elapsed time and leave the distance unknown. The experiment left the library code unchanged.

## Documentation consolidation and measured optimisation

Commit `ccce5f2` consolidated the scientific notes into four guides and removed generated copies of headers, module-map annotations and mandatory graph checks. The [dependency diagram](README.md#dependencies) shows public includes. The [developer guide](developer.md) explains how to generate the complete graph.

The [optimisation trials](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/tree-pairs-2026-12-21/REPORT.md#retained-optimisation-trials) compared three changes with revision `ede4b67` on the same inputs. All 59 suites passed with static, shared and ASan/UBSan builds. The 90 installed headers passed 186 C17 and C++17 checks.

- In the approximate SPR distance calculation, each step merges two tips that share a parent in both trees, a pair known as a common cherry. Waiting until a sequence of these merges is complete reduces the number of times the remaining splits must be restricted and sorted.
- During construction of a patristic distance matrix, merging lists of descendant tips at their common ancestor allows each pairwise distance to be computed once.
- A query for the lowest common ancestor of two identical nodes can immediately return that node. A query involving the storage root can immediately return the root. Both shortcuts use the existing index.

The comparisons preserved scores and pruning records on 900 tree pairs and 4,800 comparisons of packed splits. The benchmark files record timings, allocations and the effect of each change. Limiting the ancestor search by tree depth gave inconsistent speed improvements and was discarded. The time limit still prevented measurement of dSPR on independent 500-tip trees.

## Documentation and API review for 0.4.0

Reviewers compared the component guides with the scientific material in revision `ede4b67`. They checked the references, mathematical definitions, descriptions of methods and records of source code origins. For each apparent omission they checked whether the information had moved, the API had changed or the explanation needed restoring.

The review restored the count of binary resolutions at a multifurcating root and clarified the assumptions about roots and collections. It also corrected the description of nearest-neighbour interchange and added names of public functions to the utility guides. The [references](references.md) identify original sources and permissions. Benchmark files retain the revisions and function names that were measured.

### Archived build verification text

The source-release check used an isolated source snapshot under `build/`.

Autoconf 2.71, Automake 1.16.5, Libtool 2.4.7 and liblzma 5.4.5 were installed for this run. Bootstrapping, out-of-source configuration, compilation, tests, installation and `make distcheck` all succeeded with gzip, bzip2 and XZ enabled. The resulting source-release tarball also configured, compiled and passed all 19 suites through CMake with XZ enabled, checking that the archive includes the CMake templates, private headers and new character-analysis sources. CMake all-codec Release and strict AddressSanitizer/UndefinedBehaviorSanitizer builds passed the regression suites.

Codec tests cover round trips, concatenated members, empty streams, mixed line/block reads, truncation, trailing garbage and payload corruption. Independent read/write interoperability checks with Python's gzip, bz2 and lzma interfaces passed for a 1,000,003-byte input. See the [validation report](#local-validation) for the full implementation test matrix and remaining platform limits.

## Retired generators and mixers

### Variants removed pending permission

The project removed these variants because the cited publications did not establish permission to redistribute the implementations. The audit found no evidence of a GPL derivation for these snippets.

| Variant | Algorithmic structure and original description |
| --- | --- |
| RRMixer, published as rrmxmx | Combine the input with two rotated copies, followed by two multiplication stages and intervening right-XOR shifts. [Evensen, July 2018](https://mostlymangling.blogspot.com/2018/07/). |
| NASAM | Combine two rotated input copies, then alternate multiplication with a combination of two right-XOR shifts. Curupixa formerly added a fixed XOR offset before that pipeline. [Evensen, January 2020](https://mostlymangling.blogspot.com/2020/01/nasam-not-another-strange-acronym-mixer.html). |
| Moremur | Alternate two odd multiplications with right-XOR shifts, with a final right-XOR shift. [Evensen, December 2019](https://mostlymangling.blogspot.com/2019/12/stronger-better-morer-moremur-better.html). |
| Curupixa's `entropy` variant | A historical offset followed by a Stafford multiply/XOR-shift variant distinct from retained SplitMix/Mix13. [Stafford, September 2011](https://zimbry.blogspot.com/2011/09/better-bit-mixing-improving-on.html). |

The following pseudocode describes the class of transformations, without reproducing any removed implementation or its exact parameter schedule:

```text
mix_word(word, stages, word_width):
  for stage in stages:
    if stage is ROTATED_XOR:
      word = word XOR rotate_right(word, stage.rotation_a)
                  XOR rotate_right(word, stage.rotation_b)
    if stage is ODD_MULTIPLICATION:
      word = (word * stage.odd_multiplier) modulo 2^word_width
    if stage is SHIFTED_XOR:
      previous = word
      word = previous XOR (previous shifted right by stage.shift_a)
      if stage has a second shift:
        word = word XOR (previous shifted right by stage.shift_b)
  return word

counter_generator(state, increment, permitted_mixer):
  state = (state + increment) modulo 2^word_width
  return permitted_mixer(state)
```

### Removed interfaces and identifiers

Removed integer functions are `crpx_hashint_rrmixer64`, `crpx_hashint_nasam64`, `crpx_hashint_moremur64` and `crpx_hashint_entropy`. Removed generator functions are `crpx_rng_rrmixer_seed64` and `crpx_rng_moremur_seed64`. Context generator IDs 2 (Moremur) and 13 (RRMixer) now return `CRPX_ERROR_INVALID_ARGUMENT`. Previously retired ID 19 remains invalid. Each retired identifier remains reserved. Existing clients using these functions must select an explicitly named retained alternative and rebuild.
