# Historical validation and licence records

These records retain earlier validation and provenance findings. Paths and statements here describe their recorded versions, rather than additional contributor requirements.

## MIT relicensing feasibility audit

Historical review: the [MIT transition record](#mit-transition-and-incorporated-code) supersedes statements below about the current project licence and unresolved items. Progress: the [probability replacements](core.md#probability-kernels-and-provenance) and [RNG/hash cleanup](runtime.md#generators-and-hashes) document later changes. The [current provenance review](#provenance-review-after-the-numerical-and-rng-replacements) records the remaining questions. The findings below retain their historical scope. Audited the working source at `a1adfc4` on 7 November 2026. The user confirms control of the rights needed to relicense their own contributions, including employer-owned work and their own code imported from biomcmc-lib, guenomu, genefam-dist and branchtraits. This confirmation does not cover unrelated third-party code embedded in those projects.

**Conclusion: an MIT release appears technically achievable, but the current checkout is not ready for an MIT-only licence change.** There are identifiable third-party derivations requiring replacement, permission or a verified permissive source. Updating SPDX identifiers or calling retained copies “inspired by” would not resolve them. This is an engineering provenance audit and remediation plan, not legal clearance.

No source attribution, copyright notice or project licence was changed during this audit. [The historical references](references.md) remain intact. [The findings CSV](https://github.com/leomrtns/curupixa/blob/main/docs/261107.licence-provenance-findings.csv) records 41 targeted evidence locations; it is a triage list, not a complete line-by-line ownership determination. Line numbers refer to the audited commit and nearest-symbol hints are navigation aids. Git author identities all appear to name Leo, but commit authorship alone does not establish ownership of incorporated code.

### What changing a licence requires

A copyright holder can offer their own work under another licence. Previously issued GPL permissions continue for previous releases. Third-party GPL adaptations need permission from the relevant holders or replacement with independently implemented/permissively sourced code; small edits, renamed variables, a C-to-C++ translation or a new API do not establish independent authorship. See the [GNU licensing FAQ](https://www.gnu.org/licenses/gpl-faq.en.html) and [GPLv3 section 5](https://www.gnu.org/licenses/gpl-3.0.html#section5).

The US Copyright Office distinguishes protected program expression from functional algorithms in [Circular 61](https://www.copyright.gov/circs/circ61.pdf). That distinction supports implementing the same mathematical method independently; it does not by itself clear a particular port or settle jurisdiction-specific borderline cases. Record the mathematical specification, new implementation provenance and validation rather than promising a legal clean room after already inspecting the source.

A project may offer its own code under MIT while retaining compatible third-party BSD/Apache/CC0 components under their original terms. That differs from declaring every file exclusively MIT. The [MIT licence](https://opensource.org/license/mit) itself requires retention of copyright and permission notices. Apache/BSD obligations also remain; a bibliography alone is insufficient.

### Current source requiring action

| Area | Current evidence | MIT path | Expected effort |
| --- | --- | --- | --- |
| `lib/prob_distribution.c` | Explicit R Core Team/R 2.9.1 Rmath derivation at lines 1–4; about 1,282 lines, with normal/gamma/Poisson CDFs, quantiles and auxiliary series/approximations. Some later routines are new, so this is not a claim that every line is copied. | Replace the R-derived kernels and review associated coefficients/comments, or obtain suitable permission. Standard C maths can cover some operations; specialised tails/quantiles need an independently documented or verified permissive numerical implementation. | Largest task; numerical validation is substantial. |
| `lib/index_arrangement.[ch]` | Explicit GSL/Brian Gough attribution; implementation about 307 lines. | Reimplement permutation/combination iteration, ranks and related helpers from specifications, preserving the API and tested boundary conventions where appropriate. | Small to moderate. |
| `lib/quasi_random.[ch]` | Explicit GSL/O. Teytaud and R qrng provenance; implementation about 160 lines. | Independently implement Halton/radical inverses and Korobov operations from mathematical definitions, or replace with a verified permissive implementation. | Small to moderate; document scrambling and sequence changes. |
| `lib/quasi_random_constants.h` | Active prime list documents regeneration; disabled `#if 0` block retains GSL/Trolltech provenance. | Retain/regenerate mathematical prime values with recorded provenance; remove unnecessary copied historical source from the new release. | Small. Mathematical prime values are different from a copied implementation. |
| `lib/global/hash_functions_generators.c` | Mixed origins across about 827 lines; multiple portable-lib and mailund/hash citations alongside permissive-origin algorithms. | Audit per function and macros, not by the file's single GPL header. Replace unresolved portions or re-source exact variants from verified originals. | Moderate overall; some functions are tiny. |
| `lib/global/random_number_generators.c` | Mixed origins across about 414 lines, including portable-lib and testingRNG citations. | Verify each generator's original grant and variant; replace copied intermediary changes, or remove unused generator choices. | Moderate; reproducibility/seed-state checks matter. |
| `lib/global/random_number.c` | portable-lib fasthash citation in the integer reduction helper; existing legacy sampling helpers also merit provenance review. | Review the cited helper and sampling implementations, rather than assuming a newly wrapped RNG clears all old code. | Small to moderate. |
| `lib/global/maths_and_bits.c` | A Stack Overflow citation remains in `crpx_ordered_combination_n_k`; other code cites bit hacks/geohash sources. | Check whether the present implementation still copies the answer. If so replace independently or satisfy applicable terms; verify exact bit-hack/geohash grants. | Small, but outside the GPL-only search. |

GSL/qrng/R citations in these files are direct local evidence; the audit does not assume every small formula is independently copyrightable. Their presence nevertheless prevents responsibly certifying the entire checkout as cleared from a blanket header edit.

### Hash functions are replaceable

There is no technical reason that hashes must remain GPL. Source lineage matters more than the family name. For example, a permissive original does not automatically license later changes in a GPL intermediary.

| Current family or source | Evidence and next action |
| --- | --- |
| Mailund helpers | `crpx_hash_jenkins_mailund_seed32`, `crpx_hash_mailund_seed32`, `crpx_hash_rotating_seed32` explicitly cite mailund/hash. Its [repository identifies GPL-3.0](https://github.com/mailund/hash). Seek original-author permission, independently implement the specification, or replace/remove the helpers. Jenkins' algorithm name alone does not clear the Mailund adaptation. |
| portable-lib helpers | FNV, fasthash/fastmix, Hsieh, MetroHash variants and several RNGs cite [portable-lib](https://github.com/opencoff/portable-lib), identified as GPL-2.0 at repository level. Individual files can have different original grants; the exact cited file revisions were not retrieved successfully during this audit, so file-specific clearance remains unresolved. |
| SipHash | Its [original project](https://github.com/veorq/SipHash) explicitly offers CC0, MIT and Apache-with-LLVM-exception options. Curupixa retains original-author attribution. Compare the exact incorporated variant and preserve the chosen licence notice; this is a strong retention candidate. |
| xoroshiro/xoshiro | [The original xoroshiro128+ source](https://prng.di.unimi.it/xoroshiro128plus.c) grants public-domain dedication with a permissive fallback. Re-source the required historical variant and remove any separately licensed intermediary additions. This does not automatically clear every other RNG in curupixa. |
| MurmurHash/FNV and simple mixers | Curupixa comments identify public-domain/CC0 origins for several of these. Verify the exact original files, constants, helper macros and any added code before retaining them under a permissive release. Treat these as candidates, not already-cleared copies. |
| MetroHash | The [current original project's licence](https://github.com/jandrewrogers/MetroHash/blob/master/LICENSE) is Apache-2.0. This provides a potential GPL-free route after variant comparison, with Apache notices retained; it is not an MIT-only grant. |
| Fast-hash | The [original project](https://github.com/ztanml/fast-hash) exists separately from portable-lib. Inspect and preserve its exact source-file licence before reuse; repository availability is not permission. |
| PCG/testingRNG/other collections | [PCG's minimal C download](https://www.pcg-random.org/download.html) labels its example Apache-2.0. Do not infer an entire collection's copied-file rights from its root licence or from another implementation of the same algorithm. |

For exact replacements, test byte outputs, endian handling, seeds/state layout and random sequences. If a different algorithm is chosen, rename/version its interface and document changed reproducibility. Hash speed and statistical quality need separate validation from copyright provenance.

### Your phylogenetic algorithms and earlier replacements

The user-controlled tree, LCA, reconciliation, dSPR, likelihood, ASR/PCM and data/model contributions do not need rewriting merely because an earlier release used GPL. Their original mathematical references can remain as scientific attribution. This is conditional on the underlying code genuinely being within the confirmed rights, rather than inherited third-party portions.

Existing documentation describes current hashtable, suffix-array, dense SVD, simplex and assignment implementations as replacements for older implementations. Those comments are useful leads, not proof of independence. Current hashtable source uses a small open-addressed implementation; the simplex source expressly records replacing an incomplete GSL draft. Review actual derivation/history before marking these cleared. Historical references to Rec-I-DCM3, GOPTICS, SVDLIBC or the Hungarian library do not by themselves prove those implementations are still present, nor establish that a rewrite necessarily eliminated every borrowed element.

### Distribution beyond the runtime library

- All four tracked `m4/ax_*.m4` macros have their own permissive copying notices. Preserve those notices; they need not become MIT or be removed merely because they support GNU build tools. Generated Autotools helpers need their own notice/exception review in release tarballs; using a GPL compiler/build tool does not alone make the library GPL.
- `lib/global/__unused.c` and disabled source blocks are still tracked/distributed even when uncompiled. Review/remove unresolved copies from the future MIT source distribution; keeping historical versions in Git does not require rewriting history or erasing their notices.
- Older exploratory `tests/check_*` and `tests/dieharder*` files need a source-distribution review. External libcheck/Dieharder test-tool use is different from shipping copied GPL test code. They do not belong in the runtime dependency assessment by default.
- Preserve independent notices for optional zlib/bzip2/liblzma dependencies when packaging/distributing them. Their optional presence is not evidence of a GPL runtime dependency here.
- The logo has separately documented image provenance in the README. A software MIT notice does not automatically relicense images or documentation obtained from other authors.

### Recommended implementation sequence

1. Record the ownership confirmation and keep the present GPL release intact while preparing replacements. Pin exact upstream source revisions and grants for every retained third-party component.
2. Re-source permissive hash/RNG originals, independently replace unresolved small helpers, and remove unnecessary historical source copies. Keep the historical bibliography and add a separate current third-party notices/provenance manifest.
3. Replace the GSL/qrng combinatorics and quasi-random code from documented mathematical specifications. Preserve behaviour where needed; document changed sequences otherwise.
4. Replace the R-derived probability kernels. Preserve robust log tails, quantiles and convergence/error behaviour; compare against high-precision numerical oracles and existing regressions. This deserves more care than changing comments.
5. Review the remaining modules, headers, tests, generated distribution and notices. Only then update LICENSE, per-file SPDX/copyright statements, README/docs/package metadata and release notes together. Run the full numerical/package/header/downstream checks.

For historical entries, use wording such as “Earlier releases incorporated implementation X under GPL; the current implementation was independently written from specification Y” only after that statement is true and supported by recorded work. Retained third-party code still needs its real attribution/licence. No historical reference needs to be deleted simply because the new version becomes permissively licensed.

### Scope and limitations

This pass inspected the tracked source/build/reference material and targeted source comments/history; it did not perform an exhaustive similarity comparison against every upstream revision, verify all possible ownership assignments or provide a patent analysis. Some upstream file fetches failed and remain explicitly unresolved. There is currently no complete third-party licence manifest. The bibliography alone cannot establish that every current line is solely user-owned or permissively licensed.

## MIT transition and incorporated code

Curupixa's own code is now offered under MIT. Leonardo de Oliveira Martins confirmed control of the rights needed for this change, including employer contributions and his own code imported from biomcmc-lib, guenomu, genefam-dist and branchtraits. Earlier GPL releases retain their original permissions. The transition does not erase historical attributions or relicense third-party components exclusively as MIT.

### Review scope and findings

The review builds on the [numerical replacement record](core.md#probability-kernels-and-provenance), [RNG/hash replacement record](runtime.md#generators-and-hashes), and the historical [7 November audit](#mit-relicensing-feasibility-audit). Active library sources, public/internal headers, tests, examples, build definitions and distributed notices were inspected for retained third-party implementations and conflicting licence declarations. Current tree, likelihood, reconciliation and inference calculations were distinguished from their historical reference implementations. phyloSMC's particle management, proposals, process backend and documentation were reviewed separately. No remaining third-party GPL implementation was identified in the tracked runtime sources within this review. The identified R/GSL/qrng and GPL-intermediary RNG/hash implementations had already been replaced or removed. This review additionally removes the unresolved blog-derived integer mixers and their generator variants. No claim of exhaustive source-similarity comparison or independent legal clearance is made. The owner-controlled notices were changed to MIT only after those removals and the grant checks below. Files incorporating third-party implementations retain their attribution and applicable licence terms. Mixed source files use compound SPDX expressions where appropriate. Scientific citations describe mathematical provenance separately from permission to incorporate particular source code.

### Remaining components and notices

| Incorporated source | Applicable notice and scope |
| --- | --- |
| SciPy/Xsf numerical approximations and coefficients; modified JV assignment | SciPy and Cephes BSD-3-Clause notices, including the assignment source notice, remain in `LICENSES/`. Source pins are recorded in the numerical and graph/clustering guides. |
| ntHash DNA constants and split-rotation lineage | MIT notice retained in `LICENSES/ntHash-MIT.txt`; the source pin and output compatibility are in the sequence-hashing guide. |
| MetroHash, Pelican and TestingRNG adaptations | Apache-2.0 text and named attributions retained in `LICENSES/Apache-2.0.txt` and `RNG-hash-NOTICE.txt`; these portions remain subject to those terms. |
| FastHash, PCG, SuperFastHash and MT19937 | Respective MIT or BSD notices retained in `LICENSES/`, with original authors and source records in the RNG/hash guide. |
| SipHash and hash-prospector | CC0 and Unlicense grants retained. Jenkins, Murmur, FNV, Romu and Blackman/Vigna generator grants are recorded in the existing notices and source records. |
| Wang Yi's wyhash/wyrand family | Original [Unlicense grant](https://github.com/wangyi-fudan/wyhash/blob/master/LICENSE) additionally shipped as `LICENSES/Wyhash-Unlicense.txt`. |
| Interleave/deinterleave helpers | The original [geohash-int BSD-3-Clause grant](https://github.com/yinqiwen/geohash-int/blob/master/LICENSE), Copyright 2013 yinqiwen, is shipped as `LICENSES/Geohash-BSD-3-Clause.txt`. The bit-reversal snippets also have Sean Eron Anderson's explicit [individual-snippet public-domain grant](https://graphics.stanford.edu/~seander/bithacks.html). |

The old Stack Overflow citation on ordered combinations did not describe a retained answer body: the current implementation counts lexicographic suffixes and was written as the Curupixa replacement. Its misleading inline citation was replaced by a description of the implemented operation. This does not claim permission to incorporate unrelated Stack Overflow answers.

### Removed variants

RRMixer, NASAM, Moremur and the distinct historical Stafford `entropy` mixer had blog descriptions without an established original permission record. Their active implementations and declarations were removed. Context generator IDs 2 and 13 are now rejected rather than reassigned, joining previously retired ID 19. The default xoshiro256++ streams and retained generator outputs are unchanged. The [integer-mixer guide](runtime.md#integer-mixers-and-small-state-generators) preserves algorithm-class pseudocode, mathematical descriptions and original links for possible reinstatement after permission is established.

### Build tools and other material

The four tracked Autoconf Archive macros and the FSF `INSTALL` file retain their own permissive copying notices. Generated Autotools support files in a source distribution retain their original licences and distribution exceptions; these tool files are separate from the compiled library. A source distribution can therefore contain GPL-labelled build helpers with exceptions while the runtime code is offered under MIT and the recorded permissive component terms. Optional compression libraries retain their own terms; they are not relicensed by Curupixa. The owl image has the separately documented public-domain provenance in the README. Documentation containing historical GPL names remains historical evidence, rather than an assertion that those implementations are active dependencies. `LICENSES/` is included in source distributions and installed notices. Retain those notices when redistributing relevant binary or source components. The top-level MIT licence applies to the project's own contributions, with incorporated third-party terms preserved.

## Provenance review after the numerical and RNG replacements

Historical review: the [MIT transition record](#mit-transition-and-incorporated-code) supersedes statements below about the current project licence and unresolved items. The current library still carries Curupixa's GPL-3.0-or-later notice. This review concerns incorporated third-party code that would matter for a later permissive release. Leo has confirmed control over his own contributions and code brought from his own repositories; the presence of an earlier GPL notice on that work alone does not require replacing it. The R/GSL numerical replacements and the identified portable-lib/Mailund/Xorgens paths are documented in [probability numerics](core.md#probability-kernels-and-provenance) and [random generators and hashes](runtime.md#generators-and-hashes). The new assignment adapter uses SciPy's BSD source, and the split-rotation hash uses MIT ntHash code. Their notices are shipped and installed. The new graph, medoid and density-hierarchy kernels were written from algorithm descriptions, with paper references in source and documentation. The current `rolling_hash.c` is a polynomial byte-window implementation; it contains no retained MMseqs2 code. Historical references to GOPTICS, Rec-I-DCM3, SVDLIBC and the older Hungarian implementation likewise do not establish that those bodies remain in the current implementations. The active OPTICS, hashtable, dense SVD and existing assignment sources use the later Curupixa implementations. This review found no further clearly identified third-party GPL function body in those active modules; it was not an exhaustive source-similarity audit against every historical upstream revision. The tracked but unbuilt `lib/global/__unused.c` was removed. It contained a pilot entropy/seeding function, two old Brent/STD61-style generators and a duplicate FastHash mixer. None was declared in public headers or called elsewhere. The provenance of those historical snippets was not established, so they were not presented as permissively cleared code.

### Remaining records to establish

| Area | Current evidence and required record |
| --- | --- |
| Evensen and Stafford blog mixers | `crpx_hashint_rrmixer64`, `crpx_hashint_nasam64`, `crpx_hashint_moremur64`, `crpx_hashint_entropy`, and the corresponding RRMixer/Moremur generator alternatives cite blog posts. Retain an explicit original permission record or replace/remove the affected variants before claiming complete permissive provenance. No GPL derivation was established for these in this pass. |
| `global/maths_and_bits.c` | Interleave/deinterleave and ordered-combination helpers retain bit-hack, geohash and Stack Overflow references. Their exact code history and applicable grants still need to be recorded. Stack Overflow licensing is a separate question from GPL provenance. |
| Source distributions | Retain all third-party notices, review generated Autotools helpers under their own exceptions, and keep image/documentation rights separate. The four tracked `m4/ax_*.m4` files have permissive copying notices. |

The [7 November audit](#mit-relicensing-feasibility-audit) and its CSV remain a historical inventory, rather than a list asserting that all identified bodies are still present. The project licence has not been changed by this revision.

## Local validation

### Hosted macOS runner selection

The portable-core matrix uses the standard `macos-15-intel` runner for x64 macOS coverage. Two earlier `macos-latest` jobs ended before acquiring a runner, with the annotation “The job was not acquired by Runner of type hosted even after multiple attempts” and an ARM64 capacity notice. [Current run](https://github.com/leomrtns/curupixa/actions/runs/49923800488) · [Earlier run](https://github.com/leomrtns/curupixa/actions/runs/49870375691)

GitHub lists `macos-15-intel` among its standard hosted runners, which are free for public repositories. The matrix completes platform jobs independently with `fail-fast: false`. [GitHub hosted-runner specifications](https://docs.github.com/en/actions/reference/runners/github-hosted-runners#standard-github-hosted-runners-for-public-repositories)

### Optional tree edits, sessions and metadata

Static and shared Release builds with core, runtime, phylogenetics, gene/species and inference enabled pass all 51 CTest suites. The additions cover edit rollback and allocation failures, rooted/anchored-unrooted proposal inverses and descriptor probabilities, full/incremental likelihood agreement, original-taxon pruning traces and optional NEXUS metadata. Compression and CPU-instruction options retain their disabled defaults.

The installed 85-header interface passes 176 standalone, repeated and combined-order C17/C++17 checks with strict warnings and an acyclic include graph. Unchanged discrete-character example consumers run against static and shared installations with their existing likelihood/parsimony reference values. The complete edit and alignment examples in the optional-state guide also compile and run. [Lifecycles and examples](moves.md#optional-state-for-repeated-phylogenetic-analyses)

### Probability and GSL-derived replacements, 22 November 2026

The replacement kernels pass all 37 suites in strict static, shared and ASan/UBSan builds. The lower-library-only configuration passes 27 suites; all five phyloSMC suites pass against the updated sibling checkout. The 74 installed public headers pass 154 C17/C++17 checks. Autotools passes 37 suites and produces an archive containing the new sources, private coefficient tables and BSD notices. Leak detection remains disabled under the tracing environment. Optional SciPy/mpmath checks exercise 5,000 gamma log-CDF cases and 1,000 gamma quantile cases, excluding reference underflow from relative-error comparisons. The worst observed scaled log-CDF discrepancy in the checked shape range was 1.15e-14. High-precision fixtures cover large-shape and tiny-tail cases separately. Poisson tests check both mean and variance across means 1, 100 and one million. The [numerical guide](core.md#probability-kernels-and-provenance) records provenance, changed random sequences, timing results and the accepted inverse-function cost trade-off.

### Molecular clocks and phyloSMC integration, 22 November 2026

All 37 suites pass in strict C17 static, shared and address/undefined-behaviour sanitised builds. The general-phylogenetics-only shared build passes 27 suites, and Autotools passes 37. The 74 installed public headers pass 154 standalone/repeated/combined C17/C++17 checks. Clock densities match independent lognormal/exponential formulas; sampled rates have the specified arithmetic means. Tests check dated-tip consistency, invalid temporal proposals, strict-clock point masses, log-weight normalisation, conditional-ESS temperatures and zero-weight resampling. The separate phyloSMC engine passes analytic evidence and online-weighting tests using these primitives. Installed CMake and Python clients call its shared API. Relative library search paths now allow installed component dependencies to be found beside their libraries on the tested Linux platform; the installed executable also runs without a development library path. No macOS runtime, large-data speed or leak-check result is claimed.

### Comparative methods and sampling, 22 November 2026

The expanded source passes 36 suites in strict C17 static, shared and AddressSanitizer/UndefinedBehaviourSanitizer builds. The lower-library-only shared build passes 27 suites. LeakSanitizer remains disabled under the tracing environment. All 71 installed public headers pass 148 standalone/repeated/combined C17/C++17 checks, and the Python example calls all three libraries. Additional ctypes calls exercise the new Sobol and tree-prior sampling/density interfaces. New tests enumerate non-reversible four-state assignments to check likelihood, marginal ASR and joint maxima, and compare conditional ancestral draws with exact probabilities. Independent binary-process formulas check transitions and exponential integration. Bridge samples have correct endpoints and change constraints; the binary-process conditional event mean agrees with its analytic value. Scoary pairing results match exhaustive edge-disjoint path enumeration for every four-tip category assignment. Gaussian fits and OU conditional moments match independent calculations. Weighted comparisons check storage-root invariance, known split-length differences and agreement with existing RF; triplets distinguish resolved and unresolved cases. Prior tests integrate two-tip birth–death densities, including critical and subcritical cases, and distinguish PDA from Yule/coalescent shape frequencies. Constraint tests verify topology probabilities, reject invalid parent graphs and resolve a 4,000-tip polytomy. Mapped comparisons retain all gene copies and report absent-species coverage. These small exact and distribution checks do not establish performance on large genomic data. Dense regression, enumeration-based triplet/quartet comparisons and finite uniformisation limits are documented in the [comparative guide](traits.md). Autotools passes all 36 suites; its distribution check builds, tests, installs, uninstalls and cleans the release archive successfully. See [sampling assumptions](priors.md#tree-priors) for prior conditioning and numerical sequence limits.

### Three-library branch, 21 November 2026

The current source passes all 33 regression suites in strict C17 static and shared builds and an AddressSanitizer/UndefinedBehaviourSanitizer build. Leak detection is disabled because LeakSanitizer cannot operate under the environment's tracing. The general-phylogenetics-only shared configuration passes 25 suites without linking either upper library. The existing likelihood, parsimony, PCM and ASR tests remain in that lower-only configuration. The installed 61 public headers pass 128 standalone/repeated/combined C17/C++17 checks. Installed and relocated CMake/pkg-config clients exercise each component for static, shared and lower-only installations. Dynamic-symbol inspection confirms that gene/species adapters and LCA reconciliation are absent from the lower library. Autotools full and lower-only checks pass 33 and 25 suites respectively. A distribution check passes installation, uninstall and cleanup checks; the archive was subsequently refreshed with the final unrooted NNI addition, which passes the current static/shared/sanitised suites. New mathematical tests include analytic finite-history DTL partitions, dated transfer restrictions, independently reconstructed root mappings, quartet resolution counts, paralog quartet classes, normalised conditional-clade distributions and sampling of unseen amalgamations. Unequal-size tanglegram tests compare the optimum for every simple link subset between two- and three-tip stars with independent permutation enumeration. These checks establish the tested contracts, not large-data speed or equivalence to a continuous-time DTL model or the full ASTRAL search. See [Comparison and inference interfaces](gene_species.md#paralogy-aware-quartet-objective) for precise model boundaries.

### Downstream trait API update, 7 November 2026

The update prompted by branchtraits passes 26/26 suites in both a strict static Debug ASan/UBSan build and a strict shared Release build with all three codecs. All 5 unchanged branchtraits suites pass against the updated checkout, including CLI/Python and C example integration. Builds and fixtures stay inside curupixa's `build/` directory.

The 51 installed public headers pass 108 standalone/repeated/combined-order C17/C++17 checks; their local include graph is acyclic. Private kernel headers remain uninstalled. The complete trait example compiles and runs as both C17 and C++17 against the installed shared package. Autotools bootstrap, strict build/check, installation and XZ-enabled distribution checks pass all 26 suites too.

New scientific tests exhaustively enumerate discrete node-state assignments and global parsimony optima on tiny trees. Independent dense Gaussian covariance/precision calculations check Brownian likelihood and every ancestral mean/variance; PIC includes hand-calculated contrasts. Zero/missing/signed lengths, unknown/soft observations, directed costs, polytomies, unary nodes, ties, one-state and 70-state alphabets, snapshot destruction and concurrent workers are covered.

Rooting tests check stable IDs/labels/taxa and all pairwise tip distances, and inject every transaction allocation failure. Annotated star-tree tests at 1,000/2,000/4,000 tips prove cached appends avoid validator allocations even with label/length changes. The static linker-wrapped rate test records 0 allocations, 0 mappings and 0 validations for 100 warmed prepared calls, versus 1,000/100/100 for ordinary calls. The default unstripped shared object measures 381,760 bytes; immediate measured residency remains 120 KiB. Tree-only clients have identical linked code/data sizes with individual and umbrella headers and omit the new ASR/PCM modules.

No MPI multi-rank runtime, cross-platform run or leak-check coverage is claimed. ASan uses `detect_leaks=0` because the execution environment wraps processes with ptrace. See [the observation-by-observation guide](traits.md) and [footprint measurements](developer.md#headers-and-memory-footprint).

### Earlier migration/build validation

Validated on 6–7 November 2026 with GCC 13.3.0, CMake 3.28.3 and Python 3.12.8 on Linux. All generated builds, test fixtures and temporary consumers stayed inside this checkout's `build/` directory.

### Build and regression matrix

| Configuration | Result |
| --- | --- |
| Static Release, optional dependencies disabled (6 November) | 19/19 CTest suites passed; current source also builds without optional dependencies. |
| Static Release, zlib 1.3, bzip2 1.0.8 and liblzma 5.4.5 enabled | 19/19 suites passed. |
| Shared Release, all three codecs enabled, strict warnings (7 November) | 21/21 suites passed. |
| Debug, optional codecs disabled, `-Wall -Wextra -Wpedantic -Werror`, AddressSanitizer and UndefinedBehaviourSanitizer (7 November) | 21/21 suites passed. Earlier all-codec sanitised run passed the then-current 19 suites. |
| OpenMP 4.5, Release, all codecs enabled | 19/19 suites passed. |
| Autotools, all codecs, OpenMP and strict warnings (7 November) | 21/21 `make check` suites passed; bootstrap, install and XZ-enabled `make distcheck` passed. |
| CMake build from the Autotools release tarball, XZ enabled (7 November) | 21/21 suites passed. |

The suites cover containers, trees, runtime ownership/threading, statistics, probability functions, hashing, suffix indexing, topology operations/construction/collections, alignment patterns and distances, compression, GFF3, parsimony/reconciliation, minimisation, SVD, clustering, assignment/edit/split distances, analytic substitution models, generic character data and phylogenetic likelihoods. Scientific regressions include probability tails and quantile support, BioNJ branch distances, OPTICS border points, weighted parsimony overflow, mapped multi-copy splits and scaled matrix reconstruction. Parser tests cover malformed input, quotes/comments, deep trees, large polytomies, locale-independent decimal scores and compressed-stream integrity. Cladistic regressions compare RF and assignment costs with independent implementations, test one-pair assignments, polytomies, repeated copies, word boundaries and workspace reuse. A legacy genefam-dist driver and curupixa agreed on every RF and non-degenerate h-distance for 160 seeded binary-tree pairs; documented one-pair corrections and heuristic tie differences appear in the [distance guide](gene_species.md#mapped-tree-distances). All-root reconciliation tests rebuild every edge-rooted gene tree independently and compare duplication/full-loss scores with the existing rooted reconciler, and represented-loss/extra-lineage scores with independently pruned species trees. Cases include unequal species depths, absent species, repeated gene copies, one-tip inputs and unsupported polytomies. Ancestry snapshots match parent-walk LCA for all node pairs in the test tree and remain usable after destroying that tree.

New model tests compare analytic kernels against independently constructed generators, uniformisation exponentials and pivoted resolvents. Likelihood tests enumerate complete small-tree state assignments independently of pruning, check fixed and sitewise exponential modes, artificial-root semantics, partial vectors, and deep-tree log-space stability. Generic character/parsimony tests cover more than 64 states, custom costs, ambiguous observations, overflow and concurrent workers sharing immutable inputs. XZ now passes the same codec tests as gzip/bzip2: concatenated members, empty streams, mixed line/block reads, truncation, trailing garbage and payload corruption. XZ-specific tests also cover valid four-byte padding between/after streams. Cross-API read/write checks with Python's gzip, bz2 and lzma modules passed for a 1,000,003-byte input. The sanitised run used `ASAN_OPTIONS=detect_leaks=0`: LeakSanitizer cannot operate under the execution environment's ptrace wrapper. Address/undefined-behaviour checks ran; this run does not establish leak-check coverage.

### Consumer and package checks

- Fresh installed static/shared libraries linked and ran from separate C and C++ consumer projects. The new gene/species example compiled and ran as C17 and C++17 against both installed variants.
- All 49 installed headers compiled independently and repeatedly as C17 and C++17 with strict warnings; combined forward/reverse/shuffled orders also passed (104 compilation checks). Both source and installed header dependency graphs were acyclic. Private runtime, constant and substitution-model headers were absent from the installed API.
- The public discrete-character example compiled and ran against freshly installed static/shared CMake packages as both C17 and C++17, including fixed/sitewise likelihood and the same-data parsimony interface.
- A Python `ctypes` smoke test evaluated binary likelihood and parsimony and destroyed all objects. The fixed example returned log likelihood `-5.3920926373562` and parsimony score `3`.
- Installed OpenMP-built static/shared packages worked from C++-only CMake projects with OpenMP discovery disabled. An installed all-codec shared consumer also worked with codec package discovery disabled; codec development headers remain private build requirements.
- A parent project built and ran through `add_subdirectory()` and `curupixa::curupixa`, with curupixa tests and installation disabled by default.
- CMake and pkg-config consumers worked with an overridden installation prefix. pkg-config also worked after moving a prefix with a nested relative library directory, and with a separately configured absolute library directory.
- The default shared object measured 345,624 bytes on disk and 120 KiB resident immediately after loading in the measured process. Static tree-only clients had identical text/data/bss sizes with narrow and umbrella includes, and no likelihood/reconciliation/SPR/SVD/GFF3 symbols; see [memory measurements](developer.md#headers-and-memory-footprint).
- `git diff --check` passed. New required CMake templates are visible to Git; generated build products remain ignored.

### Reproduce the default checks

From the checkout root:
```sh
cmake -S . -B build/cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build/cmake --parallel
(cd build/cmake && ctest --output-on-failure)
```
The parenthesised CTest invocation also works with the declared CMake 3.16 minimum. Separate build directories preserve other configurations. Optional feature switches and installation instructions appear in the developer README.

### Limits of this validation

Autoconf 2.71, Automake 1.16.5, Libtool 2.4.7 and liblzma 5.4.5 were available for this update. Autotools bootstrapping and distribution checks ran in an isolated source snapshot inside `build/`, so generated scripts did not modify the working source checkout. The strict Autotools check also exposed and corrected a maths-library probe: the real `sqrt` prototype and a volatile function pointer now avoid builtin declaration warnings and optimiser elimination when the caller enables `-Werror`. CMake remains the primary route for recursive developer clones; see the [build-system decision](build-systems.md). Optional codecs remain disabled by default. No system packages were installed. This run did not test an MPI application across ranks, macOS, Windows, another compiler architecture or a cross-compiled runtime. Threaded tests exercised arbitrary POSIX worker threads and explicit streams. The library itself introduces no MPI runtime dependency. Algorithmic limits and remaining biomcmc-lib functionality are recorded separately in the [migration inventory](developer.md#migration-coverage).

### Logical rootedness and tree distributions (0.3.0)

All 59 CTest suites passed in Release shared and static builds and in a Debug AddressSanitizer/UndefinedBehaviourSanitizer build. ThreadSanitizer passed runtime, concurrent likelihood/mapping, tree representatives and shared-distribution sampling. The numerical-only build passed its four suites; a phylogenetics-only build also passed its configured suites. Installed headers passed 186 standalone, repeated and combined C17/C++17 checks. Installed C/C++ consumers and the Python example ran successfully.

New regressions check default unrooted metadata, explicit annotations, cloning, collection consistency, revision invalidation and undo restoration. Independent reviews covered biological-root requirements separately from storage traversal and retained the two-pass unrooted reconciliation. Point-summary tests include unsampled HIPSTR and quartet improvements, alternative storage roots, entry-order changes, multiple 64-bit words, tiny weights and explicit search limits. Binary MAST/KAST dynamic programmes matched exhaustive subset searches in 60 built-in five-tip cases and 160 independent six/seven-tip collections, including alternate unrooted storage orientations and every returned witness. Empirical and CCP sampling tests compare the matching evaluators, preserve topology masses across duplicates, and reproduce serial results with four concurrent workers sharing immutable distributions.

These checks establish the stated contracts on the tested inputs; they do not establish global quartet-search optimality, unrestricted common-root optimality, or exhaustive MAPminer results when heuristic search is selected. Multifurcating agreement searches retain explicit finite budgets. See the individual public headers, rootedness audits and TODO register for the remaining limits.

### Rooted input default (0.3.1)

All 59 suites passed again in Release shared/static builds and under AddressSanitizer/UndefinedBehaviourSanitizer, with leak detection disabled for this tracing environment. Five ThreadSanitizer suites passed: rootedness, representatives, treespace sampling, runtime and concurrency. All 90 installed headers passed 186 standalone/repeated/combined C17/C++17 checks. Separate installed C17 and C++17 consumers exercised the default rooted trifurcation, warning callback, logical unrooting and reader-policy API; the Python example ran against the fresh installation.

Parser regressions cover binary and multifurcating rooted defaults, explicit rooted/unrooted annotations, comments and quoted labels, conflicting declarations, NEXUS TREE/UTREE, streaming across the 4,096-byte buffer, file round trips, empty input and transactional append failures. Logical unrooting retains connectivity, labels, lengths and IDs while invalidating metadata-dependent analyses. NJ/BioNJ tests check unrooted output for ordinary and degenerate inputs; rooted-only rejection tests now declare unrooted fixtures explicitly. A second source audit checked constructors, clone/derived metadata, shared root guards and default dispatch. Module-map and complete dependency-graph freshness checks passed.

### Native tree-pair benchmark

The optional [benchmark report](https://github.com/leomrtns/curupixa/blob/main/benchmarks/tree-pairs-2026-12-21/REPORT.md) records five Release repetitions for 50/500-tip construction, traversal, 1,000 controlled SPR moves, RF, approximate dSPR and two-pass reconciliation, plus a matched LTO control and separate allocator/gprof runs. All 292 paired RF values and all 292 paired reconciliation minima agree. Completed dSPR inputs retain their individual score differences; 500-tip independent curupixa comparisons exceeding the 20-second process budget are recorded as censored, with no invented distance. Initial unoptimised development pilots are excluded. No production library implementation was changed by this experiment.

## Documentation consolidation and measured optimisation

The generated `docs/headers` copies, module-map annotations/tool and mandatory navigation/graph freshness checks were removed. Public headers remain the API reference. Four component guides replace the scattered scientific pages; this historical record retains earlier licence/validation findings. The entry pages show the dependency hierarchy, and the full C/H include graph is optional build-directory output. There is one concise root AGENTS.md.

All 59 suites passed in shared/static and ASan/UBSan builds for the retained dSPR batching, patristic matrix merging and no-storage LCA shortcut. The installed 90 headers passed 186 C17/C++17 checks. Differential checks preserved scores/pruning traces on 900 tree pairs and 4,800 packed comparisons. Raw timing, allocation and ablation records are saved with the [benchmark](https://github.com/leomrtns/curupixa/blob/main/benchmarks/tree-pairs-2026-12-21/REPORT.md#retained-optimisation-trials). The height-bounded LCA loop was rejected; independent 500-tip dSPR remains censored by the measurement budget.

## Documentation and API review for 0.4.0

The component guides were compared with the non-generated scientific guides in revision `ede4b67`. DOI references, displayed mathematical definitions and method/provenance descriptions were checked; changed paragraphs were reviewed for superseded API details, moved explanations and actual omissions. The review restored the root-polytomy resolution-count explanation, expanded collection/rooting contracts, corrected the NNI guide against its actual dispatch, and added concrete API entry points for utility headers that previously had only generic prose. Original source/permission references remain itemised in `references.md`; benchmark artifacts retain their measured revisions and names.

### Archived build verification text

The pre-review build guide recorded the following environment and release checks. These statements describe that historical run, not the current machine:

Autoconf 2.71, Automake 1.16.5, Libtool 2.4.7 and liblzma 5.4.5 are available in the current environment. Bootstrapping, out-of-source configuration, compilation, tests, installation and `make distcheck` all succeeded with gzip, bzip2 and XZ enabled. Bootstrapping ran in an isolated source snapshot below `build/`, preserving the working checkout's generated files. The resulting source-release tarball also configured, compiled and passed all 19 suites through CMake with XZ enabled, checking that the archive includes the CMake templates, private headers and new character-analysis sources. CMake all-codec Release and strict AddressSanitizer/UndefinedBehaviourSanitizer builds passed the regression suites. Codec tests cover round trips, concatenated members, empty streams, mixed line/block reads, truncation, trailing garbage and payload corruption. Independent read/write interoperability checks with Python's gzip, bz2 and lzma interfaces passed for a 1,000,003-byte input. See the [validation report](#local-validation) for the full implementation test matrix and remaining platform limits.

## Retired generators and mixers

### Variants removed pending permission

The following implementations have been removed because their original permission could not be established from the cited publications. No third-party GPL derivation was established for these snippets; absence of an explicit grant was sufficient to exclude them from the permissive release.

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

Removed integer functions are `crpx_hashint_rrmixer64`, `crpx_hashint_nasam64`, `crpx_hashint_moremur64` and `crpx_hashint_entropy`. Removed generator functions are `crpx_rng_rrmixer_seed64` and `crpx_rng_moremur_seed64`. Context generator IDs 2 (Moremur) and 13 (RRMixer) now return `CRPX_ERROR_INVALID_ARGUMENT`; previously retired ID 19 remains invalid. No replacement algorithm silently takes their names or IDs. Existing clients using these functions must select an explicitly named retained alternative and rebuild.
