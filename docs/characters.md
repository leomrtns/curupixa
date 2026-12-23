# Discrete character models

[Capability map](README.md) · [Phylogenetics](phylogenetics.md) · Include `<curupixa/phylogenetics.h>` and link `curupixa::phylogenetics`.

Start with names and a site-by-taxon matrix. Use one analysis object to score it under several models. For the state of an internal node, see [ancestral reconstruction](traits.md).

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Build observations](#constructing-data) | [character_data.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_data.h), [alignment.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/alignment.h) | `crpx_character_data_from_states()`, `crpx_character_data_from_alignment_dna()` |
| [Score characters](#one-analysis-workspace-per-worker) | [character_analysis.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_analysis.h) | `crpx_character_analysis_new()`, `crpx_character_analysis_likelihood()` |
| [HKY and F81](#models-and-statistical-assumptions) · [GTR and rates](#general-four-state-generators) | [substitution_model.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/substitution_model.h) | `crpx_substitution_model_hky()`, `crpx_substitution_model_gtr()` |
| [Score parsimony](#parsimony-models) | [character_analysis.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/character_analysis.h), [parsimony.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/parsimony.h) | `crpx_character_analysis_parsimony()`, `crpx_parsimony_score()` |
| [Evaluate repeatedly](#repeated-evaluation-and-reconstruction) | [likelihood.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood.h) | `crpx_likelihood_binding_new()`, `crpx_likelihood_evaluate_prepared()` |
| [Incremental evaluation](moves.md#accepted-and-trial-likelihoods) | [likelihood_session.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/likelihood_session.h) | `crpx_likelihood_session_evaluate()` |

## Likelihood and parsimony

For a tree with tips A, B and C and complete non-negative lengths, this function scores one binary site. Its states are ordered by the `names` array. The [complete example](https://github.com/leomrtns/curupixa/blob/main/examples/discrete_characters.c) compares three branch models and parsimony.

```c
#include <curupixa/phylogenetics.h>

crpx_status score_site (const crpx_tree *tree, double *log_likelihood)
{
  const char *names[] = {"A", "B", "C"};
  const uint8_t states[] = {0, 0, 1};
  crpx_character_data *data = NULL;
  crpx_substitution_model *model = NULL;
  crpx_character_analysis *worker = NULL;
  /* Three taxa, one site, unit weight and no pattern compression. */
  crpx_status status = crpx_character_data_from_binary (names, 3, 1, states, NULL, false, &data);
  if (status == CRPX_OK) status = crpx_substitution_model_poisson (2, &model);
  if (status == CRPX_OK) status = crpx_character_analysis_new (&worker);
  /* NULL options select the lengths on the tree. */
  if (status == CRPX_OK)
    status = crpx_character_analysis_likelihood (tree, data, model, NULL, worker, log_likelihood);
  crpx_character_analysis_free (worker);
  crpx_substitution_model_free (model);
  crpx_character_data_free (data);
  return status;
}
```

### Constructing data

Names are unique, nonempty taxon names. Tree leaves must match these names exactly, independently of their node IDs or ordering. Constructors copy input arrays and return an opaque owned object; constructor failure sets its output pointer to `NULL`. The tree, data, model and analysis workspace have separate destructors.

Use `crpx_character_data_from_states()` for arbitrary discrete state indices `0..states-1`, with `SIZE_MAX` for an unknown observation. `crpx_character_data_from_binary()` accepts `0`, `1` and `UINT8_MAX` for unknown. `crpx_character_data_from_masks()` accepts nonzero sets of allowed states for up to 64 states; the low bit denotes state zero. `crpx_character_data_from_tip_likelihoods()` accepts nonnegative finite observation weights for any positive state count, including counts above 64. At least one state per taxon/site must have positive weight. `crpx_character_data_from_alignment_dna()` converts an existing DNA alignment and preserves IUPAC ambiguities.

State and mask inputs have site-major layout `[site][taxon]`. General observation-weight inputs have layout `[site][taxon][state]`. An unknown observation has weight one for every state. These are likelihood weights for the observation conditional on the true state; normalising an ambiguous observation to sum to one changes its likelihood by a constant and is unnecessary.

Optional compaction combines exactly equal columns and sums their nonnegative integer site weights with overflow checks. Pattern values use `[pattern][taxon][state]` layout. Read `crpx_character_data_patterns()` for the compressed count. `crpx_character_data_pattern_data()`, `crpx_character_data_pattern_weights()` and `crpx_character_data_site_patterns()` return borrowed arrays of values, weights and original-site-to-pattern indices. Their lifetimes end when the object is freed. Zero site weights are permitted. Empty alignments with zero sites evaluate to zero total log likelihood or parsimony score after taxon/model validation.

Use `crpx_character_data_find_taxon()` to get a data index by name and `crpx_character_data_name()` for the reverse lookup. `crpx_character_data_map_tips()` fills one node ID per taxon in data order. Allocate `crpx_character_data_taxa()` entries. Use `crpx_character_data_sites()` for the input column count and `crpx_character_data_total_weight()` for the sum of site weights.

Dense pattern storage costs $O(PNS)$ doubles for $P$ patterns, $N$ taxa and $S$ states. Construction can temporarily reserve space for every input column before shrinking to the distinct patterns. Large alphabets therefore have an explicit data-memory cost; the tree backbone remains independent of the alphabet.

### One analysis workspace per worker

Create an unbound `crpx_character_analysis`, then call `crpx_character_analysis_likelihood()` or `crpx_character_analysis_parsimony()`. Each call validates the taxon mapping. No input ownership transfers to the workspace, and it retains no borrowed input references between calls. Immutable data/models and a read-only tree can be shared across workers with separate analysis workspaces. Mutating or freeing a shared tree requires application-level synchronisation.

The likelihood method accepts an immutable substitution model and branch options. NULL branch options use each non-root node's stored incoming-edge length. The numerical likelihood workspace is available through a borrowed accessor for per-pattern log likelihoods and scaled partial-vector inspection. Refreshing an evaluation invalidates previous borrowed numerical views.

The branch options also support analytically averaging individual transition matrices under exponential length priors. This is a sitewise model: it averages each transition independently for each site. It differs from integrating the complete alignment likelihood with one random branch length shared across all sites. A sitewise calculation has the form
$$
\sum_p w_p\log\left[\sum_{\text{ancestral states}}\pi_{\text{root}}\prod_e\mathbb E_{t_e}\{P_e(t_e)\}\right].
$$
The model/likelihood headers specify parameter units, root treatment and explicit per-edge options. A caller should choose that statistical interpretation deliberately before using the exponential mode as a score for a tree without fixed lengths.

`crpx_likelihood_options_init()` sets fixed-length defaults. Set `branch_mode=CRPX_BRANCH_SITEWISE_EXPONENTIAL` and `mean_branch_length` to average each supplied edge with the same exponential mean. Alternatively, `edge_values` gives one nonnegative value per node: fixed lengths or exponential means according to the selected mode. The root entry is ignored.

An artificial binary root splits one unrooted edge into two supplied edges. For fixed lengths their sum determines the transition along that edge. With independent exponential priors, those two edge lengths instead sum to a different prior from one exponential length. Set `collapse_binary_root=true` and provide `root_edge_value` to treat the two root-child edges as one kernel with the supplied length or prior mean; this requires exactly two root children. Their original two edge parameters are then ignored. Other degree-two vertices remain explicit edges. The example shows both prior choices so the score's statistical meaning is visible in downstream code.

Likelihood work uses logs and per-node scales. `crpx_likelihood_workspace_log_partial()` provides normalised log partials and a log scale; adding that scale recovers their unnormalised logs. The ordinary partial accessor exponentiates into a borrowed scratch vector and can underflow very small state contributions. Workspaces retain their largest allocated capacity for reuse; free and recreate a workspace to release earlier large allocations. Retaining every partial costs $O(PVS)$ doubles for $V$ nodes; `retain_partials=false` reuses $O(VS)$ working storage and disables partial queries, while retaining per-pattern log likelihoods.

### Parsimony models

NULL change costs with a zero cost count selects unordered, equal-cost Sankoff parsimony. A change costs one and an unchanged state costs zero. Hard polytomies and unary nodes are handled directly. The implementation takes $O(EPS)$ work for $E$ edges and $P$ patterns, with $S$ states; it uses the minimum child cost to avoid an extra state loop.

For general Sankoff costs, provide a row-major matrix `cost[parent_state][child_state]` containing finite nonnegative entries and a zero diagonal. Directed/asymmetric costs are supported, so changing the root can change the result. This mode takes $O(EPS^2)$ work. Parsimony treats each positive observation weight as an allowed state and ignores its magnitude; use an explicit cost matrix to represent unequal change costs.

The returned total uses pattern weights; the per-pattern score accessor returns unweighted scores. Unit-cost totals are checked exactly up to $2^{53}$, the range of consecutive integers in `double`; larger totals return `CRPX_ERROR_OVERFLOW`. General floating-point costs use checked floating-point accumulation. Scalar outputs remain unchanged on failure, and a failed parsimony call clears the pattern-score view.

`parsimony.h` remains available for the existing compact 64-state-mask API. The analysis wrapper shares the arbitrary-state data representation with likelihood and provides the additional cost-matrix interface.

| Header | Entry points | Behaviour |
| --- | --- | --- |
| [parsimony.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/parsimony.h) | `crpx_parsimony_workspace_new()`, `crpx_parsimony_score()` and `crpx_parsimony_score_alignment()` | Equal-cost unordered Sankoff scoring for 1–64 states, ambiguity masks and hard polytomies. Pattern-major masks and optional weights give checked weighted totals and optional unweighted pattern scores. One mutable worker buffer per concurrent call; unit costs are root invariant. |

### Likelihood and reconstruction

`likelihood.c` checks rootedness in the shared evaluator and in incremental session kernel preparation. A logically unrooted tree is accepted for marginal pruning only when `crpx_substitution_model_is_reversible()` confirms detailed balance with the model's actual root frequencies. Analytic Poisson/F81/HKY models satisfy this property; a general `rates4` or dependent binary-pair model must pass the numerical balance test. This is the pulley principle of Felsenstein (1981), doi:10.1007/BF01734359. Symmetry of selected rate parameters alone is insufficient if the supplied root frequencies are not stationary.

Fixed edge transitions obey the semigroup property, so insertion of an artificial binary storage root does not change the likelihood when its two lengths sum to the original edge length. Integrating the two lengths independently under sitewise exponential distributions does not have that property. On a logically unrooted tree with a binary storage root, `CRPX_BRANCH_SITEWISE_EXPONENTIAL` therefore requires the existing `collapse_binary_root` option and an explicit combined `root_edge_value`. Other degree-two vertices remain explicit model edges, as documented in `likelihood.h`.

`reconstruction.c` obtains marginal node-state probabilities through the same guarded likelihood evaluator. Those probabilities may describe internal vertices of an unrooted tree under a reversible stationary model; calling them biological ancestors still requires external rooting information. Joint ancestral maximum-likelihood states require explicit rootedness because maximising an extra artificial root state differs from marginalising it. Prepared likelihood bindings preserve rootedness by cloning the tree. Sessions recheck the live tree and model rather than caching an unchecked interpretation.

`character_analysis.c` delegates likelihood to the same evaluator. Its unordered unit-cost parsimony, `parsimony.c`, and ordered parsimony in `reconstruction.c` are root invariant. A custom cost matrix on an unrooted tree must be symmetric and satisfy the triangle inequality. Symmetry makes reversal harmless; the triangle inequality makes insertion/suppression of an artificial root harmless. Directed or non-metric matrices require explicit rootedness. The shared check is in `parsimony_internal.h`; the transformation kernels themselves remain private.

### Repeated evaluation and reconstruction

Use `crpx_likelihood_workspace_new()` to prepare numerical storage. For one evaluation call `crpx_likelihood_evaluate()`. For repeated changes to a fixed tree's parameters, prepare a binding. For trial topologies, consider [sessions](moves.md#accepted-and-trial-likelihoods).

The separate [reconstruction module](traits.md#discrete-ancestral-reconstruction) supplies full-data marginal ASR and coherent/global-state parsimony reconstructions without adding work to score-only calls. [Continuous traits](traits.md#continuous-traits) provide linear-memory PIC and Brownian fitting with optional ancestral marginals. The [trait example](https://github.com/leomrtns/curupixa/blob/main/examples/trait_analysis.c) composes these interfaces.

Construct `crpx_likelihood_binding_new(tree,data,&binding)` once, then call `crpx_likelihood_evaluate_prepared(binding,model,&options,workspace,&score)`. The binding owns a tree snapshot and retains one reference to immutable data. You may release the original tree and your data reference. Rebuild the binding to adopt edits. Release it with `crpx_likelihood_binding_free()` and the worker with `crpx_likelihood_workspace_free()`.

A binding can be shared read-only by workers with independent numerical workspaces. After warm-up for fixed dimensions and retention mode, rate-only evaluations require no mapping, structural validation, traversal construction or capacity allocations. Models and edge arrays are read afresh on every evaluation, so interleaving models/bindings cannot reuse stale parameters. `crpx_likelihood_workspace_clear()` explicitly releases retained capacity; the storage-size getter includes that capacity and excludes allocator overhead.

## Likelihood design

The current implementation uses the mathematical models in biomcmc-recomb and guenomu with new ownership, arbitrary-state data and recoverable errors. The [reference audit](#likelihood-reference-audit) identifies the original formulas and assumptions; the [developer guide](#likelihood-and-parsimony) gives the public calling interface and a complete binary example.

### Models and statistical assumptions

Poisson/equal-rates and F81 support arbitrary positive state counts; HKY supports DNA in A,C,G,T order. The stationary mean substitution rate is one, except for the constant one-state process. Frequency weights must be positive and finite. Constructors normalise them with checked arithmetic. Fixed transition matrices use analytic exponential decays; the sitewise exponential-prior mode replaces each decay by its analytic Laplace transform. No numerical eigensystem is used.

The exponential parameter is a mean length in expected substitutions per site. Integration is independent per supplied edge and per site. Integer pattern weights remain exact repetitions of that sitewise model. An alignment-wide integral with one length per edge shared by all sites defines a different statistical model and is not implemented by averaging transition matrices.

Fixed mode uses each edge's own tree length or an explicit per-node override. Sitewise mode accepts distinct edge means or a common mean without adding branch lengths to the tree. The stem above the root is ignored. An explicit binary-root collapse parameter chooses one process for the edge divided by an artificial root; otherwise both supplied child edges retain their own processes. Other degree-two vertices remain explicit. No topology is modified during scoring.

### General four-state generators

For DNA, choose `crpx_substitution_model_hky()` for a transition/transversion multiplier or `crpx_substitution_model_gtr()` for general time-reversible (GTR) substitution. For arbitrary state counts use `crpx_substitution_model_poisson()` for equal rates or `crpx_substitution_model_f81()` for unequal stationary frequencies. Release all these models with `crpx_substitution_model_free()`.

`crpx_substitution_model_gtr()` takes four base frequencies and six positive exchangeabilities in AC, AG, AT, CG, CT, GT order. The mean exit rate at stationarity is one. `crpx_substitution_model_rates4()` retains the scale of the supplied matrix, so branch lengths must use its time unit. `crpx_substitution_model_generator()` retrieves the generator. `crpx_substitution_model_transition()` forms a transition matrix and `crpx_substitution_model_apply()` applies a transition to a vector.

`crpx_substitution_model_rates4()` adds supplied, potentially non-reversible generators and an explicit root distribution. Uniformisation with scaling and squaring computes fixed-length transitions; a four-by-four resolvent computes sitewise exponential integration. The analytic model paths above retain their specialised kernels. Joint reconstruction switches the same pruning traversal to max-product; marginal ASR and conditional sampling reuse its prepared kernels. See [comparative methods](traits.md) for reconstruction and correlated binary-trait models.

`crpx_substitution_model_rates4()` accepts a four-state rate generator and a root distribution. Rows of the generator must sum to zero; off-diagonal rates are nonnegative. It need not be reversible. `crpx_substitution_model_binary_pair()` builds the four states 00,01,10,11 with eight conditional single-bit transition rates. Equal rates for a character across the other character's states give an independent model. Evaluating such models uses the ordinary likelihood interface; fitting parameters or comparing models belongs to your program.

### Workspaces and partials

Character data and substitution models are immutable and separately owned. A numerical workspace borrows no tree, data or model after returning. Re-evaluating validates the leaf-name mapping and rebuilds analytic edge kernels, traversal and downward partials. This conservative full refresh prevents stale model/length/topology caches. Independent workers can share read-only inputs while retaining separate workspaces; MPI communication and work partitioning belong to the application.

Likelihood calculation uses log-space conditional vectors. Every child is incorporated with log-sum-exp; per-node normalisation and scales bound the stored vectors. Impossible data return negative infinity with a successful status. Zero-weight patterns contribute nothing. Scalar outputs remain unchanged on error, and failed calls invalidate cached views. Getters expose per-pattern logs, normalised downward log partials and corresponding scales. Ordinary partials use a separate exponentiated scratch vector whose tiny components can underflow; the log accessor preserves those contributions.

Retaining all partials uses $O(PVS)$ doubles for patterns $P$, nodes $V$ and states $S$. Streaming reuses $O(VS)$ working storage, retains $O(P)$ pattern logs and disables node-partial getters. Input pattern storage separately uses $O(PNS)$ doubles for taxa $N$. The current data representation prioritises an explicit common interface; sparse-tip encodings can be added later without changing the tree backbone.

Poisson/F81 projection uses a stationary weighted sum and one state-wise combination, giving $O(PES)$ work for $E$ edges. HKY uses a cached four-state log transition per edge. Kernels are prepared once per evaluation, rather than per pattern. Tiny-time HKY series avoid cancellation at low transition rates; the integrated kernel uses positive algebra. Extended-range intermediates retain sub-double transitions on the tested Linux platform. Extremely ill-conditioned HKY inputs on platforms without a wider `long double` range can return a recoverable overflow status; no such runtime was tested here.

### Parsimony through the same interface

The common analysis wrapper consumes the same names, patterns, ambiguity and site weights for likelihood and Sankoff parsimony. Equal change costs use $O(PES)$ work; a general directed state-cost matrix uses $O(PES^2)$. Parsimony interprets positive tip observation weights as allowed states, ignoring their magnitude. Branch lengths and likelihood models do not affect parsimony. The existing compact mask-based parsimony API remains available independently.

### Validation

Tests compare pruning with complete state enumeration, model matrices with independent generator uniformisation and resolvent inversion, and compressed with expanded weights. They cover binary and larger alphabets, polytomies, zero/short/long branches, single root-edge semantics, huge state-likelihood ratios, concurrent worker-local workspaces and failure outputs. The [validation report](history.md#local-validation) records build and codec checks.

### Example and concurrency validation

Build [discrete_characters.c](https://github.com/leomrtns/curupixa/blob/main/examples/discrete_characters.c) with the installed target in your CMake project.

```cmake
find_package(curupixa CONFIG REQUIRED)
add_executable(discrete_example /path/to/curupixa/examples/discrete_characters.c)
target_link_libraries(discrete_example PRIVATE curupixa::phylogenetics)
```

The example reports fixed-length log likelihood `-5.39209264`, sitewise exponential log likelihood `-6.49189976`, collapsed-root sitewise log likelihood `-7.68647685` and parsimony `3`. Its three likelihood scores use different explicit branch assumptions.

The character-analysis regression suite also runs four POSIX workers against the same read-only tree, data and model, with one analysis workspace per worker. Each worker repeats fixed-length likelihood, streaming sitewise likelihood and parsimony 100 times and compares the results with independently calculated serial scores. AddressSanitizer and UndefinedBehaviourSanitizer cover memory errors and undefined behaviour in this test. Detecting thread races requires separate checks.

The regression suites include allocation-free repeated likelihood evaluation (100 warmed calls: zero allocations/maps/validations, versus 1,000/100/100 for the ordinary interface in the instrumented static test), snapshot destruction/interleaving/thread tests, exhaustive discrete-state enumeration, independent Gaussian covariance/precision checks, pairwise-distance invariance under root changes, allocator failures and wide-tree construction. Installed headers are checked separately as C17 and C++17. Existing branchtraits regressions run against the updated library without changing branchtraits source.

## Likelihood reference audit

The local biomcmc-recomb and guenomu implementations both calculate an HKY transition averaged over an exponential branch-length distribution, then use pruning and weighted site-pattern log likelihoods. Guenomu adds scaling and equal-weight site categories. Curupixa uses these mathematical ideas with explicit immutable models, separate worker-owned workspaces and recoverable errors.

### Sources and implemented assumptions

| Local reference | Relevant code |
| --- | --- |
| `../biomcmc-recomb/src/likelihood.c:46–80` | HKY normalisation, analytic decay rates and exponential-averaged transitions. |
| `../biomcmc-recomb/src/likelihood.c:94–134` | Pruning and weighted site likelihoods using the same averaged matrix on each edge. |
| `../biomcmc-recomb/src/update_chain_params.c:156–179` | Proposed segment mean branch length updates the transition matrix; individual edge lengths are absent from this calculation. |
| `../guenomu/lib/phylogeny.c:285–304` | Empirical frequencies, discrete gamma category means and initial averaged matrices. |
| `../guenomu/lib/phylogeny.c:332–378` | Closed-form HKY projectors, decay rates and exponential averaging. |
| `../guenomu/lib/likelihood.c:64–134` | Per-pattern/category scaling, root-edge evaluation and log-space category averaging. |
| `../guenomu/src/main.c:168` | The importance-sampling path selects the constant likelihood implementation. |
| `../guenomu/src/test/main_likelihood.c:31–47` | The standalone test invokes the actual likelihood engine. |

The model in [Martins, Leal and Kishino (2008), DOI 10.1371/journal.pone.0002651](https://pmc.ncbi.nlm.nih.gov/articles/PMC2440540/) explicitly assumes independent branch lengths across edges and alignment positions, conditional on the segment's mean. This supports the sitewise interpretation of the executable reference code. Guenomu's category mixture makes the mean vary between site categories; its matrices still integrate exponential branches within each category.

### Transition model and units

Use A,C,G,T state order, stationary frequencies $\pi$, $\pi_R=\pi_A+\pi_G$ and $\pi_Y=\pi_C+\pi_T$. For HKY, the unnormalised off-diagonal generator entries are $q_{ij}=\pi_j\kappa$ for A↔G or C↔T, and $q_{ij}=\pi_j$ otherwise. Divide by
$$
D=2\left[\kappa(\pi_A\pi_G+\pi_C\pi_T)+\pi_R\pi_Y\right]
$$
and set each diagonal to the negative row sum. This gives stationary mean substitution rate one, so fixed lengths and exponential means use expected substitutions per site. The positive analytic decay rates are $0$, $1/D$, $(\kappa\pi_R+\pi_Y)/D$ and $(\kappa\pi_Y+\pi_R)/D$. Writing the associated projectors as $\Pi_k$, the fixed and averaged transitions are
$$
P(t)=\sum_k\Pi_k e^{-a_k t},\qquad
\bar P(\mu)=\int_0^\infty P(t)\mu^{-1}e^{-t/\mu}\,dt
=\sum_k\frac{\Pi_k}{1+a_k\mu}=(I-\mu Q)^{-1}.
$$
Here $\mu$ is an exponential **mean**, rather than its reciprocal rate. The zero-mean boundary is the identity. The reference documentation has an erroneous positive sign in the exponential density; the executable denominator uses the proper negative-density integral.

For arbitrary-state F81, $Q_{ij}=\pi_j/(1-\sum_s\pi_s^2)$ for $i\ne j$. Uniform frequencies give the equal-rates/Poisson model; with $K>1$ states its decay rate is $K/(K-1)$. The binary equal-rates case therefore has $P_{00}(t)=(1+e^{-2t})/2$. Curupixa handles the one-state constant process separately.

### Sitewise and shared-edge marginal likelihoods

Curupixa's `CRPX_BRANCH_SITEWISE_EXPONENTIAL` matches the reference's independent-edge, independent-site integration. Pattern compression remains valid: each pattern's averaged likelihood can be raised to its integer weight. Each supplied edge may have a distinct exponential mean. An alignment-wide shared-edge integral defines a different model:
$$
\prod_h\int L_h(\mathbf t)p(\mathbf t)\,d\mathbf t
\quad\hbox{versus}\quad
\int\prod_h L_h(\mathbf t)p(\mathbf t)\,d\mathbf t.
$$
The first expression is the implemented sitewise model. The second uses one random length per edge shared by all positions and requires a separate integration method; averaged edge matrices alone do not compute it.

For a binary process with a stationary root and two observed zero states joined by one edge, one site's joint likelihood is $f(T)=(1+e^{-2T})/4$. With two repeated sites and $T\sim\mathrm{Exp}(\text{mean }\mu)$,
$$
\mathbb E[f(T)^2]=\frac{1+2/(1+2\mu)+1/(1+4\mu)}{16},\qquad
\mathbb E[f(T)]^2=\left[\frac{1+1/(1+2\mu)}{4}\right]^2.
$$
At $\mu=0.5$, these equal $7/48$ and $9/64$ respectively. The distinction concerns the model, rather than a numerical approximation.

### Root-edge convention

The references treat an artificial binary root as superfluous. Guenomu directly connects its two root children with one transition matrix. A fixed process satisfies $P(t_1)P(t_2)=P(t_1+t_2)$, so splitting an edge preserves its path likelihood. Independently averaged exponential edges generally satisfy $\bar P(\mu_1)\bar P(\mu_2)\ne\bar P(\mu_1+\mu_2)$.

The default curupixa convention attaches one process to each supplied non-root edge. The explicit binary-root collapse option instead uses one specified effective root-edge parameter and an identity process on the other half. This preserves the reference's single root-edge interpretation without silently inferring an exponential prior from two supplied half-edges. A root at a degree-three internal node avoids artificial edge splitting naturally. The root stem never contributes an additional transition.

### Implementation hazards avoided

- Biomcmc-recomb stores loop indices and partial-vector pointers at file scope (`likelihood.c:29–32`), so concurrent evaluations share mutable scratch state. Its pruning lacks scaling and can underflow on large trees.
- Guenomu allocates `lnmax` arrays with `malloc` (`phylogeny.c:200–203`), then initialises tip scales only for category indices greater than zero (`phylogeny.c:49–55`). Category-zero tip scales are read uninitialised by likelihood evaluation.
- Guenomu exposes a nominal state-count argument but requires four states (`phylogeny.h:60`). Generic state handling requires new loops and storage contracts.
- Zero purine or pyrimidine mass causes division by zero in the legacy analytic projectors. Curupixa requires positive finite frequency weights and checks representability after normalisation.
- Global real/dummy likelihood function pointers and cyclic proposal-vector ownership belong to the original applications. Curupixa keeps scoring mode, data ownership and cache validity in explicit objects.

Both reference sources credit Leonardo de Oliveira Martins and carry GPL-2.0-or-later notices (2006 and 2009 respectively). Derived Curupixa sources retain that attribution and are now offered under MIT with the author’s confirmed rights.
