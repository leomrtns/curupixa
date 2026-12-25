# Tree algorithms and performance

[Development and migration](developer.md) · [General phylogenetics](phylogenetics.md) · [Gene and species trees](gene_species.md) · [Inference](inference.md)

This appendix records why several algorithms use different representations of the same tree. Measurements refer to the revisions in the linked experiments. The component chapters give the current interfaces and ownership rules.

| Question | Sections |
| --- | --- |
| What should each tree store? | [Connectivity and traversal](#connectivity-and-traversal), [stable paths](#path-lengths-and-shared-edges) |
| When can pruning reuse transitions? | [Gamma integration, length grids, interpolation and measurements](#integrating-a-branch-parameter) |
| Which comparisons can reuse work? | [Splits and dSPR](#splits-and-pruning), [gene reconciliation](#directional-reconciliation) |
| Which information must a summary retain? | [Tree distributions](#relationships-and-divisions), [taxon scores](#phylogenetic-diversity) |
| How much search is worthwhile? | [Tanglegram passes](#tanglegram-passes), [search measurements](#tanglegram-measurements) |

## Connectivity and traversal

The [original design notes](https://github.com/leomrtns/curupixa/blob/ede4b67/docs/tree-design.md) describe the transition from biomcmc-lib to stable IDs. The [current tree guide](trees.md#tree-design) records the editing and invalidation rules. Connectivity consists of parent, first child and next sibling, three 32-bit indices occupying 12 bytes per slot on the measured ABI. A binary parent reaches its second child through the first child's sibling. A third child uses another step in that same list. A sister lookup in a binary workspace is symmetric, while a next-sibling link follows the stored order.

An array of these triples supports both high-degree nodes and densely packed binary trees. Keeping labels, incoming lengths and working arrays separate saves space across a collection. For $V$ slots, two traversal orders add $8V$ bytes on this ABI. Depth and sister indices each add $4V$ bytes. A worker can keep traversal state for the current tree while the remaining sample holds only connectivity and requested annotations. A change to biological interpretation can invalidate a score even with identical links. A path-length edit can invalidate weighted scores while preserving every split. Cache keys must cover the inputs used by the calculation.

The [native benchmark](https://github.com/leomrtns/curupixa/blob/main/benchmarks/tree-pairs-2026-12-21/REPORT.md) compared Curupixá `7fe76b1` and biomcmc-lib `d3cfbfe` through two adapters in one executable. Both libraries constructed 1,000 random-shaped binary trees from shared histories. Ten sweeps traversed the collection. The move trial used 1,000 matched leaf-prune and leaf-regraft descriptors. Times are median microseconds per tree or operation over five pinned subprocess runs, GCC `-O3`, excluding input generation.

| Operation | 50 tips, Curupixá / biomcmc | 500 tips, Curupixá / biomcmc |
| --- | ---: | ---: |
| Construction | 7.27 / 19.14 | 93.02 / 271.23 |
| Follow postorder links | 0.96 / 1.39 | 10.50 / 37.10 |
| Cached postorder | 1.13 / 0.50 | 9.49 / 18.96 |
| SPR, refresh and postorder | 2.49 / 1.00 | 11.13 / 14.21 |

At 50 tips, link-time optimisation reduced the last pair to 0.99 / 0.86 µs. At 500 tips the compact representation performed well across many trees. The design therefore retained one general tree and concentrated on work done during traversal. The experiment includes accessors and validation. It leaves the cost of one repeatedly traversed cache-resident tree open. A separate binary representation would also have to repay conversion and synchronisation costs after rearrangements.

The report separates requested heap, retained allocations and process peak resident set size. Peak RSS includes inputs, code, shared libraries and scratch from earlier phases. The retained size of a prepared index is the more useful quantity when deciding how many workers can share a reference.

## Path lengths and shared edges

Let $u$ be the lowest common ancestor of $i$ and $j$. Computing $d_{ij}=h_i+h_j-2h_u$ from root depths can lose both descendant paths. With a shared length of $10^{20}$, adding one can leave a double unchanged. In the archived regression this changed a distance of one to zero. Accumulating the two local paths below the common ancestor preserves the small difference. The same issue affects stationary Ornstein–Uhlenbeck covariance, proportional to $\exp(-\alpha d_{ij})$. A test with scale $1/2$ and $\alpha d_{ij}=3$ distinguishes $0.5e^{-3}$ from $0.5$.

At an internal node, pair the descendant lists of different children. Every unordered pair appears once, at its lowest common ancestor. This replaces repeated independent ancestor searches. At 500 tips, the [saved improvement trials](https://github.com/leomrtns/curupixa/blob/main/benchmarks/tree-pairs-2026-12-21/improvements/summary.csv) reduced random-tree patristic matrix construction from 3,504 to 439 µs. The corresponding caterpillar times were 3,420 and 794 µs. Routing every ordinary matrix through a general selected-node callback slowed the direct case. The direct writer remains useful alongside the shared traversal for prepared comparisons and covariance. For stationary Ornstein–Uhlenbeck covariance, scaling positive paths by the decay rate before combining them reduces cancellation. Packing only needed coordinates reduced the retained heap of two weighted unrooted comparison indices from about 16.18 to 4.14 MB in the later native trial.

### All possible reference tips

The [cophenetic comparison](distances.md#cophenetic-distances) for an unrooted tree measures the shared path from each reference tip to two others. For three tips let $a,b,c$ be the changes in their three pair distances between trees. Adding squared changes for the three choices of reference gives

$$
\frac{(a+b-c)^2+(b+c-a)^2+(c+a-b)^2}{4}
=\frac{3(a^2+b^2+c^2)-2(ab+bc+ca)}{4}.
$$

Across all triples every squared pair difference occurs $n-2$ times. Each cross product shares a tip. For pair differences $\Delta_{ij}$ let $R_i=\sum_{j\ne i}\Delta_{ij}$ and $Q=\sum_{i<j}\Delta_{ij}^2$. Expanding $\sum_i R_i^2$ gives $2Q$ plus twice the sum of the cross products. Averaging over the $n$ reference tips therefore gives $D^2=((3n-4)Q-\sum_i R_i^2)/(4n)$. This reduces cubic enumeration to quadratic work. Integer row sums can be cached for topology. With real lengths, subtract corresponding entries before summing to preserve small differences.

### Integrating a branch parameter

The [likelihood design](characters.md#likelihood-design) grew from the [analytic transition kernels](https://github.com/leomrtns/curupixa/blob/ede4b67/docs/likelihood-design.md). For an exponential length $t$ of mean $\mu$, each scalar transition term $e^{-\lambda t}$ averages to $1/(1+\mu\lambda)$. For a generator $Q$, the matrix version is $(I-\mu Q)^{-1}$. These identities explain the specialised analytic paths and the four-state resolvent. General generators require an explicit check of whether moving the root preserves the likelihood.

For fixed lengths on the same reversible process, splitting one edge into lengths $a,b$ gives $P(a)P(b)=P(a+b)$. Independent exponential lengths on the halves instead give two factors $1/(1+\lambda\mu_a)$ and $1/(1+\lambda\mu_b)$. Their product differs from one factor with mean $\mu_a+\mu_b$. The root-edge policy therefore changes the integrated model. The same distinction applies across sites. A repeated pattern of weight $w$ under independent site lengths contributes $(\mathbb{E}p)^w$. Sharing the length gives $\mathbb{E}(p^w)$. The sitewise option computes the former.

#### What varies across characters and lineages

For character $h$ on biological edge $e$, write $T_{eh}=\mu_e S_{eh}$ with independent multipliers $S_{eh}\sim\mathrm{Gamma}(a,\mathrm{scale}=1/a)$. Then $E[T_{eh}]=\mu_e$ and $\mathrm{Var}(T_{eh})=\mu_e^2/a$. A common law sets every $\mu_e$ to the same value and permits scoring trees without lengths. Edge-specific means preserve systematic length differences. Rates fluctuate independently among lineages for a given character. To model persistence of a rate class along a lineage, use [hidden states](characters.md#hidden-rates-within-a-trait). To give each character a single rate across the entire tree, use [site categories](site-models.md#specifying-the-model).

Conditional on ancestral states, the transition probabilities multiply over edges. Independence lets us integrate each factor before summing over ancestral assignments. Thus the usual pruning recursion works with one averaged matrix per distinct law. This also explains why a single averaged matrix on every edge still allows independent draws. Reusing a numerical expectation imposes no shared realisation.

For example, let the parent be known to have state zero. In the symmetric binary process with unit exit rate, the probability of observing zero at the child is $p(t)=(1+e^{-2t})/2$. Under an exponential length of mean $1/2$, two such observations have probability $(E[p])^2=9/16$ under independent draws and $E[p^2]=7/12$ under one shared draw. The difference is $\mathrm{Var}(p)$. The [reference comparison](characters.md#sitewise-and-shared-edge-marginal-likelihoods) also treats an unknown parent.

For the gamma model the integrated transition is

$$
M_a(\mu)=E[\exp(TQ)]=(I-\mu Q/a)^{-a}.
$$

An equal-input generator has one nonzero decay rate $\lambda$. With $f=(1+\lambda\mu/a)^{-a}$ the entries are $M_{ij}=\pi_j(1-f)+\mathbf{1}_{i=j}f$. Evaluate the exponent with `log1p` and the change probability with `expm1` to retain small positive transitions. Shape one gives the exponential result. As $a$ grows at fixed mean the duration converges to $\mu$. For general directed generators, Core uses a [negative-binomial expansion and matrix powers](numerics.md#gamma-distributed-durations). This integrates the continuous law up to numerical precision without choosing duration bins.

The sum of two independent gamma lengths with a common scale has the sum of their shapes. Splitting a mean into two means while keeping the same shape changes the variance. Likewise, rounding or interpolating two half-edges can differ from processing their combined length. A binary storage root on an unrooted tree therefore requires a single transition on the combined edge and an identity on the unused half. Only biological zeros use the positive replacement. This is a modelling convention, especially consequential when a change on that edge would otherwise have probability zero. The raw generator routines retain $P(0)=I$.

#### Reusing a table and scoring one edge

The [grid API](characters.md#branch-length-grids-and-independent-gamma-lengths) separates three operations. Exact lookup caches $P(t)$ or $M_a(t)$ for repeated values. Interpolation approximates a specified value by a convex combination of its two neighbours. Discrete integration computes $\sum_i w_i P(t_i)/\sum_i w_i$ for a specified distribution. That sum is exact for the discrete law. Choosing the conditional mean of each equal-probability gamma interval yields a quadrature approximation for a continuous law. The conditional means preserve the first moment, although replacing each interval by its mean removes variation within intervals.

A table stores $G$ keys and $G K^2$ ordinary double probabilities, with $G$ grid points and $K$ states. Every edge records a matrix pointer and the adjacent matrix's weight after an $O(\log G)$ lookup. Dense projection costs $O(K^2)$ per edge and pattern. A single possible state selects one column in $O(K)$. The reverse pass uses the transpose. Interpolation combines probabilities before taking logarithms, preserving row sums up to round-off. Logarithmic partials protect products on large trees. A transition probability that has already rounded to zero in the table remains zero. Use `CRPX_BRANCH_FIXED_LOG` with the underlying explicit generator for very rare fixed-time paths.

The table owns a copy of the root weights and its matrices. Immutable contents permit concurrent evaluation with independent workspaces. Incremental sessions retain table storage while either the accepted or proposed partials refer to it. Changing tables invalidates the cached result. Preparing a new table at every proposal can outweigh the savings from lookup. Rebuild when the generator, gamma shape or grid changes.

For one edge cut, let $a_h,b_h$ denote the parent and child messages excluding the edge and $c_h$ their combined log scale. With normalised prior weights $q_i$ and candidate matrices $P_i$, define $\ell_{hi}=c_h+\log(a_h^\mathsf{T}P_i b_h)$. The conditional log probability of candidate $i$ is $\log q_i+\ell_{hi}-\log\sum_j q_j\exp(\ell_{hj})$. Two passes prepare all cuts. Scoring one cut then costs $O(G K^2)$ per pattern, independent of tip count. Small products use a log sum. The snapshot retains an extra pair of log vectors only where converting a finite log weight to an ordinary double would lose precision.

For pattern multiplicities $m_h$, the independent score is $\sum_h m_h\log\sum_i q_i\exp(\ell_{hi})$. To share a candidate across characters on this edge alone, pass `SIZE_MAX` and obtain $\log\sum_i q_i\exp(\sum_h m_h\ell_{hi})$. The remaining edges keep their prepared laws in either case. To obtain a marginal posterior for each edge under independent discrete lengths, prepare the other edges with the same integrated law. Marginal posterior draws at separate cuts generally depend through ancestral states. For a joint draw, sample ancestral states under the integrated model, then sample each edge conditional on its endpoints $u,v$ with weights $q_i(P_i)_{uv}$.

#### A grid with a transition error bound

Let $\nu\ge\max_i(-Q_{ii})$. A zero generator needs only the identity. Otherwise write $B=I+Q/\nu$, $x=\nu t$ and $N\sim\mathrm{Poisson}(x)$. Uniformisation gives $P(t)=E[B^N]$. Differentiating twice gives $\nu^2E[B^{N+2}-2B^{N+1}+B^N]$, bounded in absolute value by $2\nu^2$ entrywise. For $x>0$, differentiating the Poisson weights gives another expression, $\nu^2 E[((N-x)^2-N)B^N]/x^2$. Each of the two non-negative terms inside this difference has expectation at most $x$ per entry. Hence

$$
|P''_{ij}(t)|\le\nu^2\min(2,1/x)\le\frac{2\nu^2}{1/2+x}.
$$

On an interval of width $h$, linear interpolation has error at most $h^2\sup |P''_{ij}|/8$. Choose points uniform in $y=\sqrt{1/2+\nu t}$. A step $d$ in $y$ gives $\nu h=d(2y+d)$ and an error bound $d^2(1+d/\sqrt 2)^2$. For tolerance $\tau$ the largest step satisfying this bound is $2\sqrt{\tau}/(1+\sqrt{1+2\sqrt{2\tau}})$. Round the interval count upwards. The implementation checks each realised interval against the tighter curvature bound after rounding its endpoints to doubles.

This guarantee applies to absolute transition probabilities under linear interpolation in exact arithmetic. It excludes floating-point error and gives no uniform relative or log likelihood bound near zero. For a grid of gamma means one can conservatively supply $\nu'=\nu\sqrt{1+1/a}$. Differentiating $E[P(tS)]$ introduces $S^2$. The two bounds become $2\nu^2 E[S^2]$ and $\nu E[S]/t$, both covered by the corresponding bounds with $\nu'$.

#### Measurements and references

The [benchmark](https://github.com/leomrtns/curupixa/blob/main/benchmarks/length-grid.c) and [64 saved measurements](https://github.com/leomrtns/curupixa/blob/main/benchmarks/length-grid.tsv) compare prepared pruning with and without tables. The synthetic rooted binary trees have either three lengths ($0.001,0.01,0.1$) or independent log-uniform lengths between the extremes. Observations stay fixed across length regimes. Each time below is the median CPU time per score over three warmed blocks, with one worker, full partial retention disabled, GCC 14.2 and an AMD EPYC 9V74 on a shared host. Setup measures table construction separately. These measurements cover fixed-time reuse and approximation. A gamma table has the same lookup cost but a different construction cost.

| Three exact lengths | Tips | Characters | Ordinary score (ms) | Table setup (ms) | Table score (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| HKY | 50 | 4 | 0.660 | 0.015 | 0.033 |
| HKY | 50 | 1,000 | 16.56 | 0.014 | 11.62 |
| LG | 500 | 100 | 878.97 | 0.148 | 46.93 |
| Ordered, 512 states | 50 | 1 | 88.74 | 228.44 | 37.96 |

The largest absolute difference in total log likelihood with exact lookup was $4.55\times10^{-13}$. For the 500-tip LG case, workspace storage fell from 3,530,696 to 337,096 bytes plus 9,936 shared table bytes. Allocation requests per warmed score fell from 998 to zero. The 512-state table occupied 6,295,728 bytes. Its setup took about five scores to recover on 50 tips. Sparse generators, few evaluations and many distinct lengths favour checking the ordinary path first.

For 50 tips and four LG characters, the search test included the starting tree and both rooted nearest-neighbour interchanges on each internal edge. Lengths followed child identifiers. Among 97 trees there were 4,656 pairs separated by more than $10^{-8}$ natural log likelihood units. A reversal or a new tie within this tolerance counts as a lost ordering.

| Log-spaced points | 8 | 16 | 32 | 64 | 128 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Lost orderings with nearest lookup | 122 | 50 | 23 | 6 | 10 |
| Lost orderings with linear interpolation | 1 | 0 | 0 | 0 | 0 |

The grids at successive resolutions have different interior points. Increasing the count can move a nearest neighbour further from a particular length. The ranking result depends on the data and score gaps. For example, with 500 tips and four GY94 characters, 32-point interpolation reduced scoring from 40.24 to 10.89 ms but changed the total log likelihood by 0.1094. Check the finalists under the original continuous model.

To reproduce timings with an installed Release build, run the following from the repository root. For allocation counts use a static installation and GNU ld with `-DCOUNT_ALLOCATIONS -Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc`.

```sh
cc -O3 -std=c17 benchmarks/length-grid.c \
  $(pkg-config --cflags --libs --static curupixa-phylogenetics) -o /tmp/length-grid
/tmp/length-grid > /tmp/length-grid.tsv
```

- [Felsenstein (1981)](https://doi.org/10.1007/BF01734359) gives the pruning recursion and reversible root argument.
- [Martins, Leal and Kishino (2008)](https://doi.org/10.1371/journal.pone.0002651) use independent exponential durations across branches and positions.
- [Yang (1994)](https://doi.org/10.1007/BF00160154) describes gamma discretisation by equal-probability intervals for site rates. Here the same quadrature can act on edge durations.
- Jensen (1953), *Markoff chains as an aid in the study of Markoff processes*, gives the uniformisation representation used to derive the interpolation bound.

## Splits and pruning

Represent a bipartition by a packed side and a common taxon order. Complementation leaves the split unchanged. In projected gene-family comparisons a shared presence mask restricts that complement to observed species. In the [species projection](paralogs.md), copies on both sides can support two different species splits. A missing species can go on either side of either split. One mask represents all $2^r$ completions for $r$ missing species. Conditioning on a mask differs from declaring every missing species to lie on the opposite side.

During [approximate dSPR](distances.md#greedy-dspr-and-hdist-conventions) the surviving taxa instead occupy a shorter prefix. Restricting a row to fewer taxa can change its smaller side, make it trivial or make it equivalent to another row. Repeated canonicalisation and sorting after each common cherry dominated some nearby-tree comparisons. Compatible tree rows allow a batch of restrictions followed by one deduplication. The optimisation preserved the baseline scores and pruning traces. Arbitrary packed rows can conflict, so they retain eager reduction. When no cherry collapses, preserving row order matters because assignment ties can change the next prune.

The improvement trial at 500 tips reduced the five-move comparison from 9,699 to 3,197 µs and the twenty-move comparison from 21,510 to 13,886 µs. Both versions exceeded the 20-second process budget on independent 500-tip pairs. A timeout supplies no distance or per-pair speed ratio. Exact agreement with an earlier optimisation of the same code also differs from agreement with another library. On 160 small binary pairs the historical comparison matched all RF scores and 134 greedy SPR counts. Assignment ties and stopping rules affect the pruning path.

### Distance kernel experiments

The [distance driver](https://github.com/leomrtns/curupixa/blob/main/benchmarks/distance-kernels.c) and [results](https://github.com/leomrtns/curupixa/blob/main/benchmarks/distance-kernels.tsv) cover three choices about what work to omit. The driver measures process CPU seconds in a Linux x86-64 GCC release build and counts explicit allocations in the timed loops. A single-copy family makes within-species-pair means and minima identical. The direct route took 0.197 CPU seconds for 500 repetitions against 0.239 through general aggregation, with agreement across six aggregation policies. Bounded DNA comparison found the same ten nearest sequences in 0.051 seconds against 1.199 for 20 scans with early good matches. The gain depends on when a tight cutoff becomes available.

For missing $d_{ij}$ the four-point rule uses the larger cross sum minus the witness distance. On an additive tree the two largest quartet sums coincide. A witness with unequal cross sums therefore determines the missing value exactly. Equal cross sums supply an upper bound. Taking the smallest available bound gave mean absolute error 0.021 over the 190 single-pair masks of a 20-tip additive example, against 2.684 for a path bound and 4.011 for an ultrametric witness. The [completion guide](graphs.md#incomplete-distances) describes the higher cost and sensitivity to noise and repeated imputation.

## Directional reconciliation

A gene edge separates two components. A message from one side consists of its mapped species ancestor and accumulated costs. In postorder combine both child messages. In preorder the component seen by a child combines its sister with the parent's outside message. Joining opposite messages scores a candidate root. This is the central reuse in the biomcmc-lib and genefam-dist algorithm. The [DL/ILS guide](reconciliation.md#recurrence-and-lineage-identity) illustrates the two sweeps. The species index stores an Euler tour and range minima for constant-time lowest common ancestor queries. A rooted gene tree needs only its declared root. An unrooted binary gene tree has $2N_g-3$ distinct edges for $N_g\ge2$ copies, including the single edge represented by two children at an artificial binary root.

For $N_r$ represented species let $P$ sum the mapped gene-edge path lengths on the induced, contracted species tree, counting edges. A binary gene tree has $N_g-1-D$ speciations after accounting for $D$ duplications. Each speciation accounts for the first descent on each side, leaving $L_r=P-2(N_g-1-D)$ losses. Every induced species edge is occupied. Removing the first lineage from each of $2N_r-2$ edges gives

$$
I=P-(2N_r-2)=L_r-2D+2(N_g-N_r).
$$

The correction counts excess copies over represented species. Absent species in the full species tree do not enter $N_r$. On an uncontracted tree subtract the number of occupied edges instead. The same root must supply $D$ and $L_r$ in the identity. In a stored regression two roots give $(D,L_r,I)=(6,19,11)$ and $(5,17,11)$. Both minimise the lineage score. The independent optimum records preserve which root supplied each result. Extra lineages count crossings under a specified mapping. They cannot by themselves identify the cause of discordance.

Transfer changes the state space. For each gene component the [DTL recurrence](dtl.md#dtl-reconciliation) retains a score for each possible species state. Undated transfers use minima outside the donor's ancestral line and descendants. For dated transfers, the two best recipients in each interval suffice to exclude the donor. Reconstructing traceback choices from scores saves a full choice matrix. The cost is $O(GK)$ time and storage for $G$ gene nodes and $K$ prepared species states. Time slicing can make $K$ large. The root-stem origin and the exclusion of hidden duplications and transfer-loss chains define the histories over which this optimum is exact.

### Measured effect of reuse

The [reconciliation archive](https://github.com/leomrtns/curupixa/blob/main/benchmarks/reconciliation-alternatives/README.md) compares both generations before API consolidation. These are median µs per evaluation on random seed 123 with species counts half the gene counts, including paralogs and missing species. Preparation is excluded. Costs for duplication, transfer and loss are 2, 3 and 1.

| Criterion and root | Gene tips | Comparison implementation | Prepared implementation |
| --- | ---: | ---: | ---: |
| DL/ILS, supplied | 500 | 46.06 | 27.39 |
| DL/ILS, every edge | 500 | 79.53 | 58.45 |
| Undated DTL, supplied | 500 | 236,612 | 6,869 |
| Undated DTL, every edge | 50 | 22,024 | 213 |
| Undated DTL, every edge | 500 | Timed out | 24,984 |

Both all-edge DL/ILS evaluators already used directional passes. Their difference chiefly concerns species queries and bookkeeping. The earlier all-edge DTL trial explicitly rerooted and recomputed, so the large speedup includes eliminating repeated component work. In a separate native trial the gain from a depth-bounded ancestor search varied across inputs, so the simpler loop with direct returns for equal nodes and the storage root was retained. The original records retain the names and command lines for their revisions.

## Relationships and divisions

Merging identical topologies preserves empirical frequencies if the weights add. Marginal bipartition counts discard which relationships occurred together. A binary division records that a particular parent was resolved into two particular children. The [two-sample counterexample](tree-distributions.md#conditional-clade-probabilities) has identical marginal clade counts and different conditional probabilities. This is why a split-only sample needs an explicit construction rule.

For unrooted samples a common reference tip orients the side of each split away from that tip. For any fixed tip this is a one-to-one coding of the nontrivial splits. Choosing a different tip preserves the number of distinct coded splits, so minimising that count cannot select a preferred terminal rooting. The choice can change which divisions appear together and hence a fitted conditional model. It leaves canonical unrooted equality unchanged.

On the directed graph of observed divisions, a dynamic programme combines two child optima and a local term. Using log marginal support gives the [HIPSTR credibility objective](summaries.md#hipstr-and-mrhipstr). Ranking the number of majority relationships first gives MrHIPSTR. Using the log conditional probability of that specific division gives the CCD1 mode. Restricting the credibility comparison to complete observed binary topologies gives MCC. Recombination enlarges the search space, but the graph still restricts the allowed divisions. Constructing messages on one tree costs a traversal. Combining observations from many trees depends on the resulting graph size.

A greedy draw of compatible bipartitions can reach the same topology in several orders. Its realised sequence of choices has a probability, while the topology probability requires summing over all such paths. This distinction determines which samplers can supply a proposal probability to a Metropolis–Hastings calculation.

## Phylogenetic diversity

The [taxon guide](taxon-scores.md#selecting-a-diverse-subset) separates instability across trees from the length retained on one tree. A tip can move frequently and still contribute a long terminal edge. Maximising branch coverage on one rooted tree is a special case of weighted union coverage with nested or disjoint descendant sets. That structure strengthens the generic greedy approximation to an exact result for every feasible subset size.

For rooted selection, start at the root. For unrooted selection with a mandatory tip, start at that tip. Otherwise a farthest eligible tip from any eligible tip is a diameter endpoint. Start there with gain zero. The next choice completes a diameter. An optimum of every size of at least two can include this endpoint.

Within each rooted subtree the first selected path earns its incoming edge. Further selections earn only previously uncovered lengths. Merge the child sequences in decreasing marginal gain and add the incoming length to the first choice. Non-negative lengths preserve this order. With mandatory tips, allocate the connecting paths to those tips first, then apply the same rule to the remaining branches. This gives the maximum sum for every feasible prefix. Ties use original tip IDs.

Only the best path at each node can still gain length from the parent edge. One reverse traversal propagates those paths. A single sort of the resulting tip gains replaces rescanning after each addition. Time is $O(V+n\log n)$ and space is $O(V)$, including temporary storage.

With mandatory tips, their connecting paths already contribute to the initial value. Assign each remaining path only the uncovered portion. An equally optimal ordering can exchange tied tips. Forcing the opposite membership of each free tip and resolving at fixed size detects such alternatives. This extra search is valuable for classifying indispensable taxa and unnecessary for returning one optimum.

### Taxon score measurements

Median CPU time in microseconds at 500 tips, from five timed blocks on an AMD EPYC 9V74 with GCC 14.2 and `-O3`. The [benchmark source](https://github.com/leomrtns/curupixa/blob/main/benchmarks/taxon-scores.c) includes reproduction commands. The [measurements](https://github.com/leomrtns/curupixa/blob/main/benchmarks/taxon-scores.tsv) include 50 tips, allocation requests and checksums. Each size uses one fixed-seed pair of independent histories. These are implementation comparisons on those inputs.

| Calculation | Comparison method | Current method |
| --- | ---: | ---: |
| All RF decreases | Rebuild induced splitsets 322,212 | Compare original rows 1,398 |
| Prepared RF | Previous hash matching 106 | Merge sorted rows 6.7 |
| Assignment distance | Previous implementation 149,724 | Direct XOR and Jonker–Volgenant 37,702 |
| Rooted PD for every size | Rescan remaining paths 448 | Propagate and sort 57 |
| Unrooted PD for every size | Rescan remaining paths 399 | Propagate and sort 68 |

PD ordering uses a prepared snapshot, which cost another 15–16 microseconds. At 50 rooted tips the simple rescan was faster (3 versus 7 microseconds). For independent 50-tip trees bidirectional dSPR took 4,661 microseconds against 14 for RF decreases. At 500 tips the dSPR trial used one label swap (4,397 microseconds). It gives no timing for independent 500-tip histories. The [tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_taxon_scores.c) check individual RF decreases by rebuilding and compare PD prefixes and mandatory membership with exhaustive small subsets.

## Tanglegram passes

For a fixed opposite order, let $r(a)$ be the opposite rank of link $a$. Putting child block $A$ before $B$ costs

$$
C(A,B)=\sum_{a\in A}\sum_{b\in B} [r(a)>r(b)].
$$

Each link pair with distinct source tips contributes at exactly one node, their lowest common ancestor. Rotations below that node leave the two descendant sets unchanged. A binary node can therefore choose the cheaper of $C(A,B)$ and $C(B,A)$ independently. Ties preserve its current orientation. A traversal from descendants to ancestors merges sorted rank lists and counts inversions during each merge.

With $V$ nodes, $E$ links and height $h$, a binary pass takes $O(V+Eh)$ time and $O(V+E)$ storage. Balanced trees give logarithmic height. A caterpillar can require quadratic work. Initial scoring and mean-rank passes on binary trees use a Fenwick tree in $O(V+E\log V)$ time.

At a polytomy of degree $d$ the exact pass computes all block-pair costs and tries each child as the last member of each subset. The recurrence is $F(S)=\min_{j\in S}[F(S\setminus\{j\})+\sum_{i\in S\setminus\{j\}}C(i,j)]$ with $F(\varnothing)=0$. The subset step takes $O(d^2 2^d)$ time and $O(2^d+d^2)$ storage. For $m$ descendant links, block comparisons and sorting for the next ancestor cost $O(dm+m\log m)$. If any node on the moving side has more than ten children, that side uses mean ranks during heuristic passes. Unary vertices and polytomies retain their degrees.

A one-sided pass solves the rooted problem exactly up to that degree limit. Two-sided global search can then enumerate just the other side. On a rooted enumerated tree, assigning tied ranks within undecided subtrees omits their internal crossings and gives a lower bound. Branches with bounds at least as high as the best score can be skipped. When neither side has an exact one-sided solver, the full search enumerates both sets of permutations and includes cuts on unrooted sides. Worst-case search is exponential for binary trees and factorial in node degrees.

With an unrooted side, moving a tip from the beginning to the end of a circular order changes only crossings incident to that tip. For each of its links add the number of larger opposite ranks and subtract the number of smaller ones. Contributions from links at the same tip cancel. This permits a linear scan of cuts for one circular order. Exploring only a subset of circular orders can still depend on storage orientation. See the [search options](tanglegrams.md#choosing-a-search) and [ranking definitions](tanglegrams.md#ranking-a-tree-sample).

### Tanglegram measurements

Median search time in microseconds per pair, excluding preparation, across five passes on an AMD EPYC 9V74 with GCC 14.2 and `-O3`. The [driver and reproduction commands](https://github.com/leomrtns/curupixa/blob/main/benchmarks/tanglegram.c) generate fixed-seed binary trees. The [TSV](https://github.com/leomrtns/curupixa/blob/main/benchmarks/tanglegram.tsv) includes preparation, allocation requests, totals and pairwise comparisons with commit `db85aaf`.

| First tips / reference tips | Pairs | Previous | Mean rank | Alternate | Certify |
| --- | ---: | ---: | ---: | ---: | ---: |
| 7 / 7 | 64 | 616 | 1.1 | 1.6 | 5.7 |
| 50 / 50 | 80 | 443 | 12.8 | 14.3 | 48.9 |
| 50 / 25 | 80 | 326 | 10.8 | 15.4 | 36.3 |
| 500 / 500 | 20 | 39,935 | 163 | 243 | 722 |
| 500 / 250 | 20 | 36,464 | 162 | 226 | 710 |
| 500 / 500, caterpillars | 12 | 45,881 | 154 | 393 | 966 |
| 500 / 500, five label swaps | 12 | 42,341 | 71 | 72 | 214 |

The Certify column records the former AUTO policy. CERTIFY and the previous exhaustive solver agreed on all 64 seven-tip optima. The other runs used a budget of eight times the first tree’s tip count. Mean rank was fastest overall but gave higher counts than the previous method on 17 of 20 random 500-tip pairs. ALTERNATE reproduced all 224 larger baseline counts. CERTIFY improved 169 and tied 55. These larger comparisons establish heuristic quality on this sample. Their global minima remain unknown.

A separate [fixed-order benchmark](https://github.com/leomrtns/curupixa/blob/main/benchmarks/taxon-scores.tsv) used a fixed permutation of 500 links. Scoring the supplied rooted layout took 4.5 µs and gave 61,575 crossings. Alternating to convergence took 182 µs and reduced the count to 56,330. Neither call allocated memory after preparation.

For 500 copies against 250 species, a fresh pair requested about 99.5 kB versus 67.7 kB previously. Sharing the reference and rebinding the workspace reduced amortised requests to 25.0 kB and 4.8 allocations per family over 20 families. These figures sum requested bytes, excluding allocator overhead and internal library allocations. Live memory and elapsed time can vary independently of allocation volume.

## Sources and revision history

- [Tree design before consolidation](https://github.com/leomrtns/curupixa/blob/ede4b67/docs/tree-design.md) and [the later preparation changes](https://github.com/leomrtns/curupixa/commit/dd75ba5) document the separation of connectivity, traversal state and packed comparisons.
- [The native trials](https://github.com/leomrtns/curupixa/blob/main/benchmarks/tree-pairs-2026-12-21/REPORT.md) include compiler flags, medians, allocation definitions, censored runs and rejected variants.
- [The reconciliation archive](https://github.com/leomrtns/curupixa/tree/main/benchmarks/reconciliation-alternatives) preserves the input trees, mappings, earlier implementation, timing tables and validation outcomes.
- [Baele et al. (2025)](https://doi.org/10.1093/bioinformatics/btaf488) describe HIPSTR. The [distribution chapter](tree-distributions.md) gives the conditional clade references and Curupixá's unrooted conventions.
- [Taxon score references](taxon-scores.md#measurements-and-references) cover phylogenetic diversity, greedy optimality, pruning and agreement. [Tanglegram references](tanglegrams.md#references) cover inversion counting and search complexity.
