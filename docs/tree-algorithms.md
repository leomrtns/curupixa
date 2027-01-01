# Tree algorithms and performance

[Development and migration](developer.md) · [General phylogenetics](phylogenetics.md) · [Gene and species trees](gene_species.md) · [Inference](inference.md)

Several algorithms need different information from the same tree. This appendix explains what to store, how to reuse it and when the extra memory pays off. Each measurement refers to the revision in the linked experiment. Consult the component chapters for current interfaces and ownership rules.

| Question | Sections |
| --- | --- |
| What should each tree store? | [Connectivity and traversal](#connectivity-and-traversal), [stable paths](#path-lengths-and-shared-edges) |
| When can repeated likelihood calculations reuse transitions? | [Gamma integration, length grids, interpolation and measurements](#integrating-a-branch-parameter) |
| How can a simulator condition coalescence on a population boundary? | [Finite-branch and bounded coalescence](#finite-branch-and-bounded-coalescence) |
| How do several moves lead to the same topology? | [Proposal probabilities for seven tips](#four-ways-to-propose-the-same-tree) |
| Which comparisons can reuse work? | [Splits and subtree moves](#splits-and-pruning), [gene reconciliation](#directional-reconciliation) |
| Which information must a summary retain? | [Tree distributions](#relationships-and-divisions), [taxon scores](#phylogenetic-diversity) |
| How much search is worthwhile? | [Tanglegram passes](#tanglegram-passes), [search measurements](#tanglegram-measurements) |

## Connectivity and traversal

A node in a phylogenetic tree may have two children, a single child or several children. To represent both with the same storage, keep three 32-bit indices per vertex, identifying its parent, first child and next sibling. This occupied 12 bytes per vertex on the tested platform. To visit a second child, follow the first child's sibling link. Follow one more link for a third child. At a binary node, an optional sister index gives either child directly from the other. The next-sibling link works only in stored order.

The [original design notes](https://github.com/leomrtns/curupixa/blob/ede4b67/docs/tree-design.md) describe the transition from biomcmc-lib to stable node IDs. The [current tree guide](trees.md#tree-design) explains which changes invalidate cached results.

Keeping labels, branch lengths and working arrays separate saves space across a collection. On the tested platform, two traversal orders for $V$ vertices add $8V$ bytes. Depth and sister indices each add $4V$ bytes. A worker can keep these arrays for the current tree while the other trees retain only their links and requested annotations.

When caching a score, track changes to each input that can affect it. A change in biological rooting can invalidate a score even with identical links. A change in a branch length can invalidate weighted scores while preserving every split.

The [native benchmark](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/tree-pairs-2026-12-21/REPORT.md) called Curupixá `7fe76b1` and biomcmc-lib `d3cfbfe` from one executable. Both libraries built 1,000 binary trees from the same random histories and traversed the collection ten times. For subtree pruning and regrafting (SPR), we chose the same tip to prune and the same edge to regraft onto in both libraries for each of 1,000 moves. Times are median microseconds per tree or operation over five runs pinned to a processor, compiled with GCC `-O3`. They exclude input generation.

| Operation | 50 tips, Curupixá / biomcmc | 500 tips, Curupixá / biomcmc |
| --- | ---: | ---: |
| Construction | 7.27 / 19.14 | 93.02 / 271.23 |
| Follow postorder links | 0.96 / 1.39 | 10.50 / 37.10 |
| Cached postorder | 1.13 / 0.50 | 9.49 / 18.96 |
| SPR, refresh and postorder | 2.49 / 1.00 | 11.13 / 14.21 |

At 50 tips, link-time optimisation reduced the times for SPR and traversal to 0.99 and 0.86 µs respectively. At 500 tips the compact representation performed well across many trees, so subsequent work concentrated on calculations during traversal. The experiment includes accessor calls and validation. Repeated traversal of one tree small enough to fit in the processor cache may give different results. A separate binary representation would also incur conversion and synchronisation costs after rearrangements.

The report separates the sum of requested heap bytes, allocations still in use and peak resident set size (RSS), the maximum process memory resident in physical RAM. Peak RSS includes inputs, code, shared libraries and temporary storage from earlier phases. To budget for concurrent workers, count a shared reference index once and each worker's private storage separately.

## Path lengths and shared edges

To measure the length of the path between tips $i,j$, let $h_i,h_j$ be their distances from the storage root and $h_u$ the distance to their lowest common ancestor $u$. Computing $d_{ij}=h_i+h_j-2h_u$ can lose both descendant paths to rounding. With a shared length of $10^{20}$, adding one can leave a double unchanged. In the archived regression this changed a distance of one to zero.

Adding the two paths below $u$ preserves the small difference. This matters for stationary Ornstein–Uhlenbeck covariance, proportional to $\exp(-\alpha d_{ij})$ for decay rate $\alpha$. A test with scale $1/2$ and $\alpha d_{ij}=3$ distinguishes $0.5e^{-3}$ from $0.5$.

At an internal node, pair the descendant lists of different children. Every unordered pair appears once, at its lowest common ancestor. This avoids repeated ancestor searches. At 500 tips, the [saved trials](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/tree-pairs-2026-12-21/improvements/summary.csv) reduced the time to build a matrix of tip distances from 3,504 to 439 µs on a random tree. For a caterpillar, a tree with all internal vertices along one path, the corresponding times were 3,420 and 794 µs.

Passing each distance through a callback for arbitrary subsets slowed construction of complete matrices. For this reason the direct matrix writer coexists with a shared traversal for prepared comparisons and covariance. For stationary Ornstein–Uhlenbeck covariance, scaling positive paths by the decay rate before combining them reduces cancellation. Storing only the required entries reduced the heap retained by two weighted unrooted comparison indices from about 16.18 to 4.14 MB in the later native trial.

### All possible reference tips

The [cophenetic comparison](distances.md#cophenetic-distances) for an unrooted tree measures the shared path from each reference tip to two others. For three tips let $a,b,c$ be the changes in their three pair distances between trees. Adding squared changes for the three choices of reference gives

$$
\frac{(a+b-c)^2+(b+c-a)^2+(c+a-b)^2}{4}
=\frac{3(a^2+b^2+c^2)-2(ab+bc+ca)}{4}.
$$

Across all triples every squared pair difference occurs $n-2$ times. Each cross product shares a tip. For pair differences $\Delta_{ij}$ let $R_i=\sum_{j\ne i}\Delta_{ij}$ and $Q=\sum_{i<j}\Delta_{ij}^2$. Expanding $\sum_i R_i^2$ gives $2Q$ plus twice the sum of the cross products. Averaging over the $n$ reference tips therefore gives $D^2=((3n-4)Q-\sum_i R_i^2)/(4n)$. This reduces cubic enumeration to quadratic work. Integer row sums can be cached for topology. With real lengths, subtract corresponding entries before summing to preserve small differences.

### Integrating a branch parameter

When branch lengths are uncertain, we can average over their distribution before evaluating the likelihood if each observation on each edge has an independent length. For rate matrix $Q$ and fixed length $t$, the transition matrix is $P(t)=\exp(tQ)$. Under an exponential distribution of mean $\mu$, each scalar transition term $e^{-\lambda t}$ averages to $1/(1+\mu\lambda)$. Its matrix counterpart is $(I-\mu Q)^{-1}$, called the resolvent here. This is the basis of the [analytic transitions](https://github.com/leomrtns/curupixa/blob/ede4b67/docs/likelihood-design.md) in the [likelihood implementation](characters.md#likelihood-design). Check reversibility and stationarity before treating root placement as arbitrary.

For a common generator, splitting an edge of fixed duration into two successive segments gives $P(a)P(b)=P(a+b)$. Independent exponential lengths on the halves give two factors $1/(1+\lambda\mu_a)$ and $1/(1+\lambda\mu_b)$. Their product differs from the single factor with mean $\mu_a+\mu_b$. Splitting an edge can therefore change the integrated model.

A similar distinction applies across sites. If $p$ is the probability of a pattern conditional on the lengths and the pattern occurs $w$ times, independent lengths across repetitions contribute $(\mathbb{E}p)^w$. A common draw shared by those repetitions contributes $\mathbb{E}(p^w)$. The sitewise option computes the former.

#### What varies across characters and lineages

For character $h$ on biological edge $e$, write $T_{eh}=\mu_e S_{eh}$ with independent multipliers $S_{eh}\sim\mathrm{Gamma}(a,\mathrm{scale}=1/a)$. Then $E[T_{eh}]=\mu_e$ and $\mathrm{Var}(T_{eh})=\mu_e^2/a$. A common law sets every $\mu_e$ to the same value and permits scoring trees without lengths. Edge-specific means preserve systematic length differences. Rates fluctuate independently among lineages for a given character. To model persistence of a rate class along a lineage, use [hidden states](characters.md#hidden-rates-within-a-trait). To give each character a single rate across the entire tree, use [site categories](site-models.md#specifying-the-model).

Conditional on ancestral states, the transition probabilities multiply over edges. Independence lets us integrate each factor before summing over ancestral assignments. We can then apply the usual pruning recursion with one averaged matrix per distinct distribution. Using the same expectation on every edge still allows independent draws.

For example, let the parent be known to have state zero. In the symmetric binary process with unit exit rate, the probability of observing zero at the child is $p(t)=(1+e^{-2t})/2$. Under an exponential length of mean $1/2$, two such observations have probability $(E[p])^2=9/16$ under independent draws and $E[p^2]=7/12$ under one shared draw. The difference is $\mathrm{Var}(p)$. The [reference comparison](characters.md#sitewise-and-shared-edge-marginal-likelihoods) also treats an unknown parent.

For the gamma model the integrated transition is

$$
M_a(\mu)=E[\exp(TQ)]=(I-\mu Q/a)^{-a}.
$$

For an equal-input generator, the rate of a change to state $j$ is proportional to its stationary frequency $\pi_j$, regardless of the state of origin. There is one non-zero decay rate $\lambda$. With $f=(1+\lambda\mu/a)^{-a}$ the entries are $M_{ij}=\pi_j(1-f)+\mathbf{1}_{i=j}f$. Evaluate the exponent with `log1p` and the change probability with `expm1` to retain small positive transitions. Shape one gives the exponential result. As $a$ grows at fixed mean the duration converges to $\mu$. For directed generators, Core uses a [negative-binomial expansion and matrix powers](numerics.md#gamma-distributed-durations) to integrate the continuous distribution up to numerical precision.

For two independent gamma lengths with the same scale, their sum has that scale and the sum of their shapes. Splitting a mean into two while keeping the same shape changes the variance. Likewise, rounding or interpolating two half-edges can differ from processing the combined length.

When a binary storage root divides one unrooted edge, use a single transition on the combined edge and an identity on the unused half. In a length grid, replace a biological zero by a small positive length (default $10^{-12}$). This choice can give a change on that edge positive probability. The raw generator routines retain $P(0)=I$.

#### Reusing a table and scoring one edge

The [grid API](characters.md#branch-length-grids-and-independent-gamma-lengths) separates three operations. Exact lookup caches $P(t)$ or $M_a(t)$ for repeated values. Interpolation approximates a specified value by a convex combination of its two neighbours. Discrete integration computes $\sum_i w_i P(t_i)/\sum_i w_i$ for a specified distribution. That sum is exact for the discrete law. Choosing the conditional mean of each equal-probability gamma interval yields a quadrature approximation for a continuous law. The conditional means preserve the first moment, although replacing each interval by its mean removes variation within intervals.

A table stores $G$ keys and $G K^2$ ordinary double probabilities, with $G$ grid points and $K$ states. Every edge records a matrix pointer and the adjacent matrix's weight after an $O(\log G)$ lookup. Dense projection costs $O(K^2)$ per edge and pattern. A single possible state selects one column in $O(K)$. The reverse pass uses the transpose. Interpolation combines probabilities before taking logarithms, preserving row sums up to round-off. Logarithmic partials protect products on large trees. A transition probability that has already rounded to zero in the table remains zero. Use `CRPX_BRANCH_FIXED_LOG` with the underlying explicit generator for very rare fixed-time paths.

The table owns a copy of the root weights and its matrices. Immutable contents permit concurrent evaluation with independent workspaces. Incremental sessions retain table storage while either the accepted or proposed partials refer to it. Changing tables invalidates the cached result. Preparing a new table at every proposal can outweigh the savings from lookup. Rebuild when the generator, gamma shape or grid changes.

To compare trial lengths on one edge, separate the tree into its two parts at that edge. For pattern $h$, let $a_h,b_h$ denote the parent and child likelihood vectors excluding this transition and $c_h$ their combined log scale. The parent vector includes the root frequencies. For normalised prior weights $q_i$ and trial matrices $P_i$, define $\ell_{hi}=c_h+\log(a_h^\mathsf{T}P_i b_h)$. The conditional log probability of candidate $i$ is $\log q_i+\ell_{hi}-\log\sum_j q_j\exp(\ell_{hj})$.

Two tree passes prepare these vectors for every edge. Scoring one edge then costs $O(G K^2)$ per pattern, independent of tip count. Small products use a log sum. The snapshot retains an extra pair of log vectors only where converting a finite log weight to a double would lose precision.

For pattern multiplicities $m_h$, the independent score is $\sum_h m_h\log\sum_i q_i\exp(\ell_{hi})$. To share a candidate across characters on this edge alone, pass `SIZE_MAX` as the pattern index to `crpx_likelihood_evaluate_branch_grid()`. The score becomes $\log\sum_i q_i\exp(\sum_h m_h\ell_{hi})$. The remaining edges keep their prepared distributions in either case.

To obtain a marginal posterior for each edge under independent discrete lengths, prepare the other edges with the same integrated distribution. Their posterior lengths generally depend on one another through ancestral states. For a joint draw, sample ancestral states under the integrated model, then sample each edge conditional on its endpoints $u,v$ with weights $q_i(P_i)_{uv}$.

#### A grid with a transition error bound

To limit the absolute error of linear interpolation, bound how quickly each transition probability can bend between grid points. Let $\nu\ge\max_i(-Q_{ii})$ be an upper bound on the exit rates. A zero generator needs only the identity. Otherwise write $B=I+Q/\nu$, $x=\nu t$ and $N\sim\mathrm{Poisson}(x)$. Uniformisation represents $P(t)=E[B^N]$ as an average over random numbers of discrete steps.

Differentiating twice gives $\nu^2E[B^{N+2}-2B^{N+1}+B^N]$, bounded in absolute value by $2\nu^2$ entrywise. For $x>0$, differentiating the Poisson weights gives another expression, $\nu^2 E[((N-x)^2-N)B^N]/x^2$. Each of the two non-negative terms inside this difference has expectation at most $x$ per entry. Hence

$$
|P''_{ij}(t)|\le\nu^2\min(2,1/x)\le\frac{2\nu^2}{1/2+x}.
$$

On an interval of width $h$, linear interpolation has error at most $h^2\sup |P''_{ij}|/8$. Choose points uniform in $y=\sqrt{1/2+\nu t}$. A step $d$ in $y$ gives $\nu h=d(2y+d)$ and an error bound $d^2(1+d/\sqrt 2)^2$. For tolerance $\tau$ the largest step satisfying this bound is $2\sqrt{\tau}/(1+\sqrt{1+2\sqrt{2\tau}})$. Round the interval count upwards. The implementation checks each realised interval against the tighter curvature bound after rounding its endpoints to doubles.

This guarantee applies to absolute transition probabilities under linear interpolation in exact arithmetic. It excludes floating-point error and gives no uniform relative or log likelihood bound near zero. For a grid of gamma means one can conservatively supply $\nu'=\nu\sqrt{1+1/a}$. Differentiating $E[P(tS)]$ introduces $S^2$. The two bounds become $2\nu^2 E[S^2]$ and $\nu E[S]/t$, both covered by the corresponding bounds with $\nu'$.

#### Measurements and references

The [benchmark](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/length-grid.c) and [64 saved measurements](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/length-grid.tsv) compare likelihood calculations on prepared trees with and without tables. The synthetic rooted binary trees have either three lengths ($0.001,0.01,0.1$) or independent log-uniform lengths between the extremes. Observations stay fixed across length regimes. The models include Hasegawa–Kishino–Yano (HKY) for DNA, Le–Gascuel (LG) for proteins, Goldman–Yang (GY94) for codons and an ordered trait with 512 states.

Each time below is the median CPU time per score over three blocks after warm-up, with one worker, full partial retention disabled, GCC 14.2 and an AMD EPYC 9V74 on a shared host. Setup measures table construction separately. These measurements cover fixed-time reuse and approximation. A gamma table has the same lookup cost but a different construction cost.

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
cc -O3 -std=c17 tests/benchmarks/length-grid.c \
  $(pkg-config --cflags --libs --static curupixa-phylogenetics) -o /tmp/length-grid
/tmp/length-grid > /tmp/length-grid.tsv
```

- [Felsenstein (1981)](https://doi.org/10.1007/BF01734359) gives the pruning recursion and reversible root argument.
- [Martins, Leal and Kishino (2008)](https://doi.org/10.1371/journal.pone.0002651) use independent exponential durations across branches and positions.
- [Yang (1994)](https://doi.org/10.1007/BF00160154) describes gamma discretisation by equal-probability intervals for site rates. Here the same quadrature can act on edge durations.
- Jensen (1953), *Markoff chains as an aid in the study of Markoff processes*, gives the uniformisation representation used to derive the interpolation bound.

## Four ways to propose the same tree

When implementing Markov chain Monte Carlo (MCMC) on trees, decide what the random draw selects. A uniform draw from the distinct nearest-neighbour interchange (NNI) neighbours of an unrooted binary tree is symmetric. Choose one of $n-3$ internal edges and one of two alternative pairings. Each neighbour then has probability $1/[2(n-3)]$ in either direction. With seven tips this gives $1/8$.

In [Curupixá's topology proposal API](moves.md#proposing-a-tree-topology), the draw instead selects a cut edge, then a target edge. This lets NNI and subtree prune and regraft (SPR) share the operation for moving one side of a cut. NNI restricts the target to edges separated from the cut by one intervening edge. A different set of targets can be available after the move.

### Counting targets by hand

Take the unrooted tree `[&U] (a,(b,c),(d,(e,(f,g))));`. Use tip `a` as the reference for naming edges. The diagram groups its seven tips into the four branches incident on the central edge. A and C each contain several tips. The letters identify the same groups before and after the move.

```text
       Before, AB|CD                   After, AC|BD

   A=(b,c)       C=(e,(f,g))      A=(b,c)        B=a
          \     /                        \      /
           o---o                          o----o
          /     \                        /      \
       B=a       D=d            C=(e,(f,g))       D=d
```

An unrooted binary tree with seven tips has seven terminal and four internal edges. All eleven have at least one eligible target. For each first edge, inspect the branches adjoining either end. Every adjoining branch that leads to an internal vertex gives two targets beyond that vertex. A branch ending at a tip gives none.

For example, at the outer end of A the two branches end at `b` and `c`. At its inner end B ends at `a`, while the central edge leads to C and D. Thus A has two targets. After the move, C adjoins A and leads to two further targets, raising A's count to four. The same counting rule gives the remaining rows.

| Cut | Forward target | All eligible targets before | Inverse target | All eligible targets after |
| --- | --- | ---: | --- | ---: |
| A | C | 2 | B | 4 |
| B | D | 4 | A | 2 |
| C | A | 4 | D | 6 |
| D | B | 4 | C | 2 |

For the first row, detach A, join the other two edges at the cut and insert A on C. Undoing this requires detaching A again and inserting it on B. The ordered pair of edge choices is what the API calls a representation of the move. In the code, the two IDs for restoring the old topology are `inverse_first` and `inverse_second`.

### Two ways of calculating the Hastings correction

Suppose the state records only the branching order of the labelled tips. All four rows give the same new topology. Add their probabilities to find the marginal proposal probability, meaning the chance of getting that topology by any route. Write $T$ for the starting tree and $T'$ for the proposed tree.

$$
q(T'\mid T)=\frac{1}{11}\left(\frac12+\frac14+\frac14+\frac14\right)=\frac5{44},
\qquad
q(T\mid T')=\frac{1}{11}\left(\frac14+\frac12+\frac16+\frac12\right)=\frac{17}{132}.
$$

The marginal reverse-to-forward ratio is $17/15$. This value applies to this topology pair under the two-stage sampling rule. A uniform topology prior cancels the prior ratio in the acceptance calculation. It leaves the proposal ratio unchanged.

Curupixá reports probabilities for the particular row drawn. Write $r$ for that pair of choices, $r'$ for its inverse and $p_T(r)$ for its probability on tree $T$. With the same reference tip, each pair $(T,r)$ maps to exactly one pair $(T',r')$, and applying the inverse restores the original pair. This one-to-one correspondence is the bijection used in the acceptance calculation. It treats child order and the unrooted storage position as immaterial. An exact rollback of the stored tree, including those details, uses the edit record.

For target weight $\pi(T)$, accept the proposed row with probability

$$
\min\left(1,\frac{\pi(T')p_{T'}(r')}{\pi(T)p_T(r)}\right).
$$

Multiplying by $\pi(T)p_T(r)$ gives the smaller of the two directional weights. The same expression follows from the reverse row, so summing over paired rows gives detailed balance. In the first row the proposal factor is $1/2$. At equal target weights, drawing this row and accepting has probability $(1/22)(1/2)=1/44$. Its inverse has probability $(1/44)(1)=1/44$. This explains why the [example program](moves.md#reading-the-probabilities) can use the selected pair's correction without enumerating all routes. Applying a second correction for the marginal ratio would count the asymmetry twice.

The [enumeration test](https://github.com/leomrtns/curupixa/blob/main/tests/test_topology_proposal.c) sums all routes to each labelled topology independently. The biomc2 integration used the selected pair's correction for its inner NNI Metropolis step. Its initial proposals combining birth and death moves used separate selection rules. Their probabilities require their own derivation.

- [Hastings (1970)](https://doi.org/10.1093/biomet/57.1.97) gives the correction for a proposal with different probabilities in the two directions.
- [Green (1995)](https://doi.org/10.1093/biomet/82.4.711) gives the more general construction pairing auxiliary variables with their inverses.

## Splits and pruning

Cutting an edge divides the tips into two groups. Store either side as a bit set in a common taxon order. Taking the complement represents the same split. In comparisons of gene families, use a shared bit set (the presence mask) to take the complement only among observed species. In the [species projection](paralogs.md), copies on both sides can support two different species splits. A missing species can go on either side of either split. One mask represents all $2^r$ completions for $r$ missing species, leaving those placements undecided.

To estimate [subtree pruning and regrafting distance (dSPR)](distances.md#greedy-dspr-and-hdist-conventions), store surviving taxa in the first positions of a shrinking array of bits. Removing taxa from a split can change its smaller side, leave a single tip on one side or make it identical to another split. A pair of tips with the same internal neighbour forms a cherry. Repeatedly choosing a standard side and sorting after each shared cherry merged took most of the time in some comparisons of similar trees.

Within a tree the splits are compatible, so several merges can precede a single removal of duplicate rows. This preserved baseline scores and pruning histories. Arbitrary input rows can conflict, so reduce them after each merge. When no cherry merges, preserve row order because assignment ties can change the next group pruned.

At 500 tips the improved version reduced the comparison time for trees separated by five moves from 9,699 to 3,197 µs. For twenty moves the time fell from 21,510 to 13,886 µs. Both versions exceeded the 20-second process budget for independent 500-tip pairs, leaving their relative speed and distance unknown. On 160 small binary pairs, comparison with the historical implementation matched all Robinson–Foulds (RF) scores and 134 greedy SPR counts. Ties and stopping rules affect which taxa are pruned.

### Distance kernel experiments

At 500 tips the rooted Kendall–Colijn length endpoint took 0.55 ms per prepared comparison and the unrooted cophenetic length endpoint took 1.10 ms. Preparing both trees cost 11.9 and 7.2 ms respectively. Split matching took longer on distant trees. The [70S distance study](https://github.com/leomrtns/curupixa/tree/main/tests/benchmarks/branch-length-distances) reports the ranked trees, timings, memory and independent correctness checks.

The [distance driver](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/distance-kernels.c) and [results](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/distance-kernels.tsv) cover three choices about what work to omit. The driver measures process CPU seconds in a Linux x86-64 GCC release build and counts explicit allocations in the timed loops. A single-copy family makes within-species-pair means and minima identical. The direct route took 0.197 CPU seconds for 500 repetitions against 0.239 through general aggregation, with agreement across six aggregation policies. Bounded DNA comparison found the same ten nearest sequences in 0.051 seconds against 1.199 for 20 scans with early good matches. The gain depends on when a tight cutoff becomes available.

For a missing distance $d_{ij}$, choose two other taxa $k,l$ with all five remaining distances known. Calculate the cross sums $A=d_{ik}+d_{jl}$ and $B=d_{il}+d_{jk}$. On an additive tree the largest two of $A,B,d_{ij}+d_{kl}$ coincide. When $A\ne B$, this determines $d_{ij}=\max(A,B)-d_{kl}$. Equal cross sums give an upper bound.

Taking the smallest available bound gave mean absolute error 0.021 over the 190 single-pair omissions on a 20-tip additive example, against 2.684 for a path bound and 4.011 for an ultrametric estimate. The [completion guide](graphs.md#incomplete-distances) describes the higher cost and sensitivity to noise and repeated imputation.

## Directional reconciliation

To score every possible gene-tree root against the same rooted species tree, cut each gene edge in turn conceptually. For each side store the mapped species ancestor and accumulated costs for the component on that side. First visit children before their parents to combine each pair of child components. Then visit parents before children to combine the sister subtree with the portion outside the parent subtree. Combining the two sides of an edge gives the score for a root on that edge. This reuse is central to the biomcmc-lib and genefam-dist algorithm.

See the [duplication, loss and incomplete lineage sorting (DL/ILS) guide](reconciliation.md#recurrence-and-lineage-identity) for the two sweeps. The species index records a traversal that revisits each parent after each child (an Euler tour). Minimum depths on intervals of this tour give constant-time lowest common ancestor queries after preparation. For rooted gene trees evaluate only the declared root. An unrooted binary gene tree has $2N_g-3$ distinct edges for $N_g\ge2$ copies, counting the two children of an artificial binary root as one edge.

For $N_r$ represented species, retain those species in a rooted binary species tree and contract unary paths. Let $P$ be the total number of species edges traversed by the mapped gene edges. A rooted binary gene tree has $N_g-1-D$ speciations after accounting for $D$ duplications. Each speciation accounts for the first descent on each side, leaving $L_r=P-2(N_g-1-D)$ losses. Every induced species edge is occupied. Removing the first lineage from each of $2N_r-2$ edges gives the number of extra lineages

$$
I=P-(2N_r-2)=L_r-2D+2(N_g-N_r).
$$

The correction counts excess copies over represented species. Absent species in the full species tree do not enter $N_r$. On an uncontracted tree subtract the number of occupied edges instead. The same root must supply $D$ and $L_r$ in the identity. In a stored regression two roots give $(D,L_r,I)=(6,19,11)$ and $(5,17,11)$. Both minimise the lineage score. The independent optimum records preserve which root supplied each result. Extra lineages count crossings under a specified mapping. They cannot by themselves identify the cause of discordance.

On the full species tree, let $H$ be the number of occupied edges below the family ancestor and $L$ the full-tree loss count below that ancestor. The crossing argument gives $I=L+2(N_g-1-D)-H$. An edge is occupied exactly when the subtree below it contains at least one but fewer than all represented species. The species postorder counts these edges, and the first node that contains all represented tips is the family ancestor. Every gene-root candidate maps to that same ancestor. Its depth is the additional loss count under DynaDup’s species-root assumption. It contributes zero extra lineages above the family ancestor because a single ancestral lineage traverses each of those edges.

For example, take the species tree `((((A,B),X),Y),(C,D))` and the unrooted gene `((A,A_2),(((C_2,C),D),B))`, where a suffix denotes a second copy in that species. Roots on the A and C_2 terminal edges each have three extra lineages on the represented tree. They have seven and three respectively on the full tree. The difference comes from the two species branches suppressed when X and Y are absent.

For an event reconstruction at one root edge, orient the gene edges away from that point and read the species mappings from the retained directional summaries. For each gene edge, add one at its child's species mapping and subtract one at its parent's mapping. During a species postorder, the sum over a subtree counts exactly the gene edges entering it. A mapped gene edge with both endpoints in that subtree contributes zero to its incoming edge. This yields the explicit per-branch counts even on long unary paths, with one signed accumulator per species node during reconstruction. The [DynaDup comparison](https://github.com/leomrtns/curupixa/tree/main/tests/benchmarks/reconciliation-alternatives#fixed-species-comparison-with-dynadup) gives the experimental inputs and replay commands.

Allowing transfers requires considering several species placements for each gene component. The [duplication, transfer and loss (DTL) recurrence](dtl.md#dtl-reconciliation) retains a score for each possible placement. Undated transfers use minima outside the donor's ancestral line and descendants. For dated transfers, the two best recipients in each interval suffice to exclude the donor. Reconstructing choices from scores saves a full choice matrix. The cost is $O(GK)$ time and storage for $G$ gene nodes and $K$ prepared species states. Dividing time into intervals can make $K$ large. Exactness applies to histories starting on the root stem and excluding hidden duplications and transfer-loss chains.

### Measured effect of reuse

The [reconciliation archive](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/reconciliation-alternatives/README.md) compares both generations before API consolidation. These are median µs per evaluation on random seed 123 with species counts half the gene counts, including paralogs and missing species. Preparation is excluded. Costs for duplication, transfer and loss are 2, 3 and 1.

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

For unrooted samples, place a temporary root on the edge leading to a common reference tip. Store the side of each split excluding that tip. Either side determines the other by complementation. The number of distinct non-trivial groups is therefore identical for all choices of reference tip. See [shared rooting](summaries.md#shared-rooting) for an example.

Changing the reference tip alters the parent and child groups in the fitted conditional tables. For the empirical conditional clade distribution (CCD1) on fully resolved trees with the same tips and weights, the resulting probability of an unrooted topology is invariant. To see this, let $f_v$ denote the weighted frequency of the three groups of tips meeting at an internal vertex $v$ of the candidate, and $f_e$ the frequency of its internal edge split $e$. Every binary division contributes the frequency of its three groups divided by the frequency of its parent group. The temporary root division and the group containing all tips except the reference have frequency one. Thus for a candidate with observed divisions,

$$
p(T)=\frac{\prod_{v\ \mathrm{internal}} f_v}{\prod_{e\ \mathrm{internal}} f_e}.
$$

Both products refer only to unrooted relationships. A missing vertex division gives probability zero for every choice of reference tip. This argument uses the empirical ratios. A different model with extra conditioning or smoothing would require a separate check.

For binary reconstruction, link each observed group to its two children for each observed division. Process smaller groups first so that every child optimum is available when scoring its parent. Add the two child optima to a local term. Log support of the group gives the [HIPSTR credibility objective](summaries.md#hipstr-and-mrhipstr). Counting majority relationships before comparing log credibility gives MrHIPSTR. Log conditional probability of that specific division gives the most probable CCD1 topology. Restricting the credibility comparison to observed binary topologies gives maximum clade credibility (MCC). Combining subdivisions can yield new trees but the available divisions still constrain the search. Its cost depends on how many distinct groups and divisions occur across all trees.

A greedy draw of compatible bipartitions can reach the same topology in several orders. Its realised sequence of choices has a probability, while the topology probability requires summing over all such paths. This distinction determines which samplers can supply a proposal probability to a Metropolis–Hastings calculation.

## Phylogenetic diversity

Phylogenetic diversity (PD) sums the lengths connecting the selected tips and, on a rooted tree, the root. The [taxon guide](taxon-scores.md#selecting-a-diverse-subset) separates instability across trees from the length retained on one tree. A tip can move frequently and still contribute a long terminal edge. On a rooted tree, selecting any descendant of an edge adds that edge to the set of paths covered. Because descendant sets are nested or disjoint, a greedy choice gives an exact optimum for every feasible subset size.

For rooted selection, start at the root. For unrooted selection with a mandatory tip, start at that tip. Otherwise a farthest eligible tip from any eligible tip is a diameter endpoint. Start there with gain zero. The next choice completes a diameter. An optimum of every size of at least two can include this endpoint.

Within each rooted subtree the first selected path earns its incoming edge. Further selections earn only previously uncovered lengths. Merge the child sequences in decreasing marginal gain and add the incoming length to the first choice. Non-negative lengths preserve this order. With mandatory tips, allocate the connecting paths to those tips first, then apply the same rule to the remaining branches. This gives the maximum sum for every feasible prefix. Ties use original tip IDs.

Only the best path at each node can still gain length from the parent edge. Propagate these paths from children to parents and sort the resulting tip gains once. For $V$ vertices and $n$ tips this takes $O(V+n\log n)$ time and $O(V)$ space, including temporary storage.

Ties can permit equally good orderings with different tips. To classify a tip at a fixed size, force the opposite choice of whether to include it and optimise again. The extra search identifies indispensable taxa. Skip it when one optimum suffices.

### Taxon score measurements

Median CPU time in microseconds at 500 tips, from five timed blocks on an AMD EPYC 9V74 with GCC 14.2 and `-O3`. The [benchmark source](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/taxon-scores.c) includes reproduction commands. The [measurements](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/taxon-scores.tsv) include 50 tips, allocation requests and checksums. Each size uses one fixed-seed pair of independent histories. These are implementation comparisons on those inputs.

| Calculation | Comparison method | Current method |
| --- | ---: | ---: |
| All RF decreases | Rebuild each reduced split set, 322,212 | Compare original rows, 1,398 |
| Prepared RF | Previous hash matching 106 | Merge sorted rows 6.7 |
| Assignment distance | Previous implementation, 149,724 | Compare bits by exclusive OR and solve the assignment by Jonker–Volgenant, 37,702 |
| Rooted PD for every size | Rescan remaining paths 448 | Propagate and sort 57 |
| Unrooted PD for every size | Rescan remaining paths 399 | Propagate and sort 68 |

PD ordering uses a prepared snapshot, which cost another 15–16 microseconds. At 50 rooted tips the simple rescan was faster (3 versus 7 microseconds). For independent 50-tip trees bidirectional dSPR took 4,661 microseconds against 14 for RF decreases. At 500 tips the dSPR trial used one label swap (4,397 microseconds). It gives no timing for independent 500-tip histories. The [tests](https://github.com/leomrtns/curupixa/blob/main/tests/test_taxon_scores.c) check individual RF decreases by rebuilding and compare PD prefixes and mandatory membership with exhaustive small subsets.

## Tanglegram passes

A tanglegram shows two trees with links between corresponding tips. To minimise crossings, hold the second tree's tip order fixed and reorder the first tree. Let $r(a)$ denote the position in the second tree of the endpoint of link $a$. For two children with sets of links $A$ and $B$, putting $A$ before $B$ costs the number of pairs that appear in the opposite order,

$$
C(A,B)=\sum_{a\in A}\sum_{b\in B} [r(a)>r(b)].
$$

Each pair of links with distinct tips on the first tree contributes at exactly one node, their lowest common ancestor. Changing the order below that node leaves the two descendant sets unchanged. At each binary node choose the cheaper of $C(A,B)$ and $C(B,A)$ independently. Keep the current order on ties. A traversal from descendants to ancestors merges sorted rank lists and counts pairs in reverse order (inversions) during each merge.

With $V$ nodes, $E$ links and height $h$, a binary pass takes $O(V+Eh)$ time and $O(V+E)$ storage. Balanced trees have logarithmic height. A caterpillar can require quadratic work. For initial scoring and for passes that order children by mean rank, a Fenwick tree stores cumulative counts of link endpoints up to each rank. This takes $O(V+E\log V)$ time on binary trees.

At a polytomy with $d$ children, calculate the crossing costs for every pair of child blocks. Let $F(S)$ be the smallest cost of ordering a subset $S$ of the children. Try each child as the last member of this subset. The recurrence is $F(S)=\min_{j\in S}[F(S\setminus\{j\})+\sum_{i\in S\setminus\{j\}}C(i,j)]$ with $F(\varnothing)=0$.

The subset step takes $O(d^2 2^d)$ time and $O(2^d+d^2)$ storage. For $m$ descendant links, block comparisons and sorting for the next ancestor cost $O(dm+m\log m)$. If any node on the moving side has more than ten children, that side uses mean ranks during heuristic passes. Unary vertices and polytomies retain their degrees.

A one-sided pass solves the rooted problem exactly up to that degree limit. Two-sided global search can then enumerate just the other side. On a rooted enumerated tree, assigning tied ranks within undecided subtrees omits their internal crossings and gives a lower bound. Branches with bounds at least as high as the best score can be skipped. When neither side has an exact one-sided solver, the full search enumerates both sets of permutations and includes cuts on unrooted sides. Worst-case search is exponential for binary trees and factorial in node degrees.

With an unrooted side, moving a tip from the beginning to the end of a circular order changes only crossings incident to that tip. For each of its links add the number of larger opposite ranks and subtract the number of smaller ones. Contributions from links at the same tip cancel. This permits a linear scan of cuts for one circular order. Exploring only a subset of circular orders can still depend on storage orientation. See the [search options](tanglegrams.md#choosing-a-search) and [ranking definitions](tanglegrams.md#ranking-a-tree-sample).

### Tanglegram measurements

The table gives median search time in microseconds per pair, excluding preparation, across five passes on an AMD EPYC 9V74 with GCC 14.2 and `-O3`. The [driver and reproduction commands](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/tanglegram.c) generate binary trees from a fixed seed. The [measurements](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/tanglegram.tsv) include preparation, allocation requests, totals and pairwise comparisons with commit `db85aaf`. Mean rank sorts by average position in the other tree. Alternate repeatedly optimises one side at a time. Certify also attempts a proof of optimality.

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

A separate [fixed-order benchmark](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/taxon-scores.tsv) used a fixed permutation of 500 links. Scoring the supplied rooted layout took 4.5 µs and gave 61,575 crossings. Alternating to convergence took 182 µs and reduced the count to 56,330. Neither call allocated memory after preparation.

For 500 copies against 250 species, a fresh pair requested about 99.5 kB versus 67.7 kB previously. Sharing the reference and rebinding the workspace reduced amortised requests to 25.0 kB and 4.8 allocations per family over 20 families. These figures sum requested bytes, excluding allocator overhead and internal library allocations. Live memory and elapsed time can vary independently of allocation volume.

## Finite-branch and bounded coalescence

The [finite-population APIs](priors.md#finite-population-branches), declared in `tree_prior.h`, calculate the number of gene lineages surviving a species or locus branch and sample the times at which lineages merge. They assume one constant-size population within that branch. The calling simulator specifies its time direction, population scale and incoming gene lineages. Separate branch calls can then be composed along a rooted species or locus tree. Propagating endpoint distributions and assigning daughter loci require additional calculations.

### Lineage transition probabilities

With pairwise time scale $s$, $k$ lineages merge at total rate $\lambda_k=k(k-1)/(2s)$. The lineage count is a pure-death continuous-time Markov chain: its rate matrix has $Q_{k,k}=-\lambda_k$, $Q_{k,k-1}=\lambda_k$, and all other entries zero. Counts zero and one are absorbing. Its transition probability is $p_{n,j}(T)=[\exp(TQ)]_{n,j}$. The scale is explicit: for the usual diploid convention with time in generations, $s=2N_e$. When comparing another implementation, matching the numerical scale in its rates matters more than a parameter's name.

For distinct rates an exact spectral expression is

$$
p_{n,j}(T)=\left(\prod_{r=j+1}^n\lambda_r\right)\sum_{k=j}^n\frac{\exp(-\lambda_kT)}{\prod_{\substack{r=j\\r\ne k}}^n(\lambda_r-\lambda_k)}.
$$

The terms alternate in sign. At short durations a very small probability results from severe cancellation between larger terms. Evaluating the expression in ordinary precision can therefore yield zero or a negative result for a possible transition. Curupixá uses positive uniformisation through the shared Markov-chain evaluator in that regime. Uniformisation averages powers of a stochastic transition matrix with Poisson weights, making every summand non-negative. Ordinary arithmetic handles well-represented outputs; logarithmic arithmetic preserves rare transitions. Stable spectral sums recover small high-count tails without repeated logarithmic calculations over the whole chain.

Let $u=T/s$. A spectral sum is used when $u\ge1$, or when the ratio of its first two term magnitudes, $(n-j)(2j+1)e^{-ju}/(n+j)$, is at most one half. The remaining ratios decrease. A compensated sum then avoids the cancellation encountered at short times. Ordinary Markov outputs above $\sqrt{\texttt{DBL\_MIN}}$ can be converted directly to logs; this threshold selects a numerical method. If any remaining output needs the logarithmic Markov action, the whole vector is reevaluated that way. Each shared evaluator call stays within its documented time–rate budget.

For $d=n-j>0$, the leading short-time term is $T^d\prod_{k=j+1}^n\lambda_k/d!$. When $\lambda_nT<\texttt{DBL\_EPSILON}/4$, its relative error is bounded by $e^{\lambda_nT}-1$. Evaluating its logarithm also preserves transitions when the ratio $T/s$ itself underflows. Ordinary probabilities below the representable range become zero; a logarithm too large in magnitude for a double returns `CRPX_ERROR_OVERFLOW` with a diagnostic.

Two and three entering lineages give useful independent checks. In units with $s=1$, $p_{2,1}(T)=1-e^{-T}$ and $p_{3,1}(T)=(1-e^{-T})^2(2+e^{-T})/2$. The regression suite checks these formulas, the composition identity $p_{n,j}(a+b)=\sum_kp_{n,k}(a)p_{k,j}(b)$, zero-length branches and changes of time units over powers of two. It also verifies ordinary-sampler frequencies against the probabilities and preserves outputs after invalid parameters or random callbacks.

### Sampling times conditional on the older-end count

Suppose $n$ lineages enter and exactly $j<n$ must remain at time $T$. Write $\Delta_k$ for the wait at count $k$, for $k=n,n-1,\ldots,j+1$, and $S=\sum_k\Delta_k<T$. Conditional on the endpoint, the density of these waits is

$$
f(\Delta_n,\ldots,\Delta_{j+1}\mid N(T)=j)=\frac{\left(\prod_{k=j+1}^n\lambda_k\right)\exp\left[-\lambda_jT-\sum_{k=j+1}^n(\lambda_k-\lambda_j)\Delta_k\right]}{p_{n,j}(T)}\,\mathbb{1}(S<T).
$$

Thus the waits have the law of independent exponentials with rates $\lambda_k-\lambda_j$, conditional on their sum being below $T$. Conditioning ordinary Kingman waits on merely reaching $j$ before the boundary would give the wrong law when $j>1$: it omits the requirement of no further merger during the rest of the branch. For example, the single wait for $3\to2$ is a truncated exponential of rate $\lambda_3-\lambda_2=2/s$.

For efficient rejection sampling, use duration fractions $w_k=\Delta_k/T$ and dimensionless rates $a_k=(\lambda_k-\lambda_j)T$. Draw independent exponentials of rates $a_k+c$. Reject if their sum exceeds one; otherwise accept with probability

$$
A=\exp\left[c\left(\sum_kw_k-1\right)\right].
$$

The accepted density is proportional to $\exp(-\sum_ka_kw_k)$ on the required simplex, which gives the conditional law above. If $\sum_k1/a_k\le1$, use $c=0$. Otherwise bisection selects $c>0$ satisfying $\sum_k1/(a_k+c)=1$, with $c\le n-j$. The choice affects efficiency; the rejection factor preserves the same target law for any non-negative $c$. Proposal means are cached within each call so repeated attempts need only exponential draws and products in the ordinary range. Logarithmic means preserve physical times when their fraction of an extremely long duration underflows.

As the deadline tends to zero, the $n-j$ merger times approach ordered independent uniforms in $(0,T)$. For $d=n-j$, the expected first and last times then approach $T/(d+1)$ and $dT/(d+1)$. The proposal acceptance probability tends to $d^de^{-d}/d!$, asymptotically $1/\sqrt{2\pi d}$. Thus rare short-deadline sampling takes about $O(d^{3/2})$ expected work, including the $O(d)$ cost of each proposal. The tests check both time limits for a very rare $128\to1$ endpoint. They also compare first- and last-merger distributions at finite deadlines with analytic conditional probabilities. The two-tip bounded-tree density is numerically integrated to one.

The full-tree option `CRPX_TREE_PRIOR_BOUNDED_COALESCENT` uses $j=1$ and chooses each merging pair uniformly. Since total rates depend only on the active count, the times are independent of these pair choices, even after conditioning on the deadline. The output is logically rooted and binary, with tip ages zero. Density evaluation validates rootedness, bifurcation, positive durations and ultrametricity. Its normalising constant is $p_{n,1}(T)$; an extra stem to the deadline is omitted.

For a deadline at least one pairwise time scale into the past, completion has a well-represented probability. Bounded-density evaluation uses the ordinary probability there, so an unrepresentable logarithm for an unused high-count tail cannot reject an otherwise valid tree. Shorter deadlines use the log probability. A regression combines a small coalescent scale with the largest finite deadline to check this distinction.

### SimPhy comparison and scope

The optional [comparison script](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/coalescent.py) checks lineage probabilities against an independent high-precision spectral expression and compares SimPhy's original ordinary-precision formula on small counts. It also checks SimPhy's bounded first-merger CDF against $1-e^{-\lambda_nw}p_{n,1}(T-w)/p_{n,1}(T)$. The external SimPhy functions are compiled without modifying their bodies; a local factorial routine evaluated in double precision supplies their only GSL call. Here the reference parameter `Ne` equals Curupixá's pairwise scale in the numerical rates. The full SimPhy simulator, its arbitrary-precision alternatives and its optional numerical libraries are outside this comparison. Saved measurements and numerical errors accompany the script.

The [saved results](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/coalescent.tsv) use Curupixá `5f0f83d` and SimPhy `7710e56`, GCC 14.2 with the default CMake Release flags (`-O3 -DNDEBUG`), an AMD EPYC 9V74 and mpmath 1.3.0. Across 140 selected lineage probabilities, the largest relative error against the high-precision formula was $9.1\times10^{-13}$. For 36 first-merger CDF values, the largest absolute error was $7.5\times10^{-16}$. SimPhy's original ordinary-precision lineage formula differed from the reference by more than $10^{-8}$ relatively in 28 of its 120 comparisons, including cancellation to zero or negative values. Its bounded first-merger CDF differed by at most $1.9\times10^{-11}$ in these cases. These results describe the particular numerical routines tested.

| Operation | Entering → remaining lineages | Duration / pairwise scale | Elapsed time (ms) |
| --- | ---: | ---: | ---: |
| All lineage log probabilities | 64 → all | 0.1 | 0.105 |
| All lineage log probabilities | 512 → all | 0.01 | 475 |
| All lineage log probabilities | 512 → all | 0.1 | 70.5 |
| All lineage log probabilities | 512 → all | 1 | 4.20 |
| Conditional merger times | 16 → 1 | 0.2 | 0.00585 |
| Conditional merger times | 128 → 1 | $10^{-40}$ | 0.156 |
| Conditional merger times | 512 → 1 | $10^{-40}$ | 1.02 |

Probability timings are medians of three calls, including Python call overhead. Sampler timings are means over native blocks of 1,000 calls with seed 17031. Preparing each sampler, selecting its tilt and drawing its complete history are included. The spectral path explains the lower cost at duration/scale one. Full-vector probabilities at large counts remain much more costly than merger-time sampling; repeated simulations can retain count vectors for identical parameters. The raw file records revisions, source hashes, all timings and first- and last-merger means. Reproduction instructions are in the script; this is a small kernel comparison rather than a complete simulator benchmark.

These components leave the mapping between species, loci and gene copies with the caller. A complete multilocus coalescent must propagate distributions of lineage counts through the locus tree and condition designated daughter loci on their duplication boundaries. A forward duplication–loss history must also retain extinct loci when required. The reconstructed extant birth–death prior has different conditioning and cannot substitute for those histories. These extensions remain in the [simulation roadmap](developer.md#gene-families-their-loci-and-species-trees).

- [Kingman (1982)](https://doi.org/10.1016/0304-4149(82)90011-4) defines the exchangeable pairwise coalescent.
- Tavaré (1984), *Line-of-descent and genealogical processes, and their applications in population genetics models*, gives the finite lineage-count transition probabilities.
- [Mallo, de Oliveira Martins and Posada (2016)](https://doi.org/10.1093/sysbio/syv082) describe SimPhy's species, locus and gene simulation framework and its bounded-coalescent calculations.

## Sources and revision history

- [Tree design before consolidation](https://github.com/leomrtns/curupixa/blob/ede4b67/docs/tree-design.md) and [the later preparation changes](https://github.com/leomrtns/curupixa/commit/dd75ba5) document the separation of connectivity, traversal state and packed comparisons.
- [The native trials](https://github.com/leomrtns/curupixa/blob/main/tests/benchmarks/tree-pairs-2026-12-21/REPORT.md) include compiler flags, medians, allocation definitions, censored runs and rejected variants.
- [The reconciliation archive](https://github.com/leomrtns/curupixa/tree/main/tests/benchmarks/reconciliation-alternatives) preserves the input trees, mappings, earlier implementation, timing tables and validation outcomes.
- [Baele et al. (2025)](https://doi.org/10.1093/bioinformatics/btaf488) describe HIPSTR. The [distribution chapter](tree-distributions.md) gives the conditional clade references and Curupixá's unrooted conventions.
- [Taxon score references](taxon-scores.md#measurements-and-references) cover phylogenetic diversity, greedy optimality, pruning and agreement. [Tanglegram references](tanglegrams.md#references) cover inversion counting and search complexity.
