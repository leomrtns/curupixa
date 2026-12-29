# Probability and random streams

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

Use a probability function to evaluate a specified distribution, for example the chance of exceeding a threshold. To simulate observations from that distribution, initialise a random stream and pass it to each sampling call. Core requires no global initialisation.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Random streams](#random-streams-and-reproducibility) | [random_stream.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/random_stream.h) | `crpx_rng_stream_init()`, `crpx_rng_stream_range()` |
| [Densities, tails, quantiles and draws](#probability-kernels-and-provenance) | [prob_distribution.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/prob_distribution.h) | `crpx_pnorm_tail()`, `crpx_qgamma()`, `crpx_discrete_sampler_new()` |

## Random streams and reproducibility

Initialise a stream once per independent sequence. A stable job ID gives repeatable draws regardless of worker scheduling. A seed of zero is deterministic here. See [context seeds and jumps](generators.md#generators-and-hashes) for the other seed convention and disjoint blocks.

For repeated draws from a finite list of categories, prepare a Walker alias table. The table stores a probability threshold and an alternative category for each position. Use `crpx_discrete_sampler_size()` to allocate one counter per category, including categories with zero weight. After choosing a position uniformly, a second draw determines whether to keep that category or use its alternative. Preparation takes linear time in the number of categories. Each subsequent draw takes constant expected time.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main (void)
{
  /* Relative weights 1, 3 and 6 give probabilities 0.1, 0.3 and 0.6. */
  const double weights[] = {1, 3, 6};
  crpx_discrete_sampler_t table = NULL;
  crpx_status s = crpx_discrete_sampler_new (weights, 3, &table);
  crpx_rng_stream rng;
  crpx_rng_stream_init (&rng, 123, 0);
  /* Look up the normalised probability without advancing the stream. */
  double probability;
  if (!s) s = crpx_discrete_sampler_get_probability (table, 2, &probability);
  size_t hits = 0;
  for (size_t i = 0; !s && i < 1000; ++i) {
    size_t index;
    s = crpx_discrete_sampler_sample (table, &rng, &index);
    if (!s && index == 2) ++hits;  /* Count the third category. */
  }
  crpx_discrete_sampler_free (table);
  if (!s) printf ("Third category in %zu of 1000 draws, expected %.1f\n", hits, 1000 * probability);
  return s != CRPX_OK;
}
```

The third category has probability $6/(1+3+6)=0.6$, so the expected count in 1,000 draws is 600. Each draw returns a zero-based category index. To draw directly from a normal, lognormal, gamma or Poisson distribution, call `crpx_rng_norm()`, `crpx_rng_lnorm()`, `crpx_rng_gamma()` or `crpx_rng_pois()` respectively.

For repeated draws, use `crpx_rng_stream_fill()` for raw 64-bit words, `crpx_rng_stream_fill_double()` for uniforms in $[0,1)$ and `crpx_rng_stream_fill_range()` for integers below a positive bound. They produce exactly the sequence and final state of repeated `crpx_rng_stream_next()`, `crpx_rng_stream_double()` and `crpx_rng_stream_range()` calls. Supply a separate output buffer of the requested length. Each call takes linear expected time and constant scratch. Argument errors leave the stream and outputs unchanged.

```c
#include <curupixa/random_stream.h>

crpx_status resample (uint64_t seed, uint64_t replicate, uint64_t indices[100])
{
  /* A global replicate number stays the same when the number of workers changes. */
  crpx_rng_stream stream;
  crpx_rng_stream_init (&stream, seed, replicate);
  /* Select 100 rows with replacement. Every index is between 0 and 99. */
  return crpx_rng_stream_fill_range (&stream, 100, 100, indices);
}
```

Initialise even when the seed is zero. A stream whose four words are all zero would remain trapped at zero and could stall rejection sampling. `crpx_rng_stream_valid()` checks for a non-null address and at least one nonzero word. Use it on initialised or restored states only. For disjoint blocks use [ordinary and long jumps](generators.md#random-streams).

For a uniform integer below a bound, Curupixá multiplies a xoshiro256++ draw by that bound. It uses the high half of the product and rejects some draws to avoid bias. Platforms without a full-width product compute it in 32-bit parts. See [generator choices](generators.md#generators-and-hashes) for context-based alternatives.

For a one-word SplitMix64 stream, assign a seed directly to the caller-owned `uint64_t` word, then pass its address to `crpx_splitmix_uniform()`, `crpx_splitmix_normal()`, `crpx_splitmix_gamma()` or `crpx_splitmix_trunc_normal()`. The single word holds the complete state, including for normal draws. The truncated normal has support $[0,\infty)$. The SplitMix gamma sampler uses unit scale. The gamma distribution functions take an explicit rate. Invalid parameters and exhausted rejection attempts return NaN.

To generate a SplitMix64 normal variate, Curupixá draws a uniform value for the radius before drawing one for the angle. For a gamma shape $a<1$, it draws from a gamma distribution of shape $a+1$ before drawing a uniform variate for the correction. Earlier versions left the order within these products to the compiler. Runs that used the opposite order can therefore change.

Give each worker a separate mutable stream. Reproducing floating-point variates requires matching the generator, call sequence and floating-point environment. Transcendental functions can round differently across platforms. Use these streams for simulation.

## Probability kernels and provenance

For a random variable $X$, the cumulative distribution function (CDF) gives $F(x)=P(X\le x)$. A quantile at probability $p$ is the smallest value for which $F(x)\ge p$. The `d` functions below give a probability at a discrete value or a probability density at a continuous value. For example, the probability of observing at most five events when the Poisson mean is three is `crpx_ppois(5, 3, false)`.

| Distribution | Density or discrete probability | Cumulative probability | Quantile |
| --- | --- | --- | --- |
| Normal | `crpx_dnorm()` | `crpx_pnorm()` | `crpx_qnorm()` |
| Lognormal | `crpx_dlnorm()` | `crpx_plnorm()` | `crpx_qlnorm()` |
| Gamma | `crpx_dgamma()` | `crpx_pgamma()` | `crpx_qgamma()` |
| Chi-square | `crpx_dchisq()` | `crpx_pchisq()` | `crpx_qchisq()` |
| Poisson | `crpx_dpois()` | `crpx_ppois()` | `crpx_qpois()` |
| Exponential | `crpx_dexp()` | `crpx_pexp()` | `crpx_qexp()` |
| Discrete truncated exponential | `crpx_dexp_dt()` | `crpx_pexp_dt()` | `crpx_qexp_dt()` |
| Weibull | `crpx_dweibull()` | `crpx_pweibull()` | `crpx_qweibull()` |
| Logistic | `crpx_dlogis()` | `crpx_plogis()` | `crpx_qlogis()` |

The final Boolean argument selects natural logarithms. For example, `crpx_pnorm_tail(3, 0, 1, true, true)` gives the log upper tail above three standard deviations. `crpx_qnorm(p, 0, 1, true)` takes a log probability as input. Use `crpx_logspace_add()` and `crpx_logspace_sub()` for sums and differences in log space.

| Suffix | Parameters |
| --- | --- |
| `norm`, `lnorm` | Mean and standard deviation on the normal or log scale |
| `gamma`, `chisq` | Shape and rate, or degrees of freedom. `crpx_discrete_gamma()` returns category means |
| `pois` | Mean count |
| `exp`, `exp_dt` | Positive rate $\lambda$. For `exp_dt` supply an integer maximum $m\ge0$ for probability proportional to $e^{-\lambda d}$ on $d=0,\ldots,m$ |
| `weibull`, `logis` | Shape and scale, or location and scale |

For small $x$, use `crpx_log1p(x)` for $\log(1+x)$ and `crpx_expm1(x)` for $e^x-1$ to retain precision near zero. When the linear term cancels, `crpx_log1pmx(x)` computes $\log(1+x)-x$ directly using a series for $|x|\le 1/8$.

Use `crpx_gammafn(x)` for $\Gamma(x)$ itself. For large positive arguments the result can overflow even when the logarithm is finite. Use `crpx_lgammafn(x, &sign)` for the natural logarithm of the absolute value of the gamma function. Pass `NULL` for the second argument when the sign is irrelevant.

For `crpx_lgammafn()` on both Microsoft Visual C++ and Unix toolchains Curupixá uses standard `tgamma` on `[1/2,32]`, recurrence for smaller positive arguments, and the Stirling expansion through inverse power 11 for larger arguments. Reflection handles negative non-integers, with the sine argument reduced before evaluation and a logarithmic near-pole form for subnormal distances. Computing the sign locally avoids dependencies on `lgamma_r` and process-wide `signgam`. Curupixá implements the expansion from [DLMF 5.11.1](https://dlmf.nist.gov/5.11.E1) using Bernoulli-number ratios. Poles and non-finite values follow the documented `crpx_lgammafn` contract.

### Source provenance

| Files | Current source and method |
| --- | --- |
| `probability_special_internal.c`, `probability_coefficients_internal.h` | C17 adaptation of the inverse-normal rational approximation and Temme gamma expansion from SciPy/Xsf commit `31177fd9a458539cf05c04d215341245d0245e53`. The coefficient tables and adapted calculations use the BSD-3-Clause licence. SciPy and Stephen L. Moshier notices are retained in `LICENSES/`. The numerical notes below describe the choice of tail, series expansion and inversion method. |
| `prob_distribution.c`, `probability_sampling.c` | Curupixá retains the original distribution functions, alias sampling and gamma categories. Separating sampling lets static clients use scalar probabilities without linking random generators. Sampling uses the polar method for normal variates, the Marsaglia–Tsang method for gamma variates and either product inversion (mean below 10) or Hörmann’s transformed rejection algorithm (mean at least 10) for Poisson variates. |
| `probability_extra.c` | Closed-form exponential, Weibull and logistic calculations, plus chi-square wrappers over gamma. These implementations were written for Curupixa. |
| `index_arrangement.c` | Lexicographic traversal and composition of permutations, and enumeration of combinations. Permutation validation uses a bit set for up to 64 elements and a membership array for larger inputs. Checking a combination takes linear time. The public types and function parameters remain available. |
| `quasi_random.c`, `quasi_sequence.c` | The context-based interface now calls the independently implemented checked sequence module. Prime bases are generated there. The historical GSL/Trolltech constants file, including its disabled copied block, has been removed. |

SciPy/Xsf and Cephes notices accompany the [MIT distribution](history.md#mit-transition-and-incorporated-code). The [source history](history.md#mit-relicensing-feasibility-audit) records the earlier R and GSL kernels.

- NIST DLMF. [Gamma series and fractions](https://dlmf.nist.gov/8.25), [uniform asymptotics](https://dlmf.nist.gov/8.12) and [normal error functions](https://dlmf.nist.gov/7.2).
- [Marsaglia and Tsang (2000)](https://doi.org/10.1145/358407.358414). Gamma random variates.
- Hörmann (1993), *The transformed rejection method for generating Poisson random variables*, Insurance: Mathematics and Economics 12, 39–45. Poisson sampling by transformed rejection (PTRS).

### Numerical behaviour

Use `crpx_pgamma_tail()` or `crpx_pnorm_tail()` to compute an upper tail directly when subtracting the lower tail from one would lose precision. For gamma probabilities, Curupixá evaluates the requested tail and uses a uniform expansion for large shape parameters near the mean. For gamma quantiles it solves for the argument on the log probability scale, keeping the solution bracketed between two bounds. Normal probabilities use the maths library’s `erfc` function with an expansion for log probabilities when ordinary probabilities underflow. The inverse normal accepts log probabilities directly, including values far below the range of ordinary probabilities.

Regression tests compare extreme log probabilities with independently calculated values and check identities relating the distributions.

When reproducing older simulations, record the library version. Revisions to normal, gamma and Poisson sampling changed how many random numbers each draw consumes. The [Halton constructor](containers.md#low-discrepancy-numbers) accepts dimensions 1 to 2048. For compatibility, the original Halton variant reverses coordinate order. Use the constructors to initialise the index and sequence objects they own.

### Validation and timing

The optional script `tests/check_probability_reference.py` compares 5,000 gamma log CDF values and 1,000 gamma quantiles against SciPy and checks extreme normal log probabilities with mpmath. The shape parameter ranges from $10^{-5}$ to $10^5$. For reference probabilities above $10^{-290}$, the largest absolute error in the log CDF divided by $\max(1,|\log F_\mathrm{ref}|)$ was `1.15e-14`. Additional high-precision series calculations cover larger shapes. For example, the lower gamma log probability at shape `1e9`, rate 1 and argument `999000000` is approximately `-504.70739622249588484486`.

Local timings for 20,000 Poisson draws varied with the mean.

| Mean | Revision `16a1862` (seconds) | Revised sampling (seconds) |
| ---: | ---: | ---: |
| 1 | 0.0066 | 0.0012 |
| 10 | 0.0128 | 0.0048 |
| 1,000 | 0.0361 | 0.0036 |
| 1,000,000 | 0.2257 | 0.0033 |

Normal and gamma CDF timings improved or remained comparable in the mixed scalar cases tested. Some normal and gamma quantile calculations took roughly 20–40% longer. Timings varied between runs.
