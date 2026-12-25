# Probability and random streams

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`.

| Guide | Public headers | Calls to start with |
| --- | --- | --- |
| [Random streams](#random-streams-and-reproducibility) | [random_stream.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/random_stream.h) | `crpx_rng_stream_init()`, `crpx_rng_stream_range()` |
| [Densities, tails, quantiles and draws](#probability-kernels-and-provenance) | [prob_distribution.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/prob_distribution.h) | `crpx_pnorm_tail()`, `crpx_qgamma()`, `crpx_discrete_sampler_new()` |

## Random streams and reproducibility

Initialise a stream once per independent sequence. A stable job ID gives repeatable draws regardless of worker scheduling. A seed of zero is deterministic here. See [context seeds and jumps](generators.md#generators-and-hashes) for the other seed convention and disjoint blocks.

```c
#include <curupixa/core.h>

crpx_status draw_category (crpx_rng_stream *stream, size_t *index)
{
  /* Initialise the caller's stream once with crpx_rng_stream_init (&rng, 123, 0). */
  const double weights[] = {1, 3, 6};
  crpx_discrete_sampler_t table = NULL;
  crpx_status status = crpx_discrete_sampler_new (weights, 3, &table);
  /* Keep the table for repeated draws. Index 2 has probability 0.6. */
  if (status == CRPX_OK) status = crpx_discrete_sampler_sample (table, stream, index);
  crpx_discrete_sampler_free (table);
  return status;
}
```

Walker alias sampling takes linear preparation and constant work per draw. `crpx_discrete_sampler_pdf()` retrieves a category probability. To draw directly from standard families, call `crpx_rng_norm()`, `crpx_rng_lnorm()`, `crpx_rng_gamma()` or `crpx_rng_pois()`.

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

For bounded integer draws, xoshiro256++ streams use multiply-high reduction with rejection. Core uses a full-width product where available and 32-bit limbs elsewhere. See [generator choices](generators.md#generators-and-hashes) for context-based alternatives.

For a one-word SplitMix64 stream, assign a seed directly to the caller-owned `uint64_t` word, then pass its address to `crpx_splitmix_uniform()`, `crpx_splitmix_normal()`, `crpx_splitmix_gamma()` or `crpx_splitmix_trunc_normal()`. The single word holds the complete state, including for normal draws. The truncated normal has support $[0,\infty)$. The SplitMix gamma sampler uses unit scale. The gamma distribution functions take an explicit rate. Invalid parameters and exhausted rejection attempts return NaN.

The SplitMix normal draws the radial uniform before the angular one. For gamma shape below one, the augmented gamma draw precedes its uniform correction. Earlier versions left the order within these products to the compiler. Runs that used the opposite order can therefore change.

Give each worker a separate mutable stream. Reproducing floating-point variates requires matching the generator, call sequence and floating-point environment. Transcendental functions can round differently across platforms. Use these streams for simulation.

## Probability kernels and provenance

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

The prefixes `d`, `p` and `q` select density or discrete probability, cumulative probability and quantile. For example, `crpx_pnorm_tail(3, 0, 1, true, true)` gives the log upper tail above three standard deviations. `crpx_qnorm(p, 0, 1, true)` takes a log probability as input. Use `crpx_logspace_add()` and `crpx_logspace_sub()` for sums and differences in log space.

| Suffix | Parameters |
| --- | --- |
| `norm`, `lnorm` | Mean and standard deviation on the normal or log scale |
| `gamma`, `chisq` | Shape and rate, or degrees of freedom. `crpx_discrete_gamma()` returns category means |
| `pois` | Mean count |
| `exp`, `exp_dt` | Positive rate $\lambda$. For `exp_dt` supply an integer maximum $m\ge0$ for probability proportional to $e^{-\lambda d}$ on $d=0,\ldots,m$ |
| `weibull`, `logis` | Shape and scale, or location and scale |

Log-gamma is portable to MSVC as well as Unix toolchains. It uses standard `tgamma` on `[1/2,32]`, recurrence for smaller positive arguments, and the Stirling expansion through inverse power 11 for larger arguments. Reflection handles negative non-integers, with the sine argument reduced before evaluation and a logarithmic near-pole form for subnormal distances. The sign is computed locally: no `lgamma_r` symbol or process-global `signgam` is required. The expansion is an original implementation of the mathematical formula in [DLMF 5.11.1](https://dlmf.nist.gov/5.11.E1), using Bernoulli-number ratios, not copied numerical source. Poles and non-finite values follow the documented `crpx_lgammafn` contract.

### Source provenance

| Files | Current source and method |
| --- | --- |
| `probability_special_internal.c`, `probability_coefficients_internal.h` | C17 adaptation of the inverse-normal rational approximation and Temme gamma expansion from SciPy/Xsf commit `31177fd9a458539cf05c04d215341245d0245e53`. The coefficient tables and adapted calculations are BSD-3-Clause; SciPy and Stephen L. Moshier notices are retained in `LICENSES/`. Gamma series, continued fractions, log-tail evaluation and bracketed inversion follow the mathematical definitions below. |
| `prob_distribution.c`, `probability_sampling.c` | Public compatibility functions and libm operations, with random-state consumers in a separate object so scalar-only static clients do not pull in RNG implementations. Previously added Curupixa alias sampling and gamma categories are retained. Normal sampling now uses the polar method; Poisson sampling uses product inversion below mean 10 and Hoermann PTRS above it. Gamma sampling retains the Marsaglia–Tsang method. |
| `probability_extra.c` | New closed-form exponential, Weibull and logistic calculations, plus chi-square wrappers over gamma. These implementations were written for Curupixa. |
| `index_arrangement.c` | Newly written lexicographic permutation/combination traversal and composition. Permutation validation uses a bit set for up to 64 elements and a membership array for larger inputs; combination validation is linear. The public types and function parameters remain available. |
| `quasi_random.c`, `quasi_sequence.c` | The context-based interface now calls the independently implemented checked sequence module. Prime bases are generated there. The historical GSL/Trolltech constants file, including its disabled copied block, has been removed. |

SciPy/Xsf and Cephes notices accompany the [MIT distribution](history.md#mit-transition-and-incorporated-code). The [source history](history.md#mit-relicensing-feasibility-audit) records the earlier R and GSL kernels.

- NIST DLMF. [Gamma series and fractions](https://dlmf.nist.gov/8.25), [uniform asymptotics](https://dlmf.nist.gov/8.12) and [normal error functions](https://dlmf.nist.gov/7.2).
- [Marsaglia and Tsang (2000)](https://doi.org/10.1145/358407.358414). Gamma random variates.
- Hörmann (1993), *The transformed rejection method for generating Poisson random variables*, Insurance: Mathematics and Economics 12, 39–45. Poisson PTRS sampling.

### Numerical behaviour

Gamma CDFs use direct lower or upper calculations and a uniform expansion around the large-shape transition. Quantiles use a bracketed log-tail solver with safeguarded higher-order steps. Normal CDFs use libm erfc, with a log-tail expansion after ordinary probabilities underflow. The inverse normal accepts log probabilities directly, including values far below the range of ordinary probabilities. `crpx_pgamma_tail()` and `crpx_pnorm_tail()` expose direct upper tails so callers need not subtract from a rounded value of one.

The regression tests check extreme log tails against independent fixtures and identities relating the distributions.

When reproducing older simulations, record the library version. Revisions to normal, gamma and Poisson sampling changed how many random numbers each draw consumes. The [Halton constructor](containers.md#low-discrepancy-numbers) accepts dimensions 1 to 2048. For compatibility, the original Halton variant reverses coordinate order. Use the constructors to initialise the index and sequence objects they own.

### Validation and timing

The optional script `tests/check_probability_reference.py` compares 5,000 gamma log CDF points and 1,000 gamma quantiles against SciPy, and checks extreme normal log tails with mpmath. The checked shape range for that comparison is `1e-5..1e5`; the worst observed scaled log-CDF error was `1.15e-14`. Larger-shape regression fixtures were calculated separately from high-precision defining series, rather than treating a reference library as infallible. In particular, the lower gamma log probability at shape `1e9`, argument `999000000` is approximately `-504.70739622249588484486`.

Local comparisons against commit `16a1862` showed substantial gains for Poisson generation: 20,000 draws took approximately 0.0012 versus 0.0066 seconds at mean 1, 0.0048 versus 0.0128 at mean 10, 0.0036 versus 0.0361 at mean 1,000, and 0.0033 versus 0.2257 at mean one million. Normal/gamma CDF performance improved or remained comparable in the mixed scalar cases tried. Some inverse-normal and inverse-gamma cases were slower, often by roughly 20–40%; timing varied between runs.
