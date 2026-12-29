# Signal transforms and cross-correlation

[Core](core.md) · Include `<curupixa/core.h>` and link `curupixa::core`. See [transforms.h](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/transforms.h) for the array sizes and declarations.

| Input and objective | Entry points |
| --- | --- |
| [Compare ordered vectors at all offsets](#lag-scores-and-convolution) or apply a linear filter | `crpx_cross_correlate()`, `crpx_convolve()` |
| [Measure the magnitude and phase of periodic components](#fourier-transforms) | `crpx_fft()`, `crpx_fft_real()`, `crpx_fft_real_inverse()` |
| [Express observations in an orthogonal basis](#cosine-and-walsh-hadamard-transforms) | `crpx_dct()`, `crpx_walsh_hadamard()` |
| [Repeat transforms without reallocating scratch](#workspaces-and-errors) | `crpx_transform_workspace_new()`, `crpx_transform_workspace_free()` |

## Lag scores and convolution

For sequences of $n$ and $m$ observations, a lag $\tau$ pairs observation $i$ of the first sequence with observation $i+\tau$ of the second, using zero-based indices. Supply a row-major matrix for each sequence with the same $d$ features per row. The example locates a matching pair of rows one position later in the second sequence.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  /* Each row has two features. There are 2 + 4 - 1 possible lags. */
  double x[] = {1,0, 0,1};
  double y[] = {0,0, 1,0, 0,1, 0,0};
  double scores[5];
  if (crpx_cross_correlate(x, 2, y, 4, 2, NULL, scores) != CRPX_OK) return 1;

  /* Lag zero is stored at index n-1. Keep the first maximum. */
  int best = 0;
  for (int j = 1; j < 5; ++j)
    if (scores[j] > scores[best]) best = j;
  printf("Lag %d, sum of dot products %.1f\n", best - 1, scores[best]);

  /* A two-sample moving average with zeros beyond the signal ends. */
  double signal[] = {2,4,6}, kernel[] = {0.5,0.5}, smooth[4];
  if (crpx_convolve(signal, 3, kernel, 2, NULL, smooth) != CRPX_OK) return 1;
  printf("Filtered %.1f %.1f %.1f %.1f\n", smooth[0], smooth[1], smooth[2], smooth[3]);
  return 0;
}
```

The best lag is $+1$ with score 2. For each lag from $1-n$ through $m-1$, `scores[n-1+lag]` contains the sum of dot products over the overlapping rows,
$$
C(\tau)=\sum_{i:\,0\le i<n,\,0\le i+\tau<m} x_i^\top y_{i+\tau}.
$$
With $d=1$ this is ordinary unnormalised cross-correlation. With unit-length rows each dot product is a cosine similarity. The sum depends on the number of overlapping rows, which is $\min(n,m-\tau)-\max(0,-\tau)$. Divide by this count for a mean and consider a minimum overlap before comparing means. A single pair can give a perfect mean. No centring or scaling is implicit.

For `crpx_convolve()` the output instead contains $\sum_i x_i y_{j-i}$ at index $j$, with samples outside each array taken as zero. The example gives $1,3,5,3$. Both operations require separate storage for $n+m-1$ output doubles.

### How lag scores are computed

Direct summation uses little work if the shorter input has at most eight scalar observations or sixteen vector observations. Above these implementation thresholds, the calculation uses a fast Fourier transform (FFT) with zero padding to the next power of two $P\ge n+m-1$. Padding separates the ends of each sequence and gives the linear result. For feature $a$, let $X_a$ and $Y_a$ be the transforms of the two columns. All offsets follow from a single inverse transform after summing the products over features,
$$
C=\mathcal F^{-1}\!\left(\sum_{a=1}^d\overline{X_a}\,Y_a\right).
$$
Negative lags occur at the end of the inverse transform. The returned array puts them first. Convolution uses $XY$ without conjugation. These identities hold up to floating-point round-off. Recheck near ties directly when choosing a single offset is consequential.

The implementation packs one column from each input as the real and imaginary parts of a complex signal. If its transform is $Z$, then $X_k=(Z_k+\overline{Z_{-k}})/2$ and $Y_k=(Z_k-\overline{Z_{-k}})/(2i)$, with indices taken modulo $P$. When channel magnitudes differ, multiplying one by a power of two and the other by its reciprocal improves numerical separation. The products retain their scale. Processing one feature pair at a time needs $O(P)$ temporary storage and $O(dP\log P)$ time. Direct summation takes $O(dnm)$ time and constant scratch.

For an [affine alignment](affine.md) a promising lag suggests a diagonal $j-i=\tau$. The lag score assumes a constant displacement across the overlap. Insertions and deletions change the displacement, so an alignment restricted to a band around this diagonal can miss the best path. Global alignment also needs both endpoints inside the band.

### Short signals

For two inputs of eight scalar samples each, direct summation took 0.20 microseconds per call and the FFT implementation took 0.39. For two inputs each with 16 rows of 16 features, the corresponding times were 3.39 and 8.53 microseconds. The maximum absolute difference across all lags was below $2.2\times10^{-14}$. These measurements support the conservative cut-offs above. The crossover also depends on hardware, dimensions and padding.

To reproduce the comparison, set the local `threshold` in `linear_product()` to zero in a second build to force the FFT. Fill the flattened inputs at zero-based index $i$ with $\sin(0.11i)$ and $\cos(0.12i)$. The times are medians of 11 alternating blocks after warm-up, with 10,000 scalar calls or 1,000 vector calls per block, using GCC 14.2 `-O3` and a single AMD EPYC 9V74 core. Reusing the workspace avoids allocations after warm-up. The direct calculation requires constant scratch and the FFT calculation reserves $2P+1$ complex numbers for these sizes.

## Fourier transforms

For $n$ regularly spaced samples, frequency bin $k$ represents $k$ cycles in the observation window of length $n$ sample intervals. With complex input `crpx_complex`, use `.re` and `.im` for real and imaginary components. `crpx_fft()` computes the discrete Fourier transform with `inverse=false` and its inverse with `inverse=true`. Both arrays have $n$ entries and may coincide. For the forward and inverse conventions respectively,
$$
X_k=\sum_{j=0}^{n-1}x_j e^{-2\pi i jk/n},\qquad
x_j=\frac{1}{n}\sum_{k=0}^{n-1}X_k e^{2\pi i jk/n}.
$$
For real samples, the negative-frequency bins are conjugates of the positive-frequency bins. Allocate just $\lfloor n/2\rfloor+1$ complex entries for the real transform, keeping the samples and spectrum separate. The inverse needs the original $n$ because even and odd lengths can give the same number of stored bins.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  double x[] = {3,2,1,2}, centred[4];
  crpx_complex spectrum[3];
  crpx_transform_workspace *work = NULL;
  if (crpx_transform_workspace_new(&work) != CRPX_OK) return 1;
  crpx_status s = crpx_fft_real(x, 4, work, spectrum);
  if (s == CRPX_OK) {
    /* The zero-frequency bin is the sum. Remove the mean in frequency space. */
    printf("Mean %.1f\n", spectrum[0].re / 4);
    spectrum[0].re = 0;
    s = crpx_fft_real_inverse(spectrum, 4, work, centred);
  }
  crpx_transform_workspace_free(work);
  if (s != CRPX_OK) return 1;
  printf("First centred sample %.1f\n", centred[0]);
  return 0;
}
```

The mean is 2 and the first centred sample is 1. Bin zero (direct current, or DC) and bin $n/2$ for even lengths (the Nyquist frequency) must have zero imaginary part. The real transform sets those components to zero. The inverse checks them. Interior bins store the original complex coefficients without amplitude doubling.

### Arbitrary transform lengths

For powers of two, the iterative Cooley–Tukey FFT combines pairs of shorter transforms. An even and an odd sample sequence can share one half-length complex transform for real data. For other lengths, including primes, Bluestein's identity $2jk=j^2+k^2-(j-k)^2$ expresses the forward transform as
$$
X_k=c_k\sum_j(x_j c_j)\overline{c_{k-j}},\qquad c_j=e^{-\pi i j^2/n}.
$$
This is a convolution with a quadratic phase sequence, also called a chirp. The implementation embeds its positive and negative lags in a power-of-two array of length at least $2n-1$. Only this internal convolution uses padding. The returned transform retains the requested $n$-sample frequency grid. Both algorithms take $O(n\log n)$ time and $O(n)$ scratch, with a larger constant for the convolution.

## Cosine and Walsh-Hadamard transforms

Use the orthonormal discrete cosine transform (DCT) when nearby samples tend to be similar. The first coefficients describe slow variation along the supplied order. For embeddings, the order of observations may have this meaning even when the order of features within a row is arbitrary.

```c
#include <curupixa/core.h>
#include <stdio.h>

int main(void)
{
  double x[] = {1,2,3,4}, h[] = {1,2,3,4};
  if (crpx_dct(x, 4, false, NULL, x) != CRPX_OK) return 1;
  /* Retain only the constant component, then reconstruct in place. */
  x[1] = x[2] = x[3] = 0;
  if (crpx_dct(x, 4, true, NULL, x) != CRPX_OK) return 1;
  if (crpx_walsh_hadamard(h, 4) != CRPX_OK) return 1;
  printf("Reconstruction %.1f, first contrast %.1f\n", x[0], h[1]);
  return 0;
}
```

The reconstructed samples all equal the mean, 2.5. `crpx_dct()` uses type II in the forward direction and its transpose, type III, for the inverse. With $a_0=1/\sqrt n$ and $a_k=\sqrt{2/n}$ for $k>0$, the forward coefficients are
$$
D_k=a_k\sum_{j=0}^{n-1}x_j\cos\!\left(\frac{\pi(j+1/2)k}{n}\right).
$$
Reordering the even-indexed samples followed by the odd-indexed samples in reverse order reduces this calculation to a length-$n$ FFT and phase rotation. The cost is $O(n\log n)$ time and $O(n)$ scratch. Removing coefficients loses squared signal energy equal to the sum of their squares.

`crpx_walsh_hadamard()` mixes samples using sums and differences in natural Sylvester order. Starting with $H_1=[1]$, the normalised transform at twice the length is
$$
H_{2n}=\frac{1}{\sqrt{2}}\begin{pmatrix} H_n & H_n \\ H_n & -H_n \end{pmatrix}.
$$
In the example the first contrast is $(1-2+3-4)/2=-1$. Applying the transform twice restores the input. Only powers of two are supported. The calculation runs in place in $O(n\log n)$ time with constant scratch.

## Workspaces and errors

All inputs are finite doubles with positive sizes. The application owns the input and output buffers. For a single call pass `NULL` for temporary scratch. For repeated calculations use `crpx_transform_workspace_new()` and `crpx_transform_workspace_free()` as in the Fourier example. Each worker needs its own mutable workspace. The internal arrays grow on demand and retain their capacity until freed. Repeated transforms of the same length reuse the roots of unity and, when needed, the transformed chirp. A convolution or correlation can reuse the chirp storage for its spectral products.

Check for `CRPX_OK` before reading results. Invalid dimensions or samples, impossible storage sizes, allocation failures and non-finite results produce an error status and a diagnostic. Discard outputs on error, including in-place outputs. Finite input values near the limits of double precision can overflow intermediate transforms. Rescale such signals before use.

### References

- [Cooley and Tukey (1965)](https://doi.org/10.1090/S0025-5718-1965-0178586-1) describe the factorisation of a discrete Fourier transform into shorter transforms.
- [Bluestein (1970)](https://doi.org/10.1109/TAU.1970.1162132) derives the convolution for arbitrary transform lengths.
- [Katoh et al. (2002)](https://doi.org/10.1093/nar/gkf436) use FFT cross-correlation to locate candidate regions for sequence alignment in MAFFT.
- [Ahmed, Natarajan and Rao (1974)](https://doi.org/10.1109/T-C.1974.223784) introduce the discrete cosine transform.
- [Sylvester (1867)](https://doi.org/10.1080/14786446708639886) describes the recursive construction of the sign matrices underlying the Walsh–Hadamard transform.
