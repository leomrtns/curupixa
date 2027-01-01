#!/usr/bin/env python3
"""Optional finite-branch comparison; needs an installed shared Curupixa, mpmath and a SimPhy checkout.

python3 tests/benchmarks/coalescent.py --prefix /tmp/curupixa-install \
    --simphy /tmp/SimPhy --out /tmp/coalescent.tsv

SimPhy stays outside the repository. Its two numerical functions are compiled
unaltered in a temporary library with a local factorial shim for the small
counts tested here. No GSL/MPFR or SimPhy dependency enters Curupixa.
Timings include Python/ctypes call overhead and are exploratory.
"""
import argparse
import csv
import ctypes as C
import hashlib
import math
from pathlib import Path
import platform
import re
import statistics
import subprocess
import tempfile
import time

import mpmath as mp


def run(*args):
    return subprocess.check_output(args, text=True).strip()


def extract_function(source, name):
    match = re.search(r"(?m)^double " + name + r"\s*\([^;]+?\)\s*\{", source)
    if not match:
        raise ValueError(f"Cannot find {name} in the supplied SimPhy source")
    start = match.start()
    depth = 1
    position = match.end()
    while depth:
        depth += (source[position] == "{") - (source[position] == "}")
        position += 1
    return source[start:position]


def high_precision_probability(initial, final, duration):
    # Tavaré's finite pure-death transition formula. Factorials and summation
    # use independently chosen precision rather than machine recurrence.
    with mp.workdps(80 + int(initial * max(0, -math.log10(duration)))):
        t = mp.mpf(duration)
        common = mp.factorial(initial) * mp.factorial(initial - 1)
        common /= mp.factorial(final) * mp.factorial(final - 1)
        terms = []
        for k in range(final, initial + 1):
            coefficient = (-1)**(k-final) * (2*k-1) * mp.factorial(k+final-2)
            coefficient /= mp.factorial(k-final) * mp.factorial(initial-k) * mp.factorial(initial+k-1)
            terms.append(common * coefficient * mp.exp(-mp.mpf(k*(k-1))*t/2))
        result = mp.fsum(terms)
        if result <= 0:
            raise ArithmeticError("Increase oracle precision")
        return +result, float(mp.log(result))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", required=True, type=Path)
    parser.add_argument("--simphy", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]
    libdir = next(args.prefix.resolve().rglob("libcurupixa_inference.so")).parent
    reference = (args.simphy / "src/num_methods.c").read_text()
    functions = "\n".join(extract_function(reference, name) for name in
                          ["OriginalProbCoalFromXtoYLineages", "CdfBoundedCoalescent"])
    harness = r'''
#include <curupixa/tree_prior.h>
#include <curupixa/random_stream.h>
#include <math.h>
static double gsl_sf_fact (unsigned n) {
  double value = 1;
  for (unsigned i = 2; i <= n; ++i) value *= i;
  return value;
}
typedef struct { crpx_rng_stream stream; size_t calls; } draws;
static double uniform (void *state) {
  draws *source = state;
  ++source->calls;
  return crpx_rng_stream_double (&source->stream);
}
int sample_summary (size_t n, size_t final, double duration, size_t repetitions, double *out) {
  draws source = {.calls = 0};
  crpx_rng_stream_init (&source.stream, 17031, 0);
  double times[CRPX_COALESCENT_MAX_LINEAGES], first = 0, last = 0;
  for (size_t i = 0; i < repetitions; ++i) {
    crpx_status status = crpx_coalescent_sample_branch_merger_times_given_final_count (
        n, final, duration, 1, uniform, &source, times, n - final);
    if (status != CRPX_OK) return status;
    first += times[0] / duration / repetitions;
    last += times[n - final - 1] / duration / repetitions;
  }
  out[0] = first; out[1] = last; out[2] = (double)source.calls / repetitions;
  return CRPX_OK;
}
'''
    rows = []
    with tempfile.TemporaryDirectory(prefix="curupixa-coalescent-") as temporary:
        source = Path(temporary) / "reference.c"
        shared = Path(temporary) / "reference.so"
        source.write_text(harness + functions)
        subprocess.run(["cc", "-std=c17", "-O3", "-shared", "-fPIC", str(source),
                        "-I" + str(args.prefix.resolve() / "include"), "-L" + str(libdir),
                        "-Wl,-rpath," + str(libdir), "-lcurupixa_inference", "-lcurupixa_core",
                        "-lm", "-o", str(shared)], check=True)
        reference_lib = C.CDLL(str(shared))
        library = C.CDLL(str(libdir / "libcurupixa_inference.so"))
        probabilities = library.crpx_coalescent_compute_lineage_count_probabilities
        probabilities.argtypes = [C.c_size_t, C.c_double, C.c_double, C.c_bool, C.POINTER(C.c_double), C.c_size_t]
        legacy = reference_lib.OriginalProbCoalFromXtoYLineages
        legacy.argtypes = [C.c_int, C.c_int, C.c_double, C.c_int]
        legacy.restype = C.c_double
        legacy_cdf = reference_lib.CdfBoundedCoalescent
        legacy_cdf.argtypes = [C.c_double, C.c_int, C.c_int, C.c_double]
        legacy_cdf.restype = C.c_double

        def evaluate(n, duration):
            values = (C.c_double * (n+1))()
            status = probabilities(n, duration, 1, True, values, n+1)
            if status:
                raise RuntimeError((n, duration, status))
            return list(values)

        cases = [(n, t) for n in [2, 3, 8, 16, 64] for t in [1e-5, .01, .1, .5, 1, 4]]
        cases += [(512, t) for t in [.01, .1, .5, 1]]
        for n, duration in cases:
            values = evaluate(n, duration)
            for final in sorted({1, 2, max(1, n//2), n-1, n}):
                oracle, oracle_log = high_precision_probability(n, final, duration)
                error = math.expm1(values[final] - oracle_log)
                if abs(error) > 1e-10:
                    raise AssertionError((n, final, duration, "Curupixa relative error", error))
                rows.append(dict(operation="lineage_probability", initial=n, final=final, duration=duration,
                                 curupixa_log=values[final], oracle_log=oracle_log, relative_error=error,
                                 simphy_value=legacy(n, final, duration, 1) if n <= 64 else "factorial_range"))

        for n in [2, 3, 8, 16]:
            for duration in [.1, 1, 4]:
                p_full, _ = high_precision_probability(n, 1, duration)
                for fraction in [.1, .5, .9]:
                    wait = duration * fraction
                    p_left, _ = high_precision_probability(n, 1, duration-wait)
                    with mp.workdps(100):
                        oracle = float(1 - mp.exp(-mp.mpf(n*(n-1))*wait/2) * p_left / p_full)
                    log_ratio = -n*(n-1)*wait/2 + evaluate(n, duration-wait)[1] - evaluate(n, duration)[1]
                    current = -math.expm1(log_ratio)
                    if abs(current-oracle) > 2e-12:
                        raise AssertionError((n, duration, wait, "First-merger CDF", current, oracle))
                    rows.append(dict(operation="conditioned_first_merger_cdf", initial=n, final=1,
                                     duration=duration, fraction=fraction, curupixa_value=current,
                                     oracle_value=oracle, absolute_error=current-oracle,
                                     simphy_value=legacy_cdf(wait, n, 1, duration)))

        for n in [16, 64, 128, 512]:
            for duration in [.01, .1, .5, 1]:
                timings = []
                for repeat in range(3):
                    start = time.perf_counter()
                    evaluate(n, duration)
                    timings.append(time.perf_counter()-start)
                rows.append(dict(operation="all_lineage_logs_timing", initial=n, duration=duration,
                                 seconds=statistics.median(timings), repetitions=3))
        sampler = reference_lib.sample_summary
        sampler.argtypes = [C.c_size_t, C.c_size_t, C.c_double, C.c_size_t, C.POINTER(C.c_double)]
        for n, final, duration in [(3, 2, .2), (16, 1, .2), (128, 1, 1e-40), (512, 1, 1e-40)]:
            summary = (C.c_double * 3)()
            repetitions = 1000
            start = time.perf_counter()
            status = sampler(n, final, duration, repetitions, summary)
            if status:
                raise RuntimeError((n, final, duration, "sampler", status))
            rows.append(dict(operation="conditioned_times_timing", initial=n, final=final, duration=duration,
                             seconds=(time.perf_counter()-start)/repetitions, repetitions=repetitions,
                             mean_first_fraction=summary[0], mean_last_fraction=summary[1], draws_per_sample=summary[2]))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w") as handle:
        for name, value in [("curupixa_revision", run("git", "-C", str(root), "rev-parse", "HEAD")),
                            ("simphy_revision", run("git", "-C", str(args.simphy), "rev-parse", "HEAD")),
                            ("platform", platform.platform()), ("compiler", run("cc", "--version").splitlines()[0]),
                            ("mpmath", mp.__version__), ("sampler_seed", "17031")]:
            handle.write(f"# {name}: {value}\n")
        for path in ["src/coalescent.c", "src/ctmc.c", "src/tree_prior.c", "include/curupixa/tree_prior.h"]:
            handle.write(f"# sha256 {path}: {hashlib.sha256((root/path).read_bytes()).hexdigest()}\n")
        writer = csv.DictWriter(handle, sorted({key for row in rows for key in row}), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved {len(rows)} checks and measurements to {args.out}")


if __name__ == "__main__":
    main()
