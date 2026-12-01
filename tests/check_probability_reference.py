#!/usr/bin/env python3
"""Optional independent checks against SciPy and high-precision mpmath.

Install scipy and mpmath separately; neither is a runtime library dependency.
Pass the absolute path to the built core shared library as the first argument.
A phylogenetics shared library also works where dependency symbols are visible.
"""
import sys,ctypes as c,math,random
from pathlib import Path
import scipy.special as s
import mpmath as mp
lib=c.CDLL(str(Path(sys.argv[1]).resolve()))
for n,k in [('pgamma',3),('qgamma',3),('pnorm',3),('qnorm',3),('dweibull',3),('pweibull',3),('qweibull',3),('dlogis',3),('plogis',3),('qlogis',3)]:
 f=getattr(lib,'crpx_'+n);f.argtypes=[c.c_double]*k+[c.c_bool];f.restype=c.c_double
rng=random.Random(321);worst=0;bad=[]
for i in range(5000):
 a=10**rng.uniform(-5,5);x=a*10**rng.uniform(-3,2)
 actual=lib.crpx_pgamma(x,a,1,True);reference=s.gammainc(a,x)
 if not math.isfinite(actual):bad.append((a,x,actual,'nonfinite log CDF'));continue
 if reference>1e-290:
  expected=math.log(reference);error=abs(actual-expected)/max(1,abs(expected));worst=max(error,worst)
  if not math.isfinite(actual) or error>3e-11:bad.append((a,x,actual,expected))
print('5000 CDF grid worst relative log error',worst,'failures',bad[:5]);assert not bad
bad=[]
for i in range(1000):
 a=10**rng.uniform(-2,5);p=10**rng.uniform(-200,-.0001)
 actual=lib.crpx_qgamma(p,a,1,False);expected=s.gammaincinv(a,p)
 if not math.isfinite(actual) or actual<0:bad.append((a,p,actual,expected));continue
 if expected>1e-290 and (not math.isfinite(actual) or abs(actual/expected-1)>5e-10):bad.append((a,p,actual,expected))
print('1000 quantile grid failures',bad[:5]);assert not bad
mp.mp.dps=70
for lp in [-1000,-1e6]:
 q=lib.crpx_qnorm(lp,0,1,True);recovered=mp.log(mp.erfc(-mp.mpf(q)/mp.sqrt(2))/2)
 assert abs(float(recovered)-lp)<max(1,abs(lp))*3e-16
print('high precision log-normal tails passed')

# The portable log-gamma implementation must work where lgamma_r is absent.
# Compare both log magnitude and sign; Γ itself can overflow or underflow long
# before its logarithm does. Use scaled absolute log error near Γ's roots.
lib.crpx_lgammafn.argtypes = [c.c_double, c.POINTER(c.c_int)]
lib.crpx_lgammafn.restype = c.c_double


def loggamma(value):
    """Read both documented outputs using an independently owned sign pointer."""
    sign = c.c_int(0)
    result = lib.crpx_lgammafn(value, c.byref(sign))
    return result, sign.value


def check_loggamma(value, expected, expected_sign):
    """Use log-scale tolerance while requiring finite and signed results."""
    actual, sign = loggamma(value)
    if math.isinf(expected):
        assert actual == expected, (value, actual, expected)
        error = 0
    else:
        assert math.isfinite(actual), (value, actual, expected)
        error = abs(actual - expected) / max(1, abs(expected))
        assert error < 2e-14, (value, actual, expected, error)
    assert sign == expected_sign, (value, sign, expected_sign)
    return error


worst_loggamma = 0
loggamma_cases = [.5, 1, 2, 3, 16, 32, math.nextafter(32, math.inf),
                  100, 1e9, 1e100, 2.55e305, 2.56e305]
for _ in range(12000):
    value = 10 ** rng.uniform(-290, 300)
    # Above 2**52 every negative double is an integer pole. Poles have separate
    # C tests; here test reflection only where non-integral values are possible.
    if rng.randrange(2) and value < 2 ** 52:
        value = -value
    if value < 0 and value == math.floor(value):
        continue
    loggamma_cases.append(value)
for value in loggamma_cases:
    expected = float(s.gammaln(value))
    # Some SciPy releases also misidentify signs for large negative arguments;
    # high-precision sinpi supplies the reflection sign without that limitation.
    expected_sign = 1 if value > 0 else int(mp.sign(mp.sinpi(mp.mpf(value))))
    worst_loggamma = max(worst_loggamma,
                         check_loggamma(value, expected, expected_sign))
print(len(loggamma_cases), 'log-gamma SciPy cases worst scaled error', worst_loggamma)

# SciPy currently overflows gammaln at the smallest positive and negative
# subnormal doubles. High precision supplies an independent oracle there and
# next to poles, where evaluating sin(pi*x) directly loses significant digits.
tiny = float.fromhex('0x0.0000000000001p-1022')
high_precision_cases = [tiny, -tiny, 1e-310, -1e-310,
                        math.nextafter(1., 0.), math.nextafter(1., math.inf),
                        math.nextafter(2., 0.), math.nextafter(2., math.inf),
                        -.5, -1.5, -2.5, -100.5]
for pole in (-1., -2., -10., -1000., -1e12):
    high_precision_cases.extend((math.nextafter(pole, 0.),
                                 math.nextafter(pole, -math.inf)))
for value in high_precision_cases:
    exact_value = mp.mpf(value)  # Preserve the exact input double, not decimal text.
    expected = float(mp.re(mp.loggamma(exact_value)))
    expected_sign = 1 if value > 0 else int(mp.sign(mp.sinpi(exact_value)))
    check_loggamma(value, expected, expected_sign)
print(len(high_precision_cases), 'high-precision log-gamma near-pole/subnormal cases passed')
