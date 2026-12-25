"""Rational brackets for the true values of E, E', E'', G = E'/2-E, R = 12E+3E', R' = 12E'+3E''. Used only by tests/test_enclosures.py.
Independent of scripts/final/enclose.py: only fractions.Fraction, closed formulas for the derivatives, own exp and ln. A bracket (lo, hi) satisfies lo <= true value <= hi;
end points are rounded outwards to multiples of 2^-600, so a bracket is about 2^200 times narrower than one unit of enclose.py."""
from fractions import Fraction as Q
D = 1 << 600
out = lambda lo, hi: (Q(lo.numerator*D//lo.denominator, D), Q(-(-hi.numerator*D//hi.denominator), D))
add = lambda *v: (sum(x[0] for x in v), sum(x[1] for x in v))
def mul(a, b): p = [x*y for x in a for y in b]; return out(min(p), max(p))
c = lambda k, a: mul((Q(k), Q(k)), a)
def _exp(x):
    """rational x >= 0: Taylor sum of x/2^k <= 1/2 with the tail bounded by twice the first omitted term, then k squarings"""
    k = 0
    while x/2**k > Q(1, 2): k += 1
    y = x/2**k; lo = hi = Q(1); tl = th = Q(1); n = 0
    while th > Q(1, D): n += 1; tl, th = out(tl*y/n, th*y/n); lo += tl; hi += th
    r = out(lo, hi+2*th)
    for _ in range(k): r = mul(r, r)
    return r
def exp(v):
    f = lambda x: _exp(x) if x >= 0 else (lambda r: out(1/r[1], 1/r[0]))(_exp(-x)); return f(v[0])[0], f(v[1])[1]
def ln(q):
    """2 artanh((q-1)/(q+1)) for rational q > 1; the tail is below the last term times z^2/(1-z^2)"""
    z = (q-1)/(q+1); s, t, n = Q(0), z, 1
    while t > Q(1, D): s += Q(t.numerator*D//t.denominator, D)/n; t *= z*z; t = Q(-(-t.numerator*D//t.denominator), D); n += 2
    return out(2*s-Q(1, 1 << 500), 2*(s+t/(1-z*z))+Q(1, 1 << 500))
NAMES = ('E', "E'", "E''", 'G', 'R', "R'")
def combine(e, e1, e2): return dict(zip(NAMES, (e, e1, e2, add(c(Q(1, 2), e1), c(-1, e)), add(c(12, e), c(3, e1)), add(c(12, e1), c(3, e2))), strict=True))
def dust(s): x = exp((-3*s, -3*s)); return combine(x, c(-3, x), c(9, x))
class CPL:
    """E(a) = Om a^-3 + Or a^-4 + X, X = Od a^(-3(1+w0+wa)) exp(-3wa(1-a)), at a = e^s/zc1"""
    def __init__(q, w0, wa, Om, zc1, Or='9.1e-5'): q.w0, q.wa, q.Om, q.Or = map(Q, (w0, wa, Om, Or)); q.L = ln(Q(zc1)); q.zc1 = Q(zc1)
    def __call__(q, s):
        es = exp((s, s)); a = c(1/q.zc1, es); i = out(1/a[1], 1/a[0]); i3 = mul(i, mul(i, i)); m, r = c(q.Om, i3), c(q.Or, mul(i3, i)); N = add((s, s), c(-1, q.L)); k = -3*(1+q.w0+q.wa)
        X = c(1-q.Om-q.Or, exp(add(c(k, N), (-3*q.wa, -3*q.wa), c(3*q.wa, a)))); g2 = c(3*q.wa, a); g1 = add((k, k), g2)               # X'/X = g1, (X'/X)' = g2
        return combine(add(m, r, X), add(c(-3, m), c(-4, r), mul(X, g1)), add(c(9, m), c(16, r), mul(X, add(mul(g1, g1), g2))))
class Complete:
    """radiation + dust + X above z = 2.33, X from the formula in the manuscript (Sec. 7.3) in t = (N_c-N)/Delta: X constant for t >= 1. s = N-N_c"""
    def __init__(q, w0, wa, Om, x, delta='0.1'):
        q.cpl = CPL(w0, wa, Om, '3.33'); q.x, q.Dl = Q(x), Q(delta); q.i3 = (Q('3.33')**3,)*2; o = q.cpl; v = o(Q(0)); i4 = Q('3.33')**4; m, r = o.Om*Q('3.33')**3, o.Or*i4; d = q.x*m                    # deficit moved from dust into X
        q.X, q.X1, q.X2 = add(v['E'], (d-m-r,)*2), add(v["E'"], (3*m+4*r-3*d,)*2), add(v["E''"], (9*d-9*m-16*r,)*2); q.md, q.r = (1-q.x)*m, r
    def __call__(q, s):
        t = min(-s/q.Dl, Q(1)); D = q.Dl; X = add(q.X, c(-D*(t-t**3+t**4/2), q.X1), c(D*D*(t**2/2-2*t**3/3+t**4/4), q.X2)); X1 = add(c(1-3*t**2+2*t**3, q.X1), c(-D*(t-2*t**2+t**3), q.X2)); X2 = add(c(-(-6*t+6*t**2)/D, q.X1), c(1-4*t+3*t**2, q.X2))
        m, r = c(q.md, exp((-3*s, -3*s))), c(q.r, exp((-4*s, -4*s))); return combine(add(m, r, X), add(c(-3, m), c(-4, r), X1), add(c(9, m), c(16, r), X2))
