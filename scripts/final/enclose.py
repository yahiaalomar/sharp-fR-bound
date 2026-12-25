"""Rigorous enclosures used by r11 (K), r12 (complete histories) and r13 (extra fluid). Derivation and list of trusted components: docs/certificate_K.md.
Shares no code, no arithmetic library and no method with r02_certificate.py (historical numerical evidence).

Arithmetic: intervals (lo, hi) of Python integers in units of 2^-P; every rounding is a floor (lo) or a ceiling (hi). exp is a Taylor sum with remainder.
ODE: Taylor polynomial per step with arbitrary integer coefficients; its defect is bounded over the WHOLE step with interval Taylor models; Gronwall
bounds the distance to the exact solution of  E u'' + (E'/2-E) u' + E' u = -S  in the sup norm of (u, u').  Nothing non-rigorous enters a bound:
approximate numbers are only used as trial polynomials and trial parameters."""
import math
from fractions import Fraction
from itertools import zip_longest
P = 400; ONE = 1 << P
class NotCertified(Exception): pass
def need(ok, what):
    """every condition of a proof goes through here (unlike assert it cannot be switched off with python -O)"""
    if not ok: raise NotCertified(what)
fl = lambda n: n >> P
ce = lambda n: -((-n) >> P)
def I(a, b=None): return (a, a if b is None else b)
def rat(s):
    """exact decimal string -> interval"""
    q = Fraction(s)*ONE; return (q.numerator//q.denominator, -((-q.numerator)//q.denominator))
def num(s):
    """trial number: a decimal string rounded to ONE exact multiple of 2^-P (a point, not an enclosure)"""
    q = Fraction(s)*ONE; n = q.numerator//q.denominator; return (n, n)
def add(*v): return (sum(x[0] for x in v), sum(x[1] for x in v))
def neg(x): return (-x[1], -x[0])
def sub(x, y): return (x[0]-y[1], x[1]-y[0])
def mul(x, y):
    if x[0] >= 0 and y[0] >= 0: return (x[0]*y[0] >> P, ce(x[1]*y[1]))
    q = (x[0]*y[0], x[0]*y[1], x[1]*y[0], x[1]*y[1]); return (fl(min(q)), ce(max(q)))
def smul(k, x): return (k*x[0], k*x[1]) if k >= 0 else (k*x[1], k*x[0])
def sdiv(x, k): return (x[0]//k, -((-x[1])//k))
def div(x, y):
    need(y[0] > 0, 'division by an interval containing 0'); q = [(a << P, b) for a in x for b in y]; return (min(a//b for a, b in q), max(-((-a)//b) for a, b in q))
def mag(x): return max(abs(x[0]), abs(x[1]))
def hull(x, y): return (min(x[0], y[0]), max(x[1], y[1]))
def _exp(n):
    """interval containing exp(n/2^P)"""
    k = max(0, abs(n).bit_length()-P+8); y = (n >> k, -((-n) >> k)); s = t = (ONE, ONE); j = 0
    while mag(t) > 1: j += 1; t = sdiv(mul(t, y), j); s = add(s, t)
    s = (s[0]-4, s[1]+4)                                        # |y|<2^-7: the omitted tail is below 2|t| <= 2 units
    for _ in range(k): s = mul(s, s)
    return s
def exp(x): return (_exp(x[0])[0], _exp(x[1])[1])
def ln(s):
    """interval for ln of a decimal string; the mpmath value is only a guess and is verified with exp"""
    import mpmath as mp; mp.mp.prec = P+40; q = rat(s); g = int(mp.floor(mp.log(mp.mpf(s))*ONE)); e = 1 << 24; r = (g-e, g+e); need(_exp(r[0])[1] <= q[0] and _exp(r[1])[0] >= q[1], 'logarithm'); return r
flo = lambda n: float(n/ONE) if abs(n) < ONE << 900 else float('inf')                      # nearest double: descriptive only
flup = lambda n: math.nextafter(n/ONE, math.inf) if abs(n) < ONE << 900 else math.inf        # double above n/ONE: n/ONE is correctly rounded, one step up is safe
fldn = lambda n: -flup(-n)                                                                 # double below n/ONE
mid = lambda x: (x[0]+x[1])//2
# ---- polynomials / Taylor models in t in [0,H]; the last coefficient may enclose a t-dependent remainder
def der(c): return [smul(k, c[k]) for k in range(1, len(c))]
def padd(*p):
    """sum of polynomials of ANY lengths. A missing coefficient is exactly 0, so the sum has the length of the longest summand and no term, in particular no
    remainder coefficient, is lost. (zip would stop at the shortest summand.) If each summand encloses its function at t, so does the sum."""
    return [add(*c) for c in zip_longest(*p, fillvalue=(0, 0))]
def pmul(a, b, n, H):
    """product folded to degree n; the overflow goes into the coefficient of t^n using |t|<=H"""
    o = [(0, 0)]*(n+1)
    for i, x in enumerate(a):
        if x == (0, 0): continue
        for j, y in enumerate(b):
            z = mul(x, y)
            if i+j <= n: k = i+j
            else:
                k = n; w = mag(z)
                for _ in range(i+j-n): w = ce(w*H)
                z = (-w, w)
            o[k] = (o[k][0]+z[0], o[k][1]+z[1])
    return o
def ev(c, t):
    s = (0, 0)
    for x in reversed(c): s = add(mul(s, t), x)
    return s
def rng(c, lo, hi):
    """range of sum c_k t^k for lo<=t<=hi (mean-value form of 2nd order after a Taylor shift). Coefficients are true intervals of one polynomial"""
    m = (lo+hi)//2; r = max(m-lo, hi-m); c = list(c); n = len(c); s = (m, m); out = c[0]; k = min(4, n)
    for i in range(k):                                          # Taylor shift, only the first k coefficients are needed exactly
        for j in range(n-2, i-1, -1): c[j] = add(c[j], mul(s, c[j+1]))
    out = c[0]; w = ONE
    for i in range(1, n): 
        if i == k: break
        w = ce(w*r); e = mul(c[i], (-w, w) if i % 2 else (0, w)); out = add(out, e)
    if n > k:                                                   # rest: sum_{i>=k} |c_i(shifted)| r^i, c still holds partially shifted values -> finish the shift
        for i in range(k, n):
            for j in range(n-2, i-1, -1): c[j] = add(c[j], mul(s, c[j+1]))
            w = ce(w*r); e = ce(mag(c[i])*w); out = (out[0]-e, out[1]+e)
    return out
class Background:
    """a^-3, a^-4 and X on one segment, as functions of s = N - N_left; a_left = aL (interval)"""
    def __init__(b, aL3, aL4, m, r, X, extra=()): b.a3, b.a4, b.m, b.r, b.X, b.extra = aL3, aL4, m, r, X, extra      # extra: further source shapes (s,n) -> coefficients; they do not enter E
    def tm(b, s, n):
        """Taylor coefficients 0..n at s (interval allowed) of a^-3, a^-4, X"""
        e3, e4 = mul(b.a3, exp(neg(smul(3, s)))), mul(b.a4, exp(neg(smul(4, s)))); A, B = [e3], [e4]
        for k in range(1, n+1): A.append(sdiv(smul(-3, A[-1]), k)); B.append(sdiv(smul(-4, B[-1]), k))
        return A, B, b.X(s, n), *[f(s, n) for f in b.extra]
    def model(b, s0, H, n):
        A, Z = b.tm((s0, s0), n), b.tm((s0, s0+H), n); A = [p[:n]+[z[n]] for p, z in zip(A, Z, strict=True)]; E = [add(mul(b.m, x), mul(b.r, y), z) for x, y, z in zip(*A[:3], strict=True)]; return A, E
    def point(b, s):
        """E, E', E'' at the single point s, directly from the functions (no Taylor model in t, no remainder)"""
        c = [add(mul(b.m, x), mul(b.r, y), z) for x, y, z in zip(*b.tm((s, s), 2)[:3], strict=True)]; return c[0], c[1], smul(2, c[2])
    def derived(b, s0, H, E):
        """Taylor models on the step [s0,s0+H] of E', E'', G = E'/2-E, R = 12E+3E', R' = 12E'+3E'' from the model of E. All combined models of the proofs are built here.
        E = sum_{k<n} e_k t^k + r(t) t^n with r(t) in E[n]; E' has degree n-1 and E'' degree n-2, so the sums have unequal lengths and are formed with padd.
        Two conditions, both necessary for a valid model, are enforced at run time: no coefficient is missing, and at t = 0, H/4, H/2, H every model meets the direct
        enclosure of the true value (width ~1e-117). They guard against programming errors; the enclosure itself follows from the construction."""
        E1 = der(E); E2 = der(E1); G = padd([sdiv(x, 2) for x in E1], [neg(x) for x in E]); R = padd([smul(12, x) for x in E], [smul(3, x) for x in E1]); R1 = padd([smul(12, x) for x in E1], [smul(3, x) for x in E2])
        need(len(G) == len(R) == len(E) and len(R1) == len(E1) == len(E)-1, 'a coefficient of a combined model is missing')
        for t in (0, H//4, H//2, H):
            e, e1, e2 = b.point(s0+t)
            for name, c, v in (("E", E, e), ("E'", E1, e1), ("E''", E2, e2), ("G", G, sub(sdiv(e1, 2), e)), ("R", R, add(smul(12, e), smul(3, e1))), ("R'", R1, add(smul(12, e1), smul(3, e2)))): w = ev(c, (t, t)); need(w[0] <= v[1] and v[0] <= w[1], f'the model of {name} excludes the true value')
        return E1, E2, G, R, R1
class Steps:
    """rigorous solutions of E u''+(E'/2-E)u'+E'u = -S_i on [0,L] (L interval) for several (initial data, source) pairs"""
    def __init__(q, bg, L, init, sources, n=34, h=ONE >> 4):
        q.bg, q.L, q.st, m = bg, L, [], len(init); s0 = 0; y = [[mid(v) for v in w] for w in init]; er = [max(max(v[1]-v[0] for v in w), 0)+1 for w in init]; q.minE, q.maxR1, q.maxh, q.minR = 1 << 9999, -(1 << 9999), -(1 << 9999), 1 << 9999
        while s0 < L[1]:
            H = min(h, L[1]-s0); T, E = bg.model(s0, H, n+4); E1, E2, G, _, R1m = bg.derived(s0, H, E)
            rE, rE1 = rng(E, 0, H), rng(E1, 0, H); need(rE[0] > 0, 'E > 0'); hh = div(sdiv(rE1, 2), rE); lam = max(ONE, mag(sub(hh, (ONE, ONE)))+mag(smul(2, hh))); R1 = rng(R1m, 0, H); q.minE = min(q.minE, rE[0]); q.maxR1 = max(q.maxR1, R1[1]); q.maxh = max(q.maxh, hh[1]); q.minR = min(q.minR, add(smul(12, rE), smul(3, rE1))[0])
            src = sources(T); pol = []; Em, E1m, Gm = [mid(v) for v in E], [mid(v) for v in E1], [mid(v) for v in G]; grow = _exp(ce(lam*H))[1]; new = []
            for i in range(m):
                S = src[i]; u = [y[i][0], y[i][1]]; Sm = [mid(v) for v in S] if S else None
                for j in range(n-1):                            # trial Taylor coefficients (plain integers, no rigour needed)
                    z = -(Sm[j] << P) if S else 0
                    for k in range(1, j+1): z -= Em[k]*(j-k+2)*(j-k+1)*u[j-k+2]
                    for k in range(j+1): z -= Gm[k]*(j-k+1)*u[j-k+1]+E1m[k]*u[j-k]
                    u.append(z//((j+2)*(j+1)*Em[0]))
                c = [(v, v) for v in u]; d = pmul(E, der(der(c)), n+2, H); d1 = pmul(G, der(c), n+2, H); d2 = pmul(E1, c, n+2, H); D = [add(a, b_, e) for a, b_, e in zip(d, d1, d2, strict=True)]
                if S:
                    S = list(S); D = [add(a, S[k]) if k < len(S) else a for k, a in enumerate(D)]; w = ONE
                    for k in range(len(D), len(S)):
                        w = mag(S[k]); 
                        for _ in range(k-len(D)+1): w = ce(w*H)
                        D[-1] = add(D[-1], (-w, w))
                tot, w = 0, ONE
                for a in D: tot += ce(mag(a)*w); w = ce(w*H)
                res = -((-(tot << P))//rE[0]); er[i] = ce((er[i]+ce(H*res))*grow)+1; pol.append((c, er[i]))
                if s0+H < L[1]: v0, v1 = ev(c, (H, H)), ev(der(c), (H, H)); y[i] = [mid(v0), mid(v1)]; er[i] += max(v0[1]-v0[0], v1[1]-v1[0])+1
            q.st.append((s0, H, pol, E)); s0 += H
    def at(q, s, i):
        """enclosures of u_i, u_i' at s (interval inside one step)"""
        for s0, H, pol, E in q.st:
            if s0 <= s[0] and s[1] <= s0+H: c, e = pol[i]; t = sub(s, (s0, s0)); return tuple(add(ev(k, t), (-e, e)) for k in (c, der(c)))
        raise ValueError
    def combo(q, w):
        """per step: polynomial and error radius of sum w_i u_i (w_i intervals)"""
        for s0, H, pol, E in q.st:
            n = len(pol[0][0]); c = [(0, 0)]*n; e = 0
            for (p, er), k in zip(pol, w, strict=True): c = [add(a, mul(k, b)) for a, b in zip(c, p, strict=True)]; e += ce(er*mag(k))
            yield s0, H, c, e, E
def below(f, H, depth=40):
    """certify f(lo,hi) < 0 (upper bound over the subcell) on all of [0,H] by bisection; returns the largest upper bound and the number of subcells"""
    todo, worst, k = [(0, H, 0)], -(1 << 9999), 0
    while todo:
        lo, hi, d = todo.pop(); v = f(lo, hi)
        if v < 0: worst = max(worst, v); k += 1
        elif d > depth: return None, k
        else: m = (lo+hi)//2; todo += [(lo, m, d+1), (m, hi, d+1)]
    return worst, k
def cpl(p, zc1, extra=None, OR='9.1e-5'):
    """CPL segment starting at 1+z = zc1 (decimal string): returns X(s,n) and a_left^-3, a_left^-4. extra = matter deficit x moved from dust into X"""
    w0, wa, Om = map(rat, p); q = rat(zc1); q2 = mul(q, q); a3, a4 = mul(q2, q), mul(q2, q2); L = ln(zc1); ai = div((ONE, ONE), q); Od = sub(sub((ONE, ONE), Om), rat(OR)); al = add((ONE, ONE), w0, wa); xOm = mul(rat(extra), Om) if extra else None
    def X(s, n):
        a = mul(ai, exp(s)); N = sub(s, L); g = [smul(3, mul(wa, a))]; [g.append(sdiv(g[-1], k)) for k in range(1, n+1)]; g[0] = sub(sub(g[0], smul(3, mul(al, N))), smul(3, wa)); g[1] = sub(g[1], smul(3, al)); y = [mul(Od, exp(g[0]))]
        for k in range(1, n+1): y.append(sdiv(add(*[smul(j, mul(g[j], y[k-j])) for j in range(1, k+1)]), k))
        if xOm:
            e = mul(xOm, mul(a3, exp(neg(smul(3, s))))); y[0] = add(y[0], e)
            for k in range(1, n+1): e = sdiv(smul(-3, e), k); y[k] = add(y[k], e)
        return y
    return X, a3, a4, L, Om, rat(OR)
def dec(n, k, up):
    """outward decimal string of an endpoint"""
    s = 10**k; v = -((-n*s) >> P) if up else (n*s) >> P; return f"{'-' if v < 0 else ''}{abs(v)//s}.{abs(v) % s:0{k}d}"
