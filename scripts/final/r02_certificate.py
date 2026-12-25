"""STATUS: HISTORICAL NUMERICAL EVIDENCE, NOT A STRICT PROOF. The proof is r11_certificate.py. Reasons (docs/PRE_REVIEW_VERIFICATION.md, sec. 2.2): mpmath 1.3.0 iv.exp is
not always outward, some bounds are combined with ordinary rounding, and the saved endpoints are rounded to nearest. Kept for provenance, for trial numbers, for the contact
redshifts and for the comparison with the grid engine. The original description follows; its words "rigorous" and "trusted" are superseded.

Rigorous enclosure L <= K(z_c) <= U for the continuous problem (one constraint per N, no grid), by interval arithmetic.
usage: r02_certificate.py <history> <z_c>

x = 1+N/d in [0,1], d = ln(1+z_c).  L[F] = E F_xx + (E_x/2-dE)F_x + d E_x F = -d^2 S,  S = 3 w_d a^-3 + 4 w_r a^-4.
UPPER BOUND U (primal). For fixed numbers (b,w_d,w_r) an approximate polynomial solution p is built; its residual is bounded over whole cells with
Taylor models with interval coefficients; Gronwall then bounds |F-p| and |F_x-p_x| for the EXACT solution F.  F_x <= 0 is checked on whole
cells, so F is feasible and K <= 1-F(0).
LOWER BOUND L (dual). For any piecewise polynomial u:  c1 F(1) = E1 u1 F_x(1) - E0 u0 b + c0 + sum_j [E(u- - u+)F_x - (c- - c+)F](x_j)
 + int F L^dagger u + d^2 sum_i w_i int u s_i,   c = E u_x+(E_x/2+dE)u.   If c1>0, u(1)>=0, u(0)<=0, u- >= u+ and int u s_i <= 0, every feasible F
(which obeys 0<=F<=1, F_x<=0, b<=0, w_i>=0) has F(1) <= (c0 + sum|c- - c+| + int|L^dagger u|)/c1.  No differential equation is solved here.
All inputs (w0, wa, Omega_m, Omega_r, z_c) are taken as exact decimals. The only trusted component is mpmath's outward-rounded `iv` arithmetic."""
import sys, time; from _path import *; import numpy as np, mpmath as mp; from mpmath import iv; from numpy.polynomial import chebyshev as ch; from scipy.optimize import linprog
mp.mp.dps = 45; iv.dps = 40; ORD = 14; DEG = 40
name, zc = sys.argv[1], sys.argv[2]; raw = json.load(open(ROOT/'configs/final.json'), parse_float=str)['desi_dr2_means'][name]
class BG:
    """E(x) as Taylor models; X = mpmath context (iv for proofs, mp for the approximate solutions)"""
    def __init__(q, X): q.X = X; q.w0, q.wa, q.Om = [X.mpf(str(v)) for v in raw]; q.Or = X.mpf('9.1e-5'); q.Od = 1-q.Om-q.Or; q.d = X.log(1+X.mpf(zc))
    def coef(q, x, n):
        """Taylor coefficients 0..n of a^-3, a^-4, X_DE at x (x may be an interval)"""
        X, d = q.X, q.d; N = -d*(1-x); e = lambda k: [X.exp(k*N)*(k*d)**j/X.factorial(j) if X is mp.mp else X.exp(k*N)*(k*d)**j/int(mp.factorial(j)) for j in range(n+1)]
        m, r, a = e(-3), e(-4), e(1); g = [3*q.wa*c for c in a]; g[0] = g[0]-3*(1+q.w0+q.wa)*N-3*q.wa; g[1] = g[1]-3*(1+q.w0+q.wa)*d; y = [q.Od*X.exp(g[0])]
        for k in range(1, n+1): y.append(sum((j*g[j]*y[k-j] for j in range(1, k+1)), X.mpf(0))/k)
        return m, r, y
    def tm(q, lo, hi, n=ORD+2):
        """Taylor models about the midpoint: exact interval coefficients 0..n-1, coefficient n encloses the remainder over the cell"""
        c = (lo+hi)/2; P, Z = q.coef(q.X.mpf(c), n), q.coef(q.X.mpf([lo, hi]), n); return [p[:n]+[z[n]] for p, z in zip(P, Z)]
B, M = BG(iv), BG(mp.mp)
ab = lambda v: max(abs(mp.mpf(v.a)), abs(mp.mpf(v.b))); up = lambda v: mp.mpf(v.b); dn = lambda v: mp.mpf(v.a)
class TM:
    """polynomial in t=x-c, |t|<=r; last coefficient is an enclosure valid over the whole cell"""
    def __init__(s, c, r): s.c, s.r = c, r
    def fold(s, c, n=ORD):
        T = iv.mpf([-s.r, s.r]); o = list(c[:n+1])
        for k in range(n+1, len(c)): o[n] += c[k]*T**(k-n)
        return TM(o, s.r)
    def __add__(s, o): return TM([a+b for a, b in zip(s.c, o.c)], s.r)
    def __mul__(s, o):
        if not isinstance(o, TM): return TM([a*o for a in s.c], s.r)
        z = [iv.mpf(0)]*(len(s.c)+len(o.c)-1)
        for i, a in enumerate(s.c):
            for j, b in enumerate(o.c): z[i+j] += a*b
        return s.fold(z)
    __rmul__ = __mul__
    def range(s): T = iv.mpf([-s.r, s.r]); return s.c[0]+sum((c*(T**k if k % 2 else iv.mpf([0, s.r**k])) for k, c in enumerate(s.c) if k), iv.mpf(0))
    def integral(s): r = iv.mpf(s.r); return sum((c*2*r**(k+1)/(k+1) for k, c in enumerate(s.c[:-1]) if k % 2 == 0), iv.mpf(0))+s.c[-1]*(2*r**(len(s.c))/len(s.c))*(1 if (len(s.c)-1) % 2 == 0 else iv.mpf([-1, 1]))
diff = lambda c: [k*c[k] for k in range(1, len(c))]
def cell(lo, hi, poly):
    """Taylor models of E, E_x, E_xx, a^-3, a^-4 and of each polynomial (monomials in x-x0) and its two derivatives"""
    r = (hi-lo)/2; Z = TM(None, r); m, rr, y = B.tm(lo, hi); E = [B.Om*a+B.Or*b+c for a, b, c in zip(m, rr, y)]; f = lambda c: Z.fold(c+[iv.mpf(0)]*(ORD+1-len(c)))
    o = [f(E), f(diff(E)), f(diff(diff(E))), f(m), f(rr)]; P = []
    for c, x0 in poly:
        c = list(c); s = iv.mpf((lo+hi)/2)-iv.mpf(x0); n = len(c)
        for i in range(n-1):
            for j in range(n-2, i-1, -1): c[j] += s*c[j+1]
        P.append([f(c), f(diff(c)), f(diff(diff(c)))])
    return o, P
def solve(kind, xa, xb, conds, src=(0, 0)):
    """mp Chebyshev collocation on [xa,xb]; conds = list of (x, function giving coefficients of u,u_x) ; returns list of mp monomial coefficient vectors about the midpoint, one per right-hand side"""
    n = DEG; H = (xb-xa)/2; c = (xa+xb)/2; A = mp.matrix(n+1); rows = []; T = [[mp.mpf(1)], [mp.mpf(0), mp.mpf(1)]]
    for k in range(2, n+1): q = [mp.mpf(0)]+[2*v for v in T[-1]]; [q.__setitem__(i, q[i]-v) for i, v in enumerate(T[-2])]; T.append(q)
    ev = lambda t: [(mp.polyval(q[::-1], t), mp.polyval(diff(q)[::-1] or [0], t)/H, mp.polyval(diff(diff(q))[::-1] or [0], t)/H**2) for q in T]; S = []
    for i in range(n-1):
        t = mp.cos(mp.pi*(2*i+1)/(2*(n-1))); m, r, y = M.coef(c+H*t, 2); E, E1, E2 = [M.Om*m[k]*f+M.Or*r[k]*f+y[k]*f for k, f in ((0, 1), (1, 1), (2, 2))]; d = M.d
        K = (d*E1, E1/2-d*E, E) if kind == 'F' else (E2/2+2*d*E1, 3*E1/2+d*E, E)
        for k, v in enumerate(ev(t)): A[i, k] = sum(p*q for p, q in zip(K, v))
        S.append((-3*d*d*m[0], -4*d*d*r[0]))
    for j, (x, w) in enumerate(conds):
        for k, v in enumerate(ev((x-c)/H)): A[n-1+j, k] = w[0]*v[0]+w[1]*v[1]
    rhs = [[0]*(n-1)+[1, 0], [0]*(n-1)+[0, 1]]+([[s[i] for s in S]+[0, 0] for i in (0, 1)] if kind == 'F' else []); LU, p = mp.mp.LU_decomp(A); out = []
    for b in rhs:
        z = mp.mp.U_solve(LU, mp.mp.L_solve(LU, mp.matrix(b), p)); o = [mp.mpf(0)]*(n+1)
        for k in range(n+1):
            for i, v in enumerate(T[k]): o[i] += z[k]*v/H**i
        out.append(o)
    return out, c
t0 = time.time(); one, zero = mp.mpf(1), mp.mpf(0); d = B.d; NC = 40; cells = [(mp.mpf(i)/NC, mp.mpf(i+1)/NC) for i in range(NC)]
# ---- background conditions over whole cells
bgmax = [-mp.inf, mp.inf]
for lo, hi in cells: (E, E1, E2, _, _), _ = cell(lo, hi, []); bgmax = [max(bgmax[0], up((12*E1*(1/d)+3*E2*(1/d**2)).range())), min(bgmax[1], dn(E.range()))]
assert bgmax[0] < 0 < bgmax[1]
# ---- approximate optimum: exchange algorithm on the CONTINUOUS maximum of F_x
Fb, xm = solve('F', zero, one, [(zero, (1, 0)), (zero, (0, 1))]); fl = [np.array([float(v) for v in c]) for c in Fb]; pv = lambda c, x, k=0: np.polynomial.polynomial.polyval(np.asarray(x)-.5, np.polynomial.polynomial.polyder(c, k) if k else c)
DEL = 1e-9; X = list(np.linspace(0, 1, 60)); fine = np.linspace(0, 1, 20001); c = -np.array([pv(f, 1.) for f in fl[1:]]); sc = np.abs(c)
for it in range(60):
    G = np.array([pv(f, X, 1) for f in fl]); L = linprog(c/sc, A_ub=(G[1:]/sc[:, None]).T, b_ub=-G[0]-DEL, bounds=[(None, 0), (0, None), (0, None)], method='highs', options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10)); q = L.x/sc; tot = fl[0]+q@np.array(fl[1:]); g = pv(tot, fine, 1); j = np.flatnonzero((g >= np.r_[-9, g[:-1]]) & (g >= np.r_[g[1:], -9])); new = []
    for i in j:
        x = fine[i]
        for _ in range(6):
            if 0 < x < 1: x = np.clip(x-pv(tot, x, 2)/pv(tot, x, 3), 0, 1)
        new.append(x)
    if max(pv(tot, new, 1)) <= -DEL/2: break
    X += new
touch = sorted({round(x, 9) for x in new if pv(tot, x, 1) > -1e-6 and x > 0}); q = [float(v) for v in q]; q = [min(q[0], 0.), max(q[1], 0.), max(q[2], 0.)]
# ---- UPPER BOUND
co = [Fb[0][k]+mp.mpf(q[0])*Fb[1][k]+mp.mpf(q[1])*Fb[2][k]+mp.mpf(q[2])*Fb[3][k] for k in range(DEG+1)]; pI = ([iv.mpf(v) for v in co], xm); res = lam = mp.mpf(0)
for lo, hi in cells:
    (E, E1, E2, m, r), ((p, p1, p2),) = cell(lo, hi, [pI]); R = E*p2+(E1*iv.mpf('0.5')+E*(-d))*p1+(E1*d)*p+m*(3*d*d*iv.mpf(q[1]))+r*(4*d*d*iv.mpf(q[2]))
    e, h2 = E.range(), E1.range()/E.range(); res = max(res, ab(R.range()/e)); lam = max(lam, 1, ab(h2/2-d)+ab(d*h2))
hv = lambda c, x: iv.mpf(0) if not c else sum((v*(iv.mpf(x)-iv.mpf(xm))**k for k, v in enumerate(c)), iv.mpf(0))
i0 = max(ab(hv(pI[0], 0)-1), ab(hv(diff(pI[0]), 0)-iv.mpf(q[0]))); err = up((iv.mpf(i0)+iv.mpf(res))*iv.exp(iv.mpf(lam)))       # sup-norm Gronwall on [0,1]
worst, ncell, todo = -mp.inf, 0, list(cells)
while todo:
    lo, hi = todo.pop(); g = up(cell(lo, hi, [pI])[1][0][1].range())+err; ncell += 1
    if g <= 0: worst = max(worst, g)
    else:
        assert hi-lo > mp.mpf(10)**-9, f'F_x <= 0 not certified near x={float(lo)}'
        todo += [(lo, (lo+hi)/2), ((lo+hi)/2, hi)]
F1 = hv(pI[0], 1); U = 1-dn(F1)+err; assert dn(F1)-err > 0
# ---- LOWER BOUND: pieces between interior contact points
xs = [mp.mpf(v) for v in touch if v < 1-1e-6]; xs = [sum(g)/len(g) for g in ([[y for y in xs if abs(y-x) < 1e-3] for x in xs])]; xs = sorted(set(mp.nstr(v, 12) for v in xs)); xs = [mp.mpf(v) for v in xs]; knots = [zero]+xs+[one]
def cond(x):
    m, r, y = M.coef(x, 1); E, E1 = [M.Om*m[k]+M.Or*r[k]+y[k] for k in (0, 1)]; return (x, (1, 0)), (x, (E1/2+M.d*E, E))        # data: u and c = E u_x+(E_x/2+dE)u
def val(P, x): p, c0 = P; s = x-c0; u = mp.polyval(p[::-1], s); u1 = mp.polyval(diff(p)[::-1], s); w = cond(x)[1][1]; return u, w[0]*u+w[1]*u1
# u is linear in theta = (1, u1, jump_1, ..): propagate each unit vector from x=1 down to 0
nT = 2+len(xs); comb = [[(zero, one)], [(one, zero)]]+[[None] for _ in xs]; pieces = []; state = [[zero, one], [one, zero]]+[[zero, zero] for _ in xs]
for k in range(len(knots)-1, 0, -1):
    S2, c0 = solve('u', knots[k-1], knots[k], list(cond(knots[k])))
    if k < len(knots)-1: state[1+k][0] += 1                                                                         # u- = u+ + jump_k (k-th interior knot)
    pol = [[s[0]*p+s[1]*r for p, r in zip(*S2)] for s in state]; pieces.append((knots[k-1], knots[k], pol, c0)); state = [list(val((p, c0), knots[k-1])) for p in pol]
gx, gw = np.polynomial.legendre.leggauss(40)
def mom(i):
    o = []
    for th in range(nT):
        s = zero
        for lo, hi, pol, c0 in pieces:
            for x, w in zip(gx, gw): X_ = (lo+hi)/2+(hi-lo)/2*mp.mpf(float(x)); s += mp.mpf(float(w))*(hi-lo)/2*mp.polyval(pol[th][::-1], X_-c0)*mp.exp((3+i)*M.d*(1-X_))
        o.append(s)
    return o
rows = [[s[0] for s in state], mom(0), mom(1)]; c0v = [s[1] for s in state]; sc = [max(abs(v) for v in r) for r in rows]; EPS = 1e-13
L_ = linprog([float(v) for v in c0v[1:]], A_ub=[[float(v/s) for v in r[1:]] for r, s in zip(rows, sc)], b_ub=[float(-r[0]/s)-EPS for r, s in zip(rows, sc)], bounds=[(0, None)]*(nT-1), method='highs', options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10))
act = [i for i in range(3) if abs(L_.slack[i]) < 1e-7]; pos = [j for j in range(nT-1) if L_.x[j] > 1e-9]; th = [mp.mpf(float(v)) for v in L_.x]
if len(act) == len(pos):                                                                                            # polish the vertex in high precision, keeping a small safe margin
    A = mp.matrix([[rows[i][1+j]/sc[i] for j in pos] for i in act]); b = mp.matrix([-rows[i][0]/sc[i]-mp.mpf(EPS) for i in act]); z = mp.lu_solve(A, b); th = [zero]*(nT-1); [th.__setitem__(j, z[i]) for i, j in enumerate(pos)]
th = [one]+th; uP = [(lo, hi, [iv.mpf(sum(t*p[k] for t, p in zip(th, pol))) for k in range(DEG+1)], c0) for lo, hi, pol, c0 in pieces]
def bnd(P, x):
    lo, hi, p, c0 = P; s = iv.mpf(x)-iv.mpf(c0); u = sum((v*s**k for k, v in enumerate(p)), iv.mpf(0)); u1 = sum((v*s**k for k, v in enumerate(diff(p))), iv.mpf(0)); m, r, y = B.coef(iv.mpf(x), 1); E, E1 = [B.Om*m[k]+B.Or*r[k]+y[k] for k in (0, 1)]; return u, E*u1+(E1/2+d*E)*u
u1, c1 = bnd(uP[0], 1); u0, c0 = bnd(uP[-1], 0); jump = mp.mpf(0); okd = dn(c1) > 0 and dn(u1) >= 0 and up(u0) <= 0
for hi_, lo_ in zip(uP[:-1], uP[1:]): (a, ca), (b, cb) = bnd(lo_, lo_[1]), bnd(hi_, hi_[0]); okd &= dn(a-b) >= 0; jump += ab(ca-cb)
I3 = I4 = iv.mpf(0); IL = mp.mpf(0)
for lo, hi, p, x0 in uP:
    n = max(4, int(mp.ceil((hi-lo)*NC)))
    for i in range(n):
        l, h = lo+(hi-lo)*i/n, lo+(hi-lo)*(i+1)/n; (E, E1, E2, m, r), ((u, ux, uxx),) = cell(l, h, [(p, x0)]); I3 += (u*m).integral(); I4 += (u*r).integral()
        IL += up(iv.mpf(ab((E*uxx+(E1*iv.mpf('1.5')+E*d)*ux+(E2*iv.mpf('0.5')+E1*(2*d))*u).range()))*iv.mpf(h-l))
okd &= up(I3) <= 0 and up(I4) <= 0; Lb = 1-up((c0+iv.mpf(jump)+iv.mpf(IL))/c1); assert okd, (float(u1.a), float(u0.b), float(I3.b), float(I4.b))
# ---- comparison with the grid engine used for the chains
from designer_fr.kbound import basis, lp
P_ = dict(w0=np.array([float(raw[0])]), wa=np.array([float(raw[1])]), Om=np.array([float(raw[2])]), Or=np.array([OR])); Nn, y = basis(P_, float(zc), 128); Kg, xg = lp(y[..., 0]); tot = fl[0]+np.array([xg[0]*float(M.d), xg[1], xg[2]])@np.array(fl[1:]); viol = pv(tot, fine, 1).max()/float(M.d)
nd = lambda v, s: mp.nstr(v, 14); assert Lb <= U
o = dict(history=name, zc=float(zc), lower=nd(Lb, 0), upper=nd(U, 0), width=float(U-Lb), max_dRdN=float(bgmax[0]), min_E=float(bgmax[1]), b=q[0]/float(M.d), w_dust=q[1], w_rad=q[2], contact_z=[float(mp.exp(M.d*(1-mp.mpf(v)))-1) for v in touch], certified_max_Fprime=float(worst/M.d), solution_error=float(err), cells=ncell, dual_residual=float(IL), engine_grid128=float(Kg), engine_minus_lower=float(Kg-float(Lb)), grid_minimiser_max_Fprime=float(viol), seconds=round(time.time()-t0, 1))
save(f'r02_{name.strip("+").replace("+", "_")}_{zc}', o); print(f"{name:11s} z_c={zc:4s}  {o['lower']} <= K <= {o['upper']}  width {o['width']:.1e} | contacts z={[round(z, 4) for z in o['contact_z']]} | certified max F' {o['certified_max_Fprime']:.1e}, solution error {o['solution_error']:.0e}, cells {ncell}, dual residual {o['dual_residual']:.0e} | max R' {o['max_dRdN']:.2f} | grid engine {Kg:.9f}, its F' between nodes reaches {viol:+.1e}")
