"""Re-derivation from the action, not from the earlier proof. Every line prints a symbolic residual that must be 0.
Route A: point-like Lagrangian of metric f(R) gravity on flat FLRW.  Route B: covariant field equations.  Then: converse, self-adjoint
form, dual identity, early-time modes, Battye's B, scalaron mass."""
import sympy as sp
ok = True
def check(name, e, expect_zero=True):
    global ok; z = sp.simplify(e) == 0; good = z == expect_zero; ok &= good
    print(f"{'PASS' if good else 'FAIL'}  {name}{'' if expect_zero else '   (control: must NOT vanish)'}")
t, N = sp.symbols('t N', real=True); a, F, f = [sp.Function(s, positive=True)(t) for s in 'aFf']; Rt = sp.Function('R')(t)
rm, rr, k2 = sp.symbols('rho_m rho_r kappa2', positive=True); n = sp.Function('n', positive=True)(t)
# ---------- Route A. S = (1/2k2) int n a^3 [f - F(R - R(a,n))] + matter, F = df/dR. Lapse n gives the constraint.
D = lambda x: sp.diff(x, t)
Rg = 6*(D(D(a)/n)/(n*a) + (D(a)/(n*a))**2)
fs, FR = sp.Function('fs'), sp.Function('R')(t)                      # f as function of R
FF = sp.diff(fs(FR), FR)
L = n*a**3*(fs(FR)-FF*(FR-Rg))/(2*k2) - n*a**3*(rm*a**-3+rr*a**-4)
L = sp.expand(L.doit()); L = sp.expand(L - D(6*a**2*D(a)/n*FF/(2*k2)))  # remove second derivatives by a total derivative
el = lambda q: sp.diff(L, q) - D(sp.diff(L, D(q)))
C = el(n).subs(n, 1).doit(); A = el(a).subs(n, 1).doit(); Q = el(FR).subs(n, 1).doit()
H = D(a)/a; rho, p = rm*a**-3+rr*a**-4, rr*a**-4/3; Ft = FF; dF = D(Ft); ddF = D(dF)
Rgeo = 6*(D(D(a))/a+H**2)
check('A1  dS/dR = 0 gives R = 6(H_t + 2H^2)', Q*2*k2/a**3 + sp.diff(fs(FR), FR, 2)*(FR-Rgeo))
E00 = 3*H**2*Ft - ((FR*Ft-fs(FR))/2 - 3*H*dF + k2*rho)
check('A2  dS/dn = 0 gives the 00 equation', C*2*k2/a**3 - 2*E00)
Eij = -2*Ft*D(H) - (k2*(rho+p) + ddF - H*dF); expr = sp.expand(A*2*k2/(3*a**2)); Rs0 = sp.Symbol('Rs')
def on_shell(e): return sp.simplify(sp.simplify(e).subs(sp.Derivative(a, (t, 2)), a*(Rs0/6-H**2)).subs(FR, Rs0))   # R = R_geo from A1
check('A3  dS/da = 0 is 2*(ij equation) - 2*(00 equation), so it adds nothing new', on_shell(expr - 2*E00 + 2*Eij))
check('A3c same with a wrong sign', on_shell(expr + 2*E00 + 2*Eij), False)
# ---------- Route B in N = ln a
FN, En = sp.Function('F')(N), sp.Function('E')(N); Om, Or = sp.symbols('Omega_m Omega_r', nonnegative=True); d = lambda x, k=1: sp.diff(x, N, k); h = d(En)/(2*En)
src = 3*Om*sp.exp(-3*N)+4*Or*sp.exp(-4*N); H0 = sp.symbols('H0', positive=True); Hn = H0*sp.sqrt(En); dt = lambda x: Hn*d(x)
ij = -2*FN*dt(Hn) - (H0**2*src + dt(dt(FN)) - Hn*dt(FN))              # kappa^2(rho+p) = H0^2 (3 Om a^-3 + 4 Or a^-4)
eqF = d(FN, 2)+(h-1)*d(FN)+2*h*FN+src/En
check('B1  ij equation  <=>  F\'\'+(h-1)F\'+2hF = -(3Om a^-3+4Or a^-4)/E', ij + H0**2*En*eqF)
check('B1c wrong friction term (h+1)', ij + H0**2*En*(eqF+2*d(FN)), False)
R = 12*En+3*d(En)                                                      # R/H0^2
lag = R*FN - 6*En*(FN+d(FN)) + 6*(Om*sp.exp(-3*N)+Or*sp.exp(-4*N))     # Lagrangian R+f in units H0^2, from the 00 equation
check('B2  converse: d(R+f)/dN = F R\' whenever F solves (E*)', sp.simplify(d(lag)-FN*d(R)+6*En*eqF))
check('B3  R/H0^2 = 12E+3E\' = 6(H_t+2H^2)/H0^2', 6*(dt(Hn)+2*Hn**2)/H0**2-R)
# trace equation as a third route:  3 box F + F R - 2(R+f) = kappa^2 T  with box F = -(F_tt+3H F_t)
tr = -3*(dt(dt(FN))+3*Hn*dt(FN))/H0**2 + FN*R - 2*lag + 3*Om*sp.exp(-3*N)
check('B4  trace equation follows from 00 and (E*)', sp.simplify(tr + 3*En*eqF))
# ---------- self-adjoint form and dual identity
P = sp.sqrt(En)*sp.exp(-N); check('S1  (P F\')\' + 2hPF = P (F\'\'+(h-1)F\'+2hF), P = sqrt(E)/a', d(P*d(FN))+2*h*P*FN-P*(eqF-src/En))
u = sp.Function('u')(N); Ls = d(En*u, 2)-d((d(En)/2-En)*u)+d(En)*u; B = En*u*d(FN)-(En*d(u)+(d(En)/2+En)*u)*FN
check('S2  u*[E F\'\'+(E\'/2-E)F\'+E\'F] = B\' + F*L^dagger u', sp.simplify(u*(En*d(FN, 2)+(d(En)/2-En)*d(FN)+d(En)*FN)-d(B)-FN*Ls))
# ---------- K = 0 characterisation
c = sp.symbols('c'); wd, wr = sp.symbols('omega_d omega_r', nonnegative=True); El = wd*sp.exp(-3*N)+wr*sp.exp(-4*N)+c
check('Z1  F = 1 solves (E*) for E = w_d a^-3 + w_r a^-4 + const', d(El)+3*wd*sp.exp(-3*N)+4*wr*sp.exp(-4*N))
check('Z2  there R\' = -9 w_d a^-3, so R\'<0 needs w_d > 0', d(12*El+3*d(El))+9*wd*sp.exp(-3*N))
# ---------- early times
s, w = sp.symbols('s w'); mode = lambda hv: sp.expand(s*s+(hv-1)*s+2*hv)
check('M1  matter era exponents (5 +- sqrt73)/4', sum(abs(sp.simplify(x-y)) for x, y in zip(sorted(sp.solve(mode(-sp.Rational(3, 2)), s)), sorted([(5-sp.sqrt(73))/4, (5+sp.sqrt(73))/4]), strict=True)))
check('M2  radiation era exponents 4, -1', sum(abs(x-y) for x, y in zip(sorted(sp.solve(mode(-2), s)), [-1, 4], strict=True)))
xm = 3*(1+w)/mode(-sp.Rational(3, 2)).subs(s, -3*w); xr = 3*(1+w)/mode(-2).subs(s, 1-3*w)
check('M3  matter-era particular solution 2(1+w)/(6w^2+5w-2) X/E', xm-2*(1+w)/(6*w**2+5*w-2)); check('M4  radiation-era particular solution -1/(2-3w) X/E', xr+1/(2-3*w))
th = [x for x in sp.solve(sp.Eq(-3*w, (5+sp.sqrt(73))/4), w)][0]; print('     matter-era resonance -3w = s+  at w =', th, '=', sp.N(th, 8)); check('M5  denominator vanishes there', 6*th**2+5*th-2)
check('M6  radiation-era source outgrows the mode a^4 exactly for 1-3w > 4, i.e. w < -1', sp.solve(sp.Eq(1-3*w, 4), w)[0]+1)
# resonance: phi_p = c a^s ln a with c (2s + h - 1) = 3(1+w) lim X/(E a^s)
sres = (5+sp.sqrt(73))/4; cres = 3*(1+th)/(2*sres-sp.Rational(5, 2)); print('     at resonance phi_p = (X/E) * c * ln a, c =', sp.N(cres, 6), '-> phi_p>0 and rising toward the past relative to a^s: F\' has the sign of c(1+s ln a) > 0 at early times: unstable =', bool(cres < 0))
# ---------- Battye et al. B and the scalaron mass
eH = -h; Bb = -d(FN)/(eH*FN); check('T1  B = -f_R\'/[eps_H (1+f_R)] = F\'/(hF)', Bb-d(FN)/(h*FN)); check('T2  (ln F)\' = -eps_H B', d(sp.log(FN))+eH*Bb); check('T3  eps_H = -(1/2)(ln E)\'', eH+d(sp.log(En))/2)
Rs, Fs, frr = sp.symbols('R F f_RR', positive=True); m = Rs*frr/Fs; M2 = (Fs-Rs*frr)/(3*frr); check('T4  M^2 = (R/3)(1/m - 1), so M^2>0 <=> 0<m<1', M2-Rs/3*(1/m-1))
print('\nALL PASS' if ok else '\nSOME FAILED'); raise SystemExit(not ok)
