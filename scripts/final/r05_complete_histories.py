"""Explicit complete histories: E(z<2.33) exactly the DESI mean CPL history, LCDM-like above, f_R->0 in the past. MATHEMATICAL EXISTENCE EXAMPLES, not fits.
usage: r05_complete_histories.py <history>
(1) scan of matter deficit x and transition width D; (2) two reference examples (chain density x=0, adjusted density) saved as CSV profiles with checks.
Checks: every grid node; a bound on what F' can do between nodes; analytic lemma for all z above the transition (there X'=0, so phi=C g with g the growing
mode; (P g')' = -2hP g > 0 with P=sqrt(E)/a>0, h<0 and P g' -> 0 as a -> 0, hence g'>0 and F'=C g'<0 for C<0, at EVERY earlier time)."""
from _path import *; import numpy as np; from history import *; import csv
k = sys.argv[1]; tag = k.strip('+').replace('+', '_'); cfg = CFG['complete_history']; zc = cfg['z_c']; K = float(load(f'r02_{tag}_2.33')['lower'])
xs = [0, .008, .016, .024, .028, .032, .04, .06]; scan = []
print(f"{k}: least |f_R0| of complete histories (rows: matter deficit x, columns: transition width in e-folds); K(2.33) = {K:.4f}"); print('   x    '+' '.join(f'{D:7.2f}' for D in cfg['widths_N']))
for x in xs:
    r = []
    for D in cfg['widths_N']: q = summary(solve_rk4(History(DESI[k], 'complete', zt=zc, D=D, x=x), M=2500)); good = q['M2_positive'] and q['min_F'] > 0 and q['max_R1'] < 0; r.append(q['abs_fR0'] if good else np.nan); scan.append(dict(x=x, width=D, admissible=bool(good), abs_fR0=q['abs_fR0'], B0=q['B0'], max_m=q['max_m']))
    print(f' {x:.3f}  '+' '.join(f'{v:7.4f}' for v in r))
out = dict(history=k, K=K, scan=scan, examples={})
for name, x in (('chain_density', 0.), ('adjusted_density', cfg['matter_deficit'][k])):
    H = History(DESI[k], 'complete', zt=zc, D=.1, x=x); q = solve_lsoda(H, n=16000, strict=1e-3); s = summary(q); r = summary(solve_rk4(H, M=12000, strict=1e-3)); N, F1 = q['N'], q['F1']; X = H.X(N)[0]
    lo = N >= H.Nt-H.D; hi = ~lo; assert q['C'] < 0 and (q['h'] < 0).all()
    d2 = np.gradient(np.gradient(F1[lo], N[lo]), N[lo]); gap = np.diff(N[lo]).max()**2/8*abs(d2).max()                       # |F'(N)-linear interpolant| <= dN^2/8 max|F'''|
    f = q['R']*q['phi']-6*q['E']*(q['phi']+F1)-6*q['X']                                                                          # f(R)/H0^2 from the 00 equation
    dfdR = np.gradient(f[lo], q['R'][lo]); chk = abs(dfdR-q['phi'][lo])[3:-3].max()
    ok = F1[lo].max()+gap < 0 and s['min_F'] > 0 and s['max_R1'] < 0 and 0 < s['max_m'] < 1; M2 = q['R']/3*(1/np.where(q['m'] > 0, q['m'], np.nan)-1)
    s.update(matter_deficit=x, Om_label=H.Om, Om_true=H.Om_true, transition_width=H.D, X_early=float(X[0]), growing_mode_today=q['C'], max_F1_below_transition=float(F1[lo].max()), between_node_bound=float(gap), other_solver_abs_fR0=r['abs_fR0'], f_from_00_vs_F=float(chk), abs_fR_at_z1000=float(-np.interp(-np.log(1001.), N, q['phi'])), ratio_to_K=s['abs_fR0']/K, drop_ratio_to_K=s['drop_from_2p33']/K, conditions_hold=bool(ok), E_low_z_equals_CPL=float(abs(H.bg(N[N >= H.Nt])[0]/History(DESI[k]).bg(N[N >= H.Nt])[0]-1).max()))
    assert ok and abs(s['abs_fR0']-r['abs_fR0']) < 1e-4, s; out['examples'][name] = s
    ix = np.unique(np.r_[np.flatnonzero(lo)[::max(1, lo.sum()//700)], np.flatnonzero(hi)[::max(1, hi.sum()//300)], len(N)-1])
    with open(OUT/f'profile_{tag}_{name}.csv', 'w', newline='') as fh:
        w = csv.writer(fh, lineterminator='\n'); w.writerow(['z', 'E', 'R_over_H02', 'F', 'f_R', 'H02_f_RR', 'm=R_f_RR/F', 'M2_over_H02', 'B', 'f_over_H02'])
        for i in ix: w.writerow([f'{v:.9g}' for v in (np.expm1(-N[i]), q['E'][i], q['R'][i], q['F'][i], q['phi'][i], q['fRR'][i], q['m'][i], M2[i], q['B'][i], f[i])])
    print(f"{k:11s} {name:17s} Om_true={H.Om_true:.5f} (label {H.Om}), X_early={X[0]:.4f}: |f_R0|={s['abs_fR0']:.4f} (other solver {r['abs_fR0']:.4f}) = {s['ratio_to_K']:.2f} K; drop(2.33->0)={s['drop_from_2p33']:.4f}; max F' {s['max_F1_below_transition']:.1e} + between-node {gap:.0e} < 0; min F {s['min_F']:.3f}; max m {s['max_m']:.3f}; max R' {s['max_R1']:.1f}; |f_R|(z=1000)={s['abs_fR_at_z1000']:.0e}; max|df/dR-f_R|={chk:.0e}; ALL CONDITIONS {ok}")
save(f'r05_{tag}', out)
