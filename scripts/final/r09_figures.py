"""Manuscript figures (PDF + PNG) from saved outputs only, except fig1 which integrates the K-minimisers again from the certified (b, w_d, w_r)."""
from _path import *; import numpy as np, csv, logging, matplotlib; logging.getLogger('fontTools').setLevel(logging.ERROR); matplotlib.use('Agg'); import matplotlib.pyplot as plt; from r03_adversarial import rk, cpl
plt.rcParams.update({'font.size': 8.5, 'font.family': 'serif', 'mathtext.fontset': 'cm', 'axes.edgecolor': '#666666', 'axes.linewidth': .6, 'xtick.color': '#333333', 'ytick.color': '#333333', 'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': .5, 'axes.axisbelow': True, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.bbox': 'tight'})
COL = {'DESI+CMB': '#257de0', '+Pantheon+': '#f47230', '+Union3': '#00b894', '+DESY5': '#b0326f'}; MK = {'DESI+CMB': 'o', '+Pantheon+': 's', '+Union3': '^', '+DESY5': 'D'}; LS = {'DESI+CMB': '-', '+Pantheon+': '--', '+Union3': '-.', '+DESY5': (0, (1, 1.2))}; LAB = {'DESI+CMB': 'DESI+CMB', '+Pantheon+': 'DESI+CMB+Pantheon+', '+Union3': 'DESI+CMB+Union3', '+DESY5': 'DESI+CMB+DESY5'}
P = PAPER/'figures'; P.mkdir(parents=True, exist_ok=True); tag = lambda k: k.strip('+').replace('+', '_')
def out(f, n): f.savefig(P/f'{n}.pdf', metadata={'CreationDate': None}); f.savefig(P/f'{n}.png', dpi=200, metadata={'Software': None}); plt.close(f)
def fig1():
    f, (a, b) = plt.subplots(1, 2, figsize=(6.9, 2.7), gridspec_kw=dict(wspace=.42))
    for k, p in DESI.items():
        c = load(f'r02_{tag(k)}_2.33'); N, E, E1, E2, Y, Y1 = rk(-np.log(3.33), cpl(*p)); x = [c['b'], c['w_dust'], c['w_rad']]; F, F1 = Y[:, 0]+Y[:, 1:]@x, Y1[:, 0]+Y1[:, 1:]@x; z = np.expm1(-N); a.plot(z, F, color=COL[k], ls=LS[k], lw=1.7, label=LAB[k]); b.plot(z, F1, color=COL[k], ls=LS[k], lw=1.7)
        zc = [t for t in c['contact_z']]; b.plot(zc, np.interp(-np.log1p(zc), N, F1), MK[k], color=COL[k], ms=6, mec='white', mew=.8, clip_on=False, zorder=5)
    for q in (a, b): q.set_xlim(2.33, 0); q.set_xlabel('redshift $z$')
    a.set_ylabel(r'$F(z)/F(2.33)$ of the minimiser'); b.set_ylabel(r"$F'/F(2.33)$ (must be $\leq 0$)"); b.axhline(0, color='#666666', lw=.8); a.legend(frameon=False, fontsize=7.5, loc='lower left', handlelength=3); a.set_title('(a)', loc='left', fontsize=9); b.set_title('(b)', loc='left', fontsize=9); out(f, 'fig1_minimisers')
def fig2():
    s = load('r08_stats'); K = {k: load(f'r02_{tag(k)}_2.33') for k in DESI}; ks = list(DESI)+['+DESY5(z>0.1)']; f, ax = plt.subplots(1, 2, figsize=(6.9, 2.3), sharey=True, gridspec_kw=dict(wspace=.08))
    for a, zc in zip(ax, (1., 2.33)):
        for i, k in enumerate(ks):
            r = s[f'{k}|{zc}']; c = COL.get(k, COL['+DESY5']); y = -i; a.plot([r['lo95'], r['hi95']], [y, y], color=c, lw=1.2, solid_capstyle='butt'); a.plot([r['lo68'], r['hi68']], [y, y], color=c, lw=4.5, solid_capstyle='butt'); a.plot(r['median'], y, MK.get(k, 'D'), color='white', mec=c, mew=1.4, ms=6.5); a.text(.099, y+.16, f"{r['median']:.4f}", fontsize=7.5, color='#333333', ha='right')
        a.set_xlim(0, .1); a.set_xticks([0, .02, .04, .06, .08]); a.set_ylim(-4.6, .6); a.set_yticks([-i for i in range(5)]); a.set_yticklabels([LAB.get(k, 'DESI+CMB+DESY5 ($z>0.1$)') for k in ks]); a.set_xlabel(rf'$K(z_c={zc:g})$'); a.grid(axis='y', visible=False); a.tick_params(axis='y', length=0)
    out(f, 'fig2_K_of_the_chains')
def fig3():
    f, a = plt.subplots(figsize=(6.9, 3.1)); names = ['CPL at all $z$', '$w$ frozen above $z=2.33$', r'$w\to-1$ above $z=10$', r'$w\to-1$ above $z=5$', r'$w\to-1$ above $z=2.33$', r'$\Lambda$CDM-like above 2.33, same $\Omega_m$', r'$\Lambda$CDM-like above 2.33, $\Omega_m$ lowered 3%']
    for j, k in enumerate(DESI):
        r = load(f'r04_table_{tag(k)}')[:7]; y = [-i-(j-1.5)*.16 for i in range(7)]; a.plot([q['abs_fR0'] for q in r], y, MK[k], color=COL[k], ms=6, mec='white', mew=.7, label=LAB[k]); a.plot(float(load(f'r02_{tag(k)}_2.33')['lower']), -7-(j-1.5)*.16, MK[k], color='white', mec=COL[k], mew=1.4, ms=5.5)
    a.set_xscale('log'); a.set_xlim(.012, 1); a.set_xticks([.02, .05, .1, .2, .5, 1]); a.set_xticklabels(['0.02', '0.05', '0.1', '0.2', '0.5', '1']); a.minorticks_off(); a.set_yticks([-i for i in range(8)]); a.set_yticklabels(names+[r'interval bound $K(2.33)$']); a.axhline(-6.5, color='#666666', lw=.7); a.set_xlabel(r'least $|f_{R0}|$ with $f_R\to0$ at early times'); a.tick_params(axis='y', length=0); a.grid(axis='y', visible=False); a.legend(frameon=False, fontsize=7.5, loc='lower center', bbox_to_anchor=(.35, 1.), ncol=4, columnspacing=1., handletextpad=.2); out(f, 'fig3_early_time')
def fig4():
    f, ax = plt.subplots(1, 2, figsize=(6.9, 2.7), gridspec_kw=dict(wspace=.3))
    for k in DESI:
        for name, lw in (('chain_density', .9), ('adjusted_density', 1.8)):
            r = list(csv.DictReader(open(OUT/f'profile_{tag(k)}_{name}.csv'))); z = np.array([float(q['z']) for q in r]); m = z < 60; y = -np.array([float(q['f_R']) for q in r]); u = np.array([float(q['m=R_f_RR/F']) for q in r]); ax[0].plot(1+z[m], y[m], color=COL[k], ls=LS[k], lw=lw, label=LAB[k] if lw > 1 else None); ax[1].plot(1+z[m], u[m], color=COL[k], ls=LS[k], lw=lw)
    for a, l in zip(ax, (r'$-f_R(z)$', r'$m=Rf_{RR}/F$')): a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(60, 1); a.set_xticks([1, 2, 3.33, 10, 30]); a.set_xticklabels(['1', '2', '3.33', '10', '30']); a.minorticks_off(); a.set_xlabel('$1+z$'); a.set_ylabel(l); a.axvline(3.33, color='#666666', lw=.7)
    ax[0].set_ylim(1e-6, 30); ax[1].set_ylim(1e-6, 1); ax[0].legend(frameon=False, fontsize=7, loc='upper left', handlelength=3); ax[0].set_title('(a)', loc='left', fontsize=9); ax[1].set_title('(b)', loc='left', fontsize=9); out(f, 'fig4_complete_histories')
if __name__ == '__main__': fig1(); fig2(); fig3(); fig4(); print('4 figures written to paper/figures')
