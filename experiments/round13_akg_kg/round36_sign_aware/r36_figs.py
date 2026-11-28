#!/usr/bin/env python3
"""fig1_sign_aware.png from r36_results.json (Round 36, Heart of the Cosmos / D5)."""
import json, math, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

DIR = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(DIR, 'r36_results.json')))
ABEL = R['A_abel_constants']

fig, ax = plt.subplots(2, 2, figsize=(12.5, 8.8))

# (a) Q, the target quantity
style = {
    'ZETA': ('o-', 'C0', 'ζ'),
    'FTH0.1': ('s-', 'C1', r'$F_{0.1}$'),
    'LIOU': ('^-', 'C3', r'Liouville twist ($\mu^2$)'),
    'EPS': ('D-', 'C2', 'EPS'),
    'DH': ('x-', 'C4', 'DH'),
    'BEUR': ('P-', 'C5', 'Beurling (X=3e4 only)'),
}
for name, (fmt, col, lab) in style.items():
    Qs = R['Q'][name]['Q']
    Xs = [int(k) for k in Qs]
    Ys = [Qs[str(x)] for x in Xs]
    ax[0, 0].loglog(Xs, Ys, fmt, color=col, label=lab, ms=6)
ax[0, 0].set_title('(a) Target quantity $Q(X)$\nζ nearly flat; $F_{0.1}$, EPS, Liouville grow')
ax[0, 0].set_xlabel('X')
ax[0, 0].set_ylabel('Q')
ax[0, 0].legend(fontsize=7, loc='upper left')

# (b) full |S(k^2)| at trustworthy samples (x <= N/10)
def squares(name, xmax):
    rows = []
    for r in R['A'][name]['rows']:
        x = r['x']
        k = math.sqrt(x)
        if abs(k - round(k)) > 1e-9:
            continue
        if x > xmax:
            continue
        rows.append((k, r['S'], r['S_rough'], r['absS_over_k'], r['absSr_over_sqrtx']))
    # unique k
    seen = set(); out = []
    for t in rows:
        if t[0] in seen:
            continue
        seen.add(t[0]); out.append(t)
    return out

for name, (fmt, col, lab), xmax in [
    ('ZETA', style['ZETA'], 1e5),
    ('FTH0.1', style['FTH0.1'], 1e5),
    ('LIOU', style['LIOU'], 1e5),
    ('EPS', style['EPS'], 1e5),
    ('DH', style['DH'], 1e5),
    ('BEUR', style['BEUR'], 3e3),  # BEUR N=3e4, keep x<=N/10
]:
    pts = squares(name, xmax)
    if not pts:
        continue
    ks = [p[0] for p in pts]
    Ss = [p[1] for p in pts]
    ax[0, 1].plot(ks, Ss, fmt, color=col, label=lab, ms=6)
ax[0, 1].axhline(-2.0, color='C0', ls=':', lw=1, label=r'$1/\zeta(0)=-2$')
ax[0, 1].axhline(ABEL['FTH0.1'], color='C1', ls=':', lw=1,
                 label=r'$1/(\zeta(-0.1)\zeta(0.1))\approx 3.974$')
ax[0, 1].set_title(r'(b) Full Abel sum $S(k^2)$ (trusted x <= N/10)' + '\n'
                   r'ζ and $F_{0.1}$ both sit at their $s=0$ constants; this test does not separate them')
ax[0, 1].set_xlabel('k  (sample at $x=k^2$)')
ax[0, 1].set_ylabel('S(k²)')
ax[0, 1].legend(fontsize=6.5, loc='upper left')

# (c) rough |S^y|/sqrt(x) grows for zeta and F_theta
for name, (fmt, col, lab), xmax in [
    ('ZETA', style['ZETA'], 1e5),
    ('FTH0.1', style['FTH0.1'], 1e5),
    ('LIOU', style['LIOU'], 1e5),
    ('EPS', style['EPS'], 1e5),
]:
    pts = squares(name, xmax)
    ax[1, 0].plot([p[0] for p in pts], [p[4] for p in pts], fmt, color=col, label=lab, ms=6)
ax[1, 0].set_title(r'(c) Rough restriction $|S^y(k^2)|/\sqrt{k^2}$'
                   '\n' + r'grows for ζ itself — discarded as a ζ-passing test')
ax[1, 0].set_xlabel('k')
ax[1, 0].set_ylabel(r'$|S^y|/\sqrt{x}$')
ax[1, 0].legend(fontsize=7)

# (d) Fejér G full vs rough
for name, (fmt, col, lab) in [
    ('ZETA', style['ZETA']),
    ('FTH0.1', style['FTH0.1']),
    ('EPS', style['EPS']),
    ('DH', style['DH']),
]:
    rows = R['B'][name]['rows']
    Xs = [r['X'] for r in rows]
    ax[1, 1].loglog(Xs, [r['full']['G'] for r in rows], fmt, color=col, label=f'{lab}  G (full)', ms=6)
    ax[1, 1].loglog(Xs, [abs(r['rough']['G']) for r in rows], fmt.replace('-', '--'), color=col,
                    label=f'{lab}  $G_{{\\mathrm{{rough}}}}$', ms=5, alpha=0.85)
ax[1, 1].set_title('(d) Fejér residual $G$ (full) vs $G$ on $y$-rough support\n'
                   r'full $G$ separates ζ from $F_{0.1}$; rough $G$ grows for ζ too')
ax[1, 1].set_xlabel('X')
ax[1, 1].set_ylabel('G')
ax[1, 1].legend(fontsize=6, ncol=2)

fig.suptitle('Round 36 — sign-aware candidates, fake-first (Heart of the Cosmos / D5).  No zeros used as inputs.',
             fontsize=11)
fig.tight_layout()
out = os.path.join(DIR, 'fig1_sign_aware.png')
fig.savefig(out, dpi=130)
print('wrote', out)
