#!/usr/bin/env python3
"""fig1_sparse_rough.png from r35_filter.json (Round 35, Heart of the Cosmos / D5)."""
import json, math
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

R = json.load(open('r35_filter.json'))
z = [r for r in R if r['theta'] == 0.0]; f = [r for r in R if r['theta'] > 0]
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
for rows, lab, m in [(z, 'ζ', 'o'), (f, 'F$_{0.1}$ (fake)', 's')]:
    X = [r['N'] for r in rows]
    ax[0].loglog(X, [r['Q'] for r in rows], m + '-', label=f'{lab}: full energy Q')
    ax[0].loglog(X, [r['Q_y'] for r in rows], m + '--', label=f'{lab}: rough energy Q$_y$ (U$_y$ − cV)')
    ax[0].loglog(X, [r['E_uncentered_rough'] for r in rows], m + ':', label=f'{lab}: uncentered rough (Codex)')
    ax[1].semilogx(X, [r['ratio_sqrtQy_over_VsqrtQ'] for r in rows], m + '-', label=f'{lab}: √Q$_y$ / (V·√Q)')
    ax[2].semilogx(X, [math.log(r['V_Xy']) / math.log(r['N']) for r in rows], m + '-', label=f'{lab}: log V(X,y) / log X')
ax[0].set_title('(a) rough filtering amplifies, it does not clean\n y = ⌊(log X)²⌋')
ax[0].set_xlabel('X'); ax[0].legend(fontsize=7)
ax[1].set_title('(b) forward filter bound √Q$_y$ ≤ V(X,y)√Q (Prop 35.3)\nis attained up to a factor ≈ 3 for ζ')
ax[1].set_xlabel('X'); ax[1].set_ylim(0, 0.5); ax[1].legend(fontsize=8)
ax[2].set_title('(c) filter cost exponent log V / log X:\n→ 0 in theory (A = 2), ≈ 0.42–0.46 for ζ in range')
ax[2].set_xlabel('X'); ax[2].legend(fontsize=8)
fig.suptitle('Round 35 — sparse GAP-34 on rough integers (Heart of the Cosmos / D5, Golden Physics Project). '
             'No zeros used.', fontsize=10)
fig.tight_layout(); fig.savefig('fig1_sparse_rough.png', dpi=130)
print('wrote fig1_sparse_rough.png')
