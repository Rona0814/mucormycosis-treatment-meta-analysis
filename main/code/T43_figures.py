#!/usr/bin/env python3
"""T43 figures: (1) summary forest of analysis layers and key sensitivity analyses;
(2) surgery per-study forest grouped by adjustment status, with subgroup diamonds."""
from paths import OUTPUT as HERE
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

S = pd.read_csv(HERE/'T43_treatment_summary.csv'); SE = pd.read_csv(HERE/'T43_sensitivity.csv')
P = pd.read_csv(HERE/'T43_treatment_per_study.csv'); T1 = pd.read_csv(HERE/'T43_table1.csv', dtype=str)
INK, MUTED, ACC = '#1f2937', '#6b7280', '#1d4e89'

# ---- figure 1: summary
items = [('Surgery', None, None)]
for l, lab in [('all (adjusted if available)', 'All studies'), ('adjusted estimates only', 'Adjusted estimates'),
               ('severity-adjusted only', 'Severity-adjusted'), ('adjusted, not severity-adjusted', 'Adjusted, not severity-adjusted'),
               ('crude only', 'Crude estimates'), ('site: pulmonary', 'Pulmonary'), ('site: ROCM', 'Rhino-orbito-cerebral'),
               ('site: other/mixed', 'Mixed sites'), ('all, without uncertain-overlap studies', 'Without possible overlap')]:
    items.append((lab, S[(S.Construct == 'surgery') & (S.Layer == l)].iloc[0], 'layer'))
for a, lab in [('Surgery, all, OR only (HR replaced by crude 2x2 OR where available)', 'OR estimates only'),
               ('Surgery, severity-adjusted, aOR only', 'Severity-adjusted, aOR only'),
               ('Surgery, all + zero-cell studies (0.5 continuity correction)', 'Plus zero-cell studies (+0.5)')]:
    items.append((lab, SE[SE.Analysis == a].iloc[0], 'sens'))
items.append(('Combination antifungal therapy', None, None))
for l, lab in [('all (adjusted if available)', 'All studies'), ('severity-adjusted only', 'Severity-adjusted')]:
    items.append((lab, S[(S.Construct == 'combination_af') & (S.Layer == l)].iloc[0], 'layer'))
items.append(('Without S0867', SE[SE.Analysis == 'Combination, all, without S0867'].iloc[0], 'sens'))
items.append(('Antifungal delay', None, None))
items.append(('Per day of delay', S[(S.Construct == 'af_timing') & (S.Layer == 'per-day estimates')].iloc[0], 'layer'))
items.append(('Categorical delay', S[(S.Construct == 'af_timing') & (S.Layer.str.startswith('categorical'))].iloc[0], 'layer'))

n = len(items); fig, ax = plt.subplots(figsize=(10, 0.34*n + 1.2)); y = n - 1
for lab, r, kind in items:
    if r is None:
        ax.text(-0.62, y, lab, transform=ax.get_yaxis_transform(), ha='left', va='center', fontsize=9, fontweight='bold', color=INK)
    else:
        col = ACC if kind == 'layer' else MUTED
        ax.plot([r.HK_lo, r.HK_hi], [y, y], color=col, lw=1.4)
        ax.plot(r.OR, y, 'D' if kind == 'layer' else 'o', color=col, ms=5)
        ax.text(-0.6, y, ('   ' if kind == 'layer' else '   • ') + lab, transform=ax.get_yaxis_transform(), ha='left', va='center', fontsize=8.5, color=INK)
        ax.text(1.03, y, f"{int(r.k)}", transform=ax.get_yaxis_transform(), ha='center', va='center', fontsize=8.5, color=INK)
        ax.text(1.09, y, f"{r.OR:.2f} ({r.HK_lo:.2f}–{r.HK_hi:.2f})", transform=ax.get_yaxis_transform(), ha='left', va='center', fontsize=8.5, color=INK)
        ax.text(1.50, y, f"{r.I2:.0f}%", transform=ax.get_yaxis_transform(), ha='left', va='center', fontsize=8.5, color=INK)
    y -= 1
for xx, t in [(1.03, 'k'), (1.09, 'OR (95% CI)'), (1.50, 'I²')]:
    ax.text(xx, n - 0.6, t, transform=ax.get_yaxis_transform(), ha='center' if t == 'k' else 'left', va='bottom', fontsize=8.5, fontweight='bold', color=INK)
ax.axvline(1, color=MUTED, lw=0.8, ls='--'); ax.set_xscale('log'); ax.set_xlim(0.05, 20)
ax.set_xticks([0.1, 0.25, 0.5, 1, 2, 5]); ax.set_xticklabels(['0.1', '0.25', '0.5', '1', '2', '5'])
ax.set_ylim(-0.8, n + 0.2); ax.set_yticks([]); [ax.spines[s].set_visible(False) for s in ('left', 'right', 'top')]
ax.set_xlabel('Odds ratio for death (REML, Hartung–Knapp 95% CI)   ← favours intervention', fontsize=8.5, color=INK)
fig.subplots_adjust(left=0.36, right=0.60, top=0.96, bottom=0.07)
fig.savefig(HERE/'T43_fig2_summary_forest.png', dpi=220); plt.close(fig)

# ---- figure 2: surgery per study by adjustment group
A = P[(P.Construct == 'surgery') & (P.Layer == 'all (adjusted if available)')].copy()
A['grp'] = np.where((A.kind == 'adj') & (A.sev == 'Y'), 'Severity-adjusted', np.where(A.kind == 'adj', 'Adjusted, not severity-adjusted', 'Crude'))
name = T1.set_index('Rec_ID')
import re, math
from scipy.stats import t as tdist
def surname(a):
    return ' '.join(w for w in a.split(' ') if not re.fullmatch(r'[A-Z]{1,3}|[A-Z]-[A-Z]', w))
A['label'] = [f"{surname(name.loc[r,'First_author'])} {name.loc[r,'Year']}" for r in A.Rec_ID]
def hk(d):
    yi, vi = d.yi.to_numpy(float), d.se.to_numpy(float)**2; k = len(yi); wi = 1/vi
    fe = (wi*yi).sum()/wi.sum(); Q = float((wi*(yi-fe)**2).sum())
    tau2 = max(0.0, np.var(yi, ddof=1) - vi.mean())
    for _ in range(200):
        w = 1/(vi+tau2); mu = (w*yi).sum()/w.sum(); new = max(0.0, tau2 + (w**2*((yi-mu)**2 - vi - tau2)).sum()/(w**2).sum())
        if abs(new-tau2) < 1e-10: break
        tau2 = new
    w = 1/(vi+tau2); mu = (w*yi).sum()/w.sum(); sm = math.sqrt(1/w.sum()); qh = max(float((w*(yi-mu)**2).sum()/(k-1)), 1e-12)
    sh = math.sqrt(qh)*sm; tc = tdist.ppf(0.975, k-1)
    return pd.Series(dict(k=k, OR=math.exp(mu), HK_lo=math.exp(mu-tc*sh), HK_hi=math.exp(mu+tc*sh), I2=max(0.0, (Q-(k-1))/Q)*100))
lay = {'Severity-adjusted': 'severity-adjusted only', 'Adjusted, not severity-adjusted': 'adjusted, not severity-adjusted', 'Crude': 'crude only'}
rows = []
for g in ['Severity-adjusted', 'Adjusted, not severity-adjusted', 'Crude']:
    rows.append(('head', g, None))
    for _, r in A[A.grp == g].sort_values('ES').iterrows():
        rows.append(('study', r.label + ('  (' + r.etype + ')' if r.etype == 'HR' else ''), r))
    s = hk(A[A.grp == g])
    rows.append(('sum', f"Subtotal (k={int(s.k)}), I²={s.I2:.0f}%", s))
s = S[(S.Construct == 'surgery') & (S.Layer == 'all (adjusted if available)')].iloc[0]
rows.append(('sum', f"Overall (k={int(s.k)}), I²={s.I2:.0f}%", s))
n = len(rows); fig, ax = plt.subplots(figsize=(8.6, 0.2*n + 1.3)); y = n - 1
for kind, lab, r in rows:
    if kind == 'head':
        ax.text(-0.55, y, lab, transform=ax.get_yaxis_transform(), fontsize=8, fontweight='bold', va='center', color=INK)
    elif kind == 'study':
        ax.plot([r.lo, r.hi], [y, y], color=INK, lw=0.8); ax.plot(r.ES, y, 's', color=INK, ms=3)
        ax.text(-0.52, y, lab, transform=ax.get_yaxis_transform(), fontsize=7, va='center', color=INK)
        ax.text(1.02, y, f"{r.ES:.2f} ({r.lo:.2f}–{r.hi:.2f})", transform=ax.get_yaxis_transform(), fontsize=7, va='center', color=INK)
    else:
        ax.fill([r.HK_lo, r.OR, r.HK_hi, r.OR], [y, y+0.35, y, y-0.35], color=ACC)
        ax.text(-0.52, y, lab, transform=ax.get_yaxis_transform(), fontsize=7.5, va='center', fontweight='bold', color=ACC)
        ax.text(1.02, y, f"{r.OR:.2f} ({r.HK_lo:.2f}–{r.HK_hi:.2f})", transform=ax.get_yaxis_transform(), fontsize=7.5, va='center', fontweight='bold', color=ACC)
    y -= 1
ax.axvline(1, color=MUTED, lw=0.8, ls='--'); ax.set_xscale('log'); ax.set_xlim(0.005, 50)
ax.set_xticks([0.01, 0.1, 1, 10]); ax.set_xticklabels(['0.01', '0.1', '1', '10'])
ax.set_ylim(-0.8, n); ax.set_yticks([]); [ax.spines[s].set_visible(False) for s in ('left', 'right', 'top')]
ax.set_xlabel('OR (or HR) for death, surgery vs no surgery   ← favours surgery', fontsize=8, color=INK)
fig.subplots_adjust(left=0.36, right=0.78, top=0.98, bottom=0.05)
fig.savefig(HERE/'T43_fig3_surgery_forest_by_adjustment.png', dpi=220); plt.close(fig)
print('ok')
