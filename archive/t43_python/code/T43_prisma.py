#!/usr/bin/env python3
"""Generate the PRISMA 2020 flow from the archived search and screening counts."""
from paths import OUTPUT as HERE
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

C = dict(
    pm1=182, pm2=1739, oth=4035, dup=875, pre_excl=1242, pre_conf=907,
    scr_pm=182 + 1739, scr_oth=1918, ex_pm=71 + 1425, ex_oth_kw=1751, ex_oth_ta=138,
    sought_pm=111 + 314, sought_oth=29, notret_pm=13, notret_oth=4,
)
C['ident'] = C['pm1'] + C['pm2'] + C['oth']
C['screened'] = C['scr_pm'] + C['scr_oth']
C['excluded_ta'] = C['ex_pm'] + C['ex_oth_kw'] + C['ex_oth_ta']
C['sought'] = C['sought_pm'] + C['sought_oth']
C['notret'] = C['notret_pm'] + C['notret_oth']
C['assessed'] = C['sought'] - C['notret']
EX = {  # Full-text exclusion reasons across both search streams
    'Mucormycosis data not separable from other moulds (E6)': 64 + 4,
    'Case report or <10 patients (E2)': 37,
    'No extractable factor-death data (E7)': 29 + 4,
    'Review or systematic review (E1)': 9 + 2,
    'Literature-pooled case series (E8)': 7 + 1,
    'No mortality outcome (E4)': 5,
    'Animal or in-vitro study (E3)': 4,
    'Incidence only (E5)': 3,
    'Duplicate report of an included study': 2,
    'Preprint': 1,
}
C['ft_excl'] = sum(EX.values())
C['ft_incl'] = C['assessed'] - C['ft_excl']
C['overlap'] = 4
C['review'] = C['ft_incl'] - C['overlap']
C['pooled'] = 46
C['zerocell'] = 3
assert C['ft_incl'] == 64 + 187 + 14 and C['review'] == 261, C

rows = [(k, v) for k, v in C.items()] + [('FT exclusion: ' + k, v) for k, v in EX.items()]
pd.DataFrame(rows, columns=['Item', 'n']).to_csv(HERE/'T43_prisma_counts_v2.csv', index=False, encoding='utf-8-sig')

INK, EDGE, FILL, SIDE = '#1f2937', '#1d4e89', '#eef3f9', '#f6f6f6'
fig, ax = plt.subplots(figsize=(11, 13.5)); ax.set_xlim(0, 100); ax.set_ylim(0, 135); ax.axis('off')
def box(x, y, w, h, text, side=False, fs=9):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.3,rounding_size=0.8', fc=SIDE if side else FILL, ec=EDGE, lw=1))
    ax.text(x + 1.5, y + h - 1.5, text, va='top', ha='left', fontsize=fs, color=INK, linespacing=1.35)
def arrow(x1, y1, x2, y2):
    ax.annotate('', xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle='-|>', color=EDGE, lw=1))
f = lambda n: f'{n:,}'
# stage labels
for y, t in [(121, 'Identification'), (85, 'Screening'), (30, 'Included')]:
    ax.text(1, y, t, rotation=90, fontsize=10, fontweight='bold', color=EDGE, va='center')
L, W, R, WR = 6, 46, 57, 41
box(L, 113, W, 17, f"Records identified (n = {f(C['ident'])})\n  PubMed, initial search: {f(C['pm1'])}\n  PubMed, supplementary search: {f(C['pm2'])}\n  Four-database search including PubMed\n  (4 Sep 2026; deduplicated within branch): {f(C['oth'])}")
box(R, 113, WR, 17, f"Records removed before screening\n  Duplicates with PubMed set: {f(C['dup'])}\n  Conference abstracts: {f(C['pre_conf'])}\n  Reviews, letters, preprints: {f(C['pre_excl']-C['pre_conf'])}", side=True)
arrow(L+W, 121.5, R, 121.5); arrow(L+W/2, 113, L+W/2, 101)
box(L, 90, W, 11, f"Records screened (n = {f(C['screened'])})\n  PubMed: {f(C['scr_pm'])}; four-database branch: {f(C['scr_oth'])}")
box(R, 90, WR, 11, f"Records excluded (n = {f(C['excluded_ta'])})\n  Title/abstract: {f(C['ex_pm']+C['ex_oth_ta'])}\n  Keyword pre-screen (four-database branch): {f(C['ex_oth_kw'])}", side=True)
arrow(L+W, 95.5, R, 95.5); arrow(L+W/2, 90, L+W/2, 83)
box(L, 75, W, 8, f"Reports sought for retrieval (n = {f(C['sought'])})")
box(R, 75, WR, 8, f"Reports not retrieved (n = {f(C['notret'])})", side=True)
arrow(L+W, 79, R, 79); arrow(L+W/2, 75, L+W/2, 68)
box(L, 60, W, 8, f"Reports assessed for eligibility (n = {f(C['assessed'])})")
ex_text = f"Reports excluded (n = {f(C['ft_excl'])})\n" + '\n'.join(f"  {k}: {v}" for k, v in EX.items())
box(R, 44, WR, 24, ex_text, side=True, fs=8.3)
arrow(L+W, 64, R, 64); arrow(L+W/2, 60, L+W/2, 53)
box(L, 45, W, 8, f"Reports included at full text (n = {f(C['ft_incl'])})")
box(R, 36, WR, 6, f"Overlapping cohorts removed (n = {C['overlap']})", side=True)
arrow(L+W/2, 45, L+W/2, 34)
ax.annotate('', xy=(R, 39), xytext=(L+W/2, 39), arrowprops=dict(arrowstyle='-|>', color=EDGE, lw=1))
box(L, 26, W, 8, f"Studies included in the systematic review (n = {f(C['review'])})")
arrow(L+W/2, 26, L+W/2, 19)
box(L, 5, W, 14, f"Studies in pooled treatment analyses (n = {C['pooled']})\n  Surgery: 42 (40 in the overall pool)\n  Combination antifungal therapy: 8\n  Timing of antifungal therapy: 8\n  + {C['zerocell']} zero-cell studies in sensitivity analysis only")
ax.text(50, 1, 'S0648 was excluded at full text because its hospital series included 62 previously published cases.',
        ha='center', fontsize=7.5, color='#6b7280')
fig.tight_layout(); fig.savefig(HERE/'T43_fig1_prisma.png', dpi=220); plt.close(fig)
print(C)
