#!/usr/bin/env python3
"""Reproduce the T43 primary treatment and sensitivity analyses from the T42 inputs.

Apply the study-level coding for B09, B14 and S0648, then run the pooled,
sensitivity, leave-one-out and small-study-effect analyses.
"""
from paths import CODE, DATA, OUTPUT as HERE
import math
import numpy as np
import pandas as pd
from scipy import stats

X = pd.read_csv(DATA/'T42_reextraction_combined.csv', dtype=str, encoding='utf-8-sig').fillna('')
cols = list(X.columns)

# --- 1. Gouzien 2024 surgery and two-drug antifungal comparisons (Supplementary Table S2)
src_s2 = 'Lancet Reg Health Eur 2024 Supplementary Table S2 (landmark day 1, N=433)'
b09_adj = dict(Rec_ID='B09', Construct='surgery', Exposure='surgical treatment (landmark day 1)', Reference='no surgery',
               Outcome='all-cause death', Timepoint='90 days', Effect_type='aOR', Estimate='0.27', CI_low='0.13', CI_high='0.54',
               Model='multivariable logistic regression, landmark day 1, complete cases (surgery missing n=64)',
               Covariates='age; ICU at diagnosis; main underlying disease (haematological malignancy, burns, SOT, trauma, diabetes, other); localisation (lung, rhino-cerebral, cutaneo-articular, other, disseminated)',
               Severity_adjusted='Y', Usable='Y',
               Note='The adjusted model includes ICU admission at diagnosis and disseminated disease. Supplementary Table S2 reports a univariable OR of 0.23 (0.14–0.36), compared with 0.23 (0.12–0.41) in the main text. The cohort may overlap with R072 and S0867.',
               Source=src_s2)
b09_combo = dict(Rec_ID='B09', Construct='combination_af', Exposure='bitherapy (L-AmB + isavuconazole or posaconazole)',
                 Reference='no bitherapy (monotherapy, other or no first-line therapy)', Outcome='all-cause death', Timepoint='90 days',
                 Effect_type='crude OR', Estimate='1.03', CI_low='0.61', CI_high='1.74', Model='univariable logistic, landmark day 1',
                 Covariates='', Severity_adjusted='N', Usable='Y',
                 Note='The reference group includes patients without two-drug therapy. First-line therapy was unrecorded for 25% of patients in that group. A sensitivity analysis excludes B09.',
                 Source=src_s2)
X = pd.concat([X, pd.DataFrame([b09_adj, b09_combo]).reindex(columns=cols).fillna("")], ignore_index=True)

# --- 2. B14: Cox-model covariates from Table/Fig-5 and text-based surgery counts
m = (X.Rec_ID == 'B14') & (X.Construct == 'surgery')
X.loc[m, 'Covariates'] = 'age group; mode of admission; KOH mount; fungal culture; COVID-19 status; diabetes mellitus'
X.loc[m, 'Note'] = ('Table/Fig-5 reports a no-surgery versus surgery HR of 4.57 (2.29–9.10). The Abstract, Results and Discussion report mean survival '
                    'of 78.5 days with surgery and 30.1 days without surgery. Table/Fig-3 associates 78.5 days with the No label. '
                    'Group assignment follows the text (117 operated patients with 10 deaths and 153 non-operated patients with 56 deaths). '
                    'Table/Fig-3 separately lists 38 patients receiving medical treatment alone, which is incompatible with 153 non-operated patients. '
                    'Sensitivity analyses exclude B14 or reverse the group assignment.')
# --- 2b. Exclude S0648 as a literature-pooled case series
m = X.Rec_ID == 'S0648'
X.loc[m, 'Usable'] = 'N'
X.loc[m, 'Note'] = 'This report pooled hospital cases with 62 previously published cases and met the literature-pooled case series exclusion criterion.'
X.to_csv(HERE/'T43_reextraction_combined.csv', index=False, encoding='utf-8-sig')

# --- 3. run the T37 pipeline with T42/T43 patches
code = (CODE/'T37_treatment_meta.py').read_text(encoding='utf-8')
rep = [("HERE/'T36_reextraction.csv'", "HERE/'T43_reextraction_combined.csv'"),
       ("HERE/'T37_treatment_summary.csv'", "HERE/'T43_treatment_summary.csv'"),
       ("HERE/'T37_treatment_per_study.csv'", "HERE/'T43_treatment_per_study.csv'"),
       ("UNCERTAIN = {'R136', 'R008', 'S1295', 'R072', 'S0867'}",
        "UNCERTAIN = {'R136', 'R008', 'S1295', 'R072', 'S0867', 'B09', 'B10', 'B14', 'B17', 'B22'}"),
       ("'S0904': 'mixed', 'S1195': 'mixed'}",
        "'S0904': 'mixed', 'S1195': 'mixed', 'B06': 'ROCM', 'B10': 'ROCM', 'B12': 'ROCM', 'B28': 'ROCM'}"),
       ("kind=kind, sev=r.Severity_adjusted, usable=r.Usable,",
        "kind=kind, sev=r.Severity_adjusted, usable=r.Usable, etype=('HR' if ('HR' in r.Effect_type.upper() and np.isfinite(f(r.Estimate))) else 'OR'),"),
       ("sev='N', usable='crude only',", "sev='N', usable='crude only', etype='OR',"),
       ("if __name__ == '__main__':\n    main()", "")]
for a, b in rep:
    assert a in code, a
    code = code.replace(a, b)
g = {'__file__': str(HERE/'T43_inner.py'), '__name__': 't43'}
exec(compile(code, 'T37_patched_T43', 'exec'), g)
g['main']()
pool, best, study_rows = g['pool'], g['best'], g['study_rows']
OVERLAP_DROP = g['OVERLAP_DROP']

S = pd.read_csv(HERE/'T43_treatment_summary.csv')
P = pd.read_csv(HERE/'T43_treatment_per_study.csv')
O = pd.read_csv(DATA/'T42_treatment_summary.csv')
S.merge(O[['Construct', 'Layer', 'k', 'OR', 'HK_lo', 'HK_hi', 'HK_P', 'I2']], on=['Construct', 'Layer'], how='left',
        suffixes=('', '_T42')).to_csv(HERE/'T43_vs_T42_comparison.csv', index=False, encoding='utf-8-sig')

def rnd(r):
    return {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}

# --- 4. sensitivity analyses
sens = []
def add(name, construct, sub, note=''):
    r = pool(sub) if len(sub) else dict(k=0)
    sens.append(dict(Analysis=name, Construct=construct, Studies=' '.join(sorted(sub.Rec_ID)), Note=note, **rnd(r)))

ds = study_rows('surgery'); mp = ds[~ds.Rec_ID.isin(OVERLAP_DROP | {'S1466'})]
mp_adj = ds[~ds.Rec_ID.isin(OVERLAP_DROP)]
# OR-only: drop HR estimates; a study whose adjusted estimate is an HR contributes its crude 2x2 OR if it has one
add('Surgery, all, OR only (HR replaced by crude 2x2 OR where available)', 'surgery', best(mp[mp.etype == 'OR'], 'adj'))
hr_ids = set(mp[(mp.etype == 'HR')].Rec_ID)
add('Surgery, all, OR only (studies reporting any HR removed)', 'surgery', best(mp[~mp.Rec_ID.isin(hr_ids)], 'adj'))
add('Surgery, adjusted only, aOR only', 'surgery', best(mp_adj[(mp_adj.kind == 'adj') & (mp_adj.etype == 'OR')], 'adj'))
add('Surgery, adjusted only, aHR only', 'surgery', best(mp_adj[(mp_adj.kind == 'adj') & (mp_adj.etype == 'HR')], 'adj'))
add('Surgery, severity-adjusted, aOR only', 'surgery', best(mp_adj[(mp_adj.kind == 'adj') & (mp_adj.sev == 'Y') & (mp_adj.etype == 'OR')], 'adj'))
add('Surgery, severity-adjusted, aHR only', 'surgery', best(mp_adj[(mp_adj.kind == 'adj') & (mp_adj.sev == 'Y') & (mp_adj.etype == 'HR')], 'adj'))
add('Surgery, crude only, OR only', 'surgery', best(mp[(mp.kind == 'crude') & (mp.etype == 'OR')], 'crude'))
# B14
add('Surgery, all, without B14', 'surgery', best(mp[mp.Rec_ID != 'B14'], 'adj'))
add('Surgery, adjusted only, without B14', 'surgery', best(mp_adj[(mp_adj.kind == 'adj') & (mp_adj.Rec_ID != 'B14')], 'adj'))
add('Surgery, crude only, without B14', 'surgery', best(mp[(mp.kind == 'crude') & (mp.Rec_ID != 'B14')], 'crude'))
rev = mp.copy(); i = (rev.Rec_ID == 'B14') & (rev.kind == 'crude'); rev.loc[i, 'yi'] = -rev.loc[i, 'yi']
add('Surgery, crude only, B14 2x2 reversed (table labels taken literally)', 'surgery', best(rev[rev.kind == 'crude'], 'crude'))
# combination
dc = study_rows('combination_af'); dc = dc[~dc.Rec_ID.isin(OVERLAP_DROP)]
add('Combination, all, without B09', 'combination_af', best(dc[dc.Rec_ID != 'B09'], 'adj'))
add('Combination, all, OR only', 'combination_af', best(dc[dc.etype == 'OR'], 'adj'))
add('Combination, all, without S0867', 'combination_af', best(dc[dc.Rec_ID != 'S0867'], 'adj'))
add('Combination, all, without S0867 and B09', 'combination_af', best(dc[~dc.Rec_ID.isin({'S0867', 'B09'})], 'adj'))
# zero-cell 0.5 correction
base = P[(P.Construct == 'surgery') & (P.Layer == 'all (adjusted if available)')][['Rec_ID', 'yi', 'se']]
zc = []
for _, r in X[(X.Construct == 'surgery') & (X.Usable == 'Y')].iterrows():
    try:
        a, b, c, d = (float(r[k]) for k in ('a_exp_died', 'b_exp_surv', 'c_ref_died', 'd_ref_surv'))
    except ValueError:
        continue
    if min(a, b, c, d) == 0 and r.Rec_ID not in set(base.Rec_ID):
        a, b, c, d = a+.5, b+.5, c+.5, d+.5
        zc.append(dict(Rec_ID=r.Rec_ID, yi=math.log(a*d/(b*c)), se=math.sqrt(1/a+1/b+1/c+1/d)))
add('Surgery, all + zero-cell studies (0.5 continuity correction)', 'surgery', pd.concat([base, pd.DataFrame(zc)]))
SENS = pd.DataFrame(sens); SENS.to_csv(HERE/'T43_sensitivity.csv', index=False, encoding='utf-8-sig')

# leave-one-out
loo = []
for c, l in [('surgery', 'all (adjusted if available)'), ('surgery', 'adjusted estimates only'), ('surgery', 'severity-adjusted only'),
             ('surgery', 'site: ROCM'), ('combination_af', 'all (adjusted if available)'), ('af_timing', 'per-day estimates')]:
    sub = P[(P.Construct == c) & (P.Layer == l)]
    for rid in sub.Rec_ID:
        loo.append(dict(Construct=c, Layer=l, Dropped=rid, **rnd(pool(sub[sub.Rec_ID != rid]))))
LOO = pd.DataFrame(loo); LOO.to_csv(HERE/'T43_loo.csv', index=False, encoding='utf-8-sig')

# Egger
eg = []
for l in ['all (adjusted if available)', 'crude only', 'adjusted estimates only']:
    sub = P[(P.Construct == 'surgery') & (P.Layer == l)]
    res = stats.linregress(1/sub.se, sub.yi/sub.se)
    t = res.intercept/res.intercept_stderr
    eg.append(dict(Layer='Surgery, ' + l, k=len(sub), Egger_intercept=round(res.intercept, 3), SE=round(res.intercept_stderr, 3),
                   P=round(2*stats.t.sf(abs(t), len(sub)-2), 4)))
pd.DataFrame(eg).to_csv(HERE/'T43_egger.csv', index=False, encoding='utf-8-sig')

# E-values (common outcome: RR ~ sqrt(OR))
def ev(rr):
    rr = 1/rr if rr < 1 else rr
    return rr + math.sqrt(rr*(rr-1))
E = []
for l in ['all (adjusted if available)', 'adjusted estimates only', 'severity-adjusted only']:
    r = S[(S.Construct == 'surgery') & (S.Layer == l)].iloc[0]
    E.append(dict(Layer=l, k=r.k, OR=r.OR, HK_hi=r.HK_hi, E_point=round(ev(math.sqrt(r.OR)), 2),
                  E_CI=round(ev(math.sqrt(r.HK_hi)), 2) if r.HK_hi < 1 else 1.0))
pd.DataFrame(E).to_csv(HERE/'T43_evalues.csv', index=False, encoding='utf-8-sig')

# baseline (control-group) risk for GRADE absolute effects: median death proportion in the reference arm of 2x2 tables
ids47 = set(P.Rec_ID)
cr = {}
for c in ('surgery', 'combination_af'):
    v = []
    for _, r in X[(X.Construct == c) & (X.Usable == 'Y') & X.Rec_ID.isin(ids47)].iterrows():
        try:
            cc, dd = float(r.c_ref_died), float(r.d_ref_surv)
        except ValueError:
            continue
        if cc + dd > 0:
            v.append(cc/(cc+dd))
    cr[c] = (float(np.median(v)), len(v), float(np.percentile(v, 25)), float(np.percentile(v, 75))) if v else None
pd.DataFrame([dict(Construct=k, median_control_risk=v[0], n_studies=v[1], q25=v[2], q75=v[3]) for k, v in cr.items() if v]).to_csv(
    HERE/'T43_control_risk.csv', index=False, encoding='utf-8-sig')

with pd.option_context('display.width', 250, 'display.max_colwidth', 80):
    print(S.drop(columns=['Studies']).to_string())
    print(SENS.drop(columns=['Studies', 'Note']).to_string())
    print(pd.DataFrame(eg)); print(pd.DataFrame(E)); print(cr)
    for (c, l), grp in LOO.groupby(['Construct', 'Layer']):
        print(c, l, 'LOO OR range', grp.OR.min(), grp.OR.max(), 'max P', grp.HK_P.max())
