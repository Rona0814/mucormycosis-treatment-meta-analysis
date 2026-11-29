#!/usr/bin/env python3
"""T37 (from T36 script, with overlap rules): treatment factors (surgery, combination antifungal, timing) from the
full-text re-extraction in T36_reextraction.csv.

One estimate per study per analysis. 'Best' = adjusted estimate when the study
reports one, else crude. Layers: all / adjusted only / severity-adjusted only /
crude only. REML tau^2 with Hartung-Knapp CI (primary) and DL (comparison).
"""
from pathlib import Path
import math
import numpy as np
import pandas as pd
from scipy.stats import norm, t as tdist

HERE = Path(__file__).resolve().parent
X = pd.read_csv(HERE/'T36_reextraction.csv', dtype=str, encoding='utf-8-sig').fillna('')
OVERLAP_DROP = {'R005'}  # subgroup of S1195 registry; used only in the pulmonary layer
# Cohort overlap exclusions applied in individual analysis strata
LAYER_DROP = {('surgery', 'all (adjusted if available)'): {'S1466'}, ('surgery', 'crude only'): {'S1466'},
              ('surgery', 'site: pulmonary'): set(), ('af_timing', '*'): {'R046'}}
UNCERTAIN = {'R136', 'R008', 'S1295', 'R072', 'S0867'}
SITE = {'R005': 'pulmonary', 'R012': 'pulmonary', 'S0648': 'pulmonary', 'S0727': 'pulmonary', 'S1394': 'pulmonary',
        'S0800': 'pulmonary', 'S1466': 'pulmonary', 'S1654': 'pulmonary', 'R136': 'pulmonary',
        'R008': 'ROCM', 'S1295': 'ROCM', 'S0314': 'ROCM', 'S0184': 'ROCM', 'R063': 'ROCM', 'S1417': 'ROCM',
        'S0904': 'mixed', 'S1195': 'mixed'}

def f(x):
    try:
        return float(x)
    except ValueError:
        return np.nan

def to_effect(r):
    est, lo, hi = f(r.Estimate), f(r.CI_low), f(r.CI_high)
    if np.isfinite(est) and np.isfinite(lo) and np.isfinite(hi) and est > 0 and lo > 0:
        return math.log(est), (math.log(hi)-math.log(lo))/3.92, 'adj' if r.Effect_type.lower().startswith(('a', 'hr adj')) else 'crude'
    a, b, c, d = (f(r[k]) for k in ('a_exp_died', 'b_exp_surv', 'c_ref_died', 'd_ref_surv'))
    if all(np.isfinite(v) and v > 0 for v in (a, b, c, d)):
        return math.log(a*d/(b*c)), math.sqrt(1/a+1/b+1/c+1/d), 'crude'
    return None

def study_rows(construct):
    rows = []
    for _, r in X[(X.Construct == construct) & X.Usable.isin(['Y', 'overlap', 'crude only'])].iterrows():
        e = to_effect(r)
        if not e:
            continue
        yi, se, kind = e
        rows.append(dict(Rec_ID=r.Rec_ID, yi=yi, se=se, kind=kind, sev=r.Severity_adjusted, usable=r.Usable,
                         exposure=r.Exposure, site=SITE.get(r.Rec_ID, 'other/mixed')))
        # also keep crude 2x2 companion of adjusted rows
        if kind == 'adj':
            a, b, c, d = (f(r[k]) for k in ('a_exp_died', 'b_exp_surv', 'c_ref_died', 'd_ref_surv'))
            if all(np.isfinite(v) and v > 0 for v in (a, b, c, d)):
                rows.append(dict(Rec_ID=r.Rec_ID, yi=math.log(a*d/(b*c)), se=math.sqrt(1/a+1/b+1/c+1/d), kind='crude',
                                 sev='N', usable='crude only', exposure=r.Exposure, site=SITE.get(r.Rec_ID, 'other/mixed')))
    return pd.DataFrame(rows)

def reml(yi, vi):
    tau2 = max(0.0, np.var(yi, ddof=1) - np.mean(vi)) if len(yi) > 1 else 0.0
    for _ in range(200):
        w = 1/(vi+tau2); mu = np.sum(w*yi)/np.sum(w)
        new = max(0.0, tau2 + (np.sum(w**2*((yi-mu)**2 - vi - tau2)) / np.sum(w**2)))
        if abs(new-tau2) < 1e-10:
            break
        tau2 = new
    return tau2

def pool(d):
    k = len(d)
    if k < 2:
        return dict(k=k, OR=math.exp(d.yi.iloc[0]) if k else np.nan)
    yi, vi = d.yi.to_numpy(float), d.se.to_numpy(float)**2
    wi = 1/vi; fe = np.sum(wi*yi)/np.sum(wi); Q = float(np.sum(wi*(yi-fe)**2)); df = k-1
    tau2 = reml(yi, vi); w = 1/(vi+tau2); mu = float(np.sum(w*yi)/np.sum(w)); sm = math.sqrt(1/np.sum(w))
    qh = max(float(np.sum(w*(yi-mu)**2)/df), 1e-12); sh = math.sqrt(qh)*sm; tc = tdist.ppf(0.975, df)
    C = np.sum(wi)-np.sum(wi**2)/np.sum(wi); tdl = max(0.0, (Q-df)/C); wd = 1/(vi+tdl)
    mdl = float(np.sum(wd*yi)/np.sum(wd)); sdl = math.sqrt(1/np.sum(wd))
    out = dict(k=k, OR=math.exp(mu), HK_lo=math.exp(mu-tc*sh), HK_hi=math.exp(mu+tc*sh), HK_P=2*tdist.sf(abs(mu/sh), df),
               DL_OR=math.exp(mdl), DL_lo=math.exp(mdl-1.96*sdl), DL_hi=math.exp(mdl+1.96*sdl), DL_P=2*norm.sf(abs(mdl/sdl)),
               I2=max(0.0, (Q-df)/Q)*100 if Q > 0 else 0.0, tau2=tau2)
    if k >= 3:
        tp = tdist.ppf(0.975, k-2); s = math.sqrt(tau2+sm**2)
        out.update(PI_lo=math.exp(mu-tp*s), PI_hi=math.exp(mu+tp*s))
    return out

def best(d, prefer):
    d = d.copy(); d['rank'] = d.kind.map({prefer: 0}).fillna(1)
    return d.sort_values(['Rec_ID', 'rank']).drop_duplicates('Rec_ID')

def main():
    res, per = [], []
    for construct in ('surgery', 'combination_af', 'af_timing'):
        d = study_rows(construct)
        if d.empty:
            continue
        main_pool = d[~d.Rec_ID.isin(OVERLAP_DROP)]
        layers = {
            'all (adjusted if available)': best(main_pool, 'adj'),
            'adjusted estimates only': best(main_pool[main_pool.kind == 'adj'], 'adj'),
            'severity-adjusted only': best(main_pool[(main_pool.kind == 'adj') & (main_pool.sev == 'Y')], 'adj'),
            'adjusted, not severity-adjusted': best(main_pool[(main_pool.kind == 'adj') & (main_pool.sev != 'Y')], 'adj'),
            'crude only': best(main_pool[main_pool.kind == 'crude'], 'crude'),
        }
        if construct == 'surgery':
            allp = best(d, 'adj')
            for s in ('pulmonary', 'ROCM'):
                sub = allp[allp.site == s]
                if s != 'pulmonary':
                    sub = sub[~sub.Rec_ID.isin(OVERLAP_DROP)]
                layers[f'site: {s}'] = sub
            layers['site: other/mixed'] = best(main_pool[main_pool.Rec_ID != 'S1466'], 'adj').query("site in ['other/mixed','mixed']")
            layers['all, without uncertain-overlap studies'] = best(main_pool[~main_pool.Rec_ID.isin(UNCERTAIN | {'S1466'})], 'adj')
            layers['severity-adjusted, without uncertain-overlap'] = best(main_pool[(main_pool.kind == 'adj') & (main_pool.sev == 'Y') & ~main_pool.Rec_ID.isin(UNCERTAIN)], 'adj')
        if construct == 'af_timing':
            d = d[d.Rec_ID != 'R046']
            layers = {'per-day estimates': best(d[d.exposure.str.contains('per day')], 'adj'),
                      'categorical delay (adjusted if available)': best(d[~d.exposure.str.contains('per day')], 'adj')}
        if construct == 'combination_af':
            layers['all, without uncertain-overlap studies'] = best(main_pool[~main_pool.Rec_ID.isin(UNCERTAIN)], 'adj')
        for name, sub in layers.items():
            sub = sub[~sub.Rec_ID.isin(LAYER_DROP.get((construct, name), set()))]
            r = pool(sub) if len(sub) else dict(k=0)
            res.append(dict(Construct=construct, Layer=name, Studies=' '.join(sorted(sub.Rec_ID)),
                            **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}))
            if len(sub):
                per.append(sub.assign(Construct=construct, Layer=name, ES=np.exp(sub.yi),
                                      lo=np.exp(sub.yi-1.96*sub.se), hi=np.exp(sub.yi+1.96*sub.se)))
    R = pd.DataFrame(res)
    R.to_csv(HERE/'T37_treatment_summary.csv', index=False, encoding='utf-8-sig')
    pd.concat(per).to_csv(HERE/'T37_treatment_per_study.csv', index=False, encoding='utf-8-sig')
    with pd.option_context('display.width', 250, 'display.max_colwidth', 60):
        print(R.drop(columns=['Studies']).to_string())

if __name__ == '__main__':
    main()
