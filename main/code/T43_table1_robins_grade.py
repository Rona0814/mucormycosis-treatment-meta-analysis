#!/usr/bin/env python3
"""Generate Table 1 for 46 studies and apply the archived ROBINS-I and GRADE assessment rules."""
from paths import DATA, OUTPUT as HERE
import math
import re
import numpy as np
import pandas as pd

T38 = pd.read_csv(DATA/'T38_table1.csv', dtype=str, encoding='utf-8-sig').fillna('')
ST = pd.read_csv(DATA/'extraction_all_Study.csv', dtype=str, encoding='utf-8-sig').fillna('').drop_duplicates('Rec_ID').set_index('Rec_ID')
X = pd.read_csv(HERE/'T43_reextraction_combined.csv', dtype=str, encoding='utf-8-sig').fillna('')
P = pd.read_csv(HERE/'T43_treatment_per_study.csv')
S = pd.read_csv(HERE/'T43_treatment_summary.csv')
SENS = pd.read_csv(HERE/'T43_sensitivity.csv')
CR = pd.read_csv(HERE/'T43_control_risk.csv')
ids = sorted(set(P.Rec_ID))
assert len(ids) == 46

NEW = {
    'B06': dict(First_author='Wang J-L', Year='2006', Country='Taiwan', Site='ROCM', N='39', Timepoint='in-hospital',
                Design='Retrospective single-centre cohort (NTUH 1986-2003); surgery analysis in 29 rhinocerebral cases'),
    'B09': dict(First_author='Gouzien L', Year='2024', Country='France', Site='mixed', N='550', Timepoint='90 days',
                Design='Nationwide prospective surveillance (RESSIF 2012-2022), nested cross-sectional analysis'),
    'B10': dict(First_author='Meshram HS', Year='2022', Country='India', Site='ROCM', N='61', Timepoint='study follow-up (median 60 d)',
                Design='Retrospective multicentre cohort (18 centres), kidney transplant recipients with CAM; surgery analysis in 56 ROCM'),
    'B14': dict(First_author='Bennishirur WAA', Year='2026', Country='India', Site='mixed', N='270', Timepoint='in-hospital',
                Design='Retrospective single-centre cohort (Solapur 2021-2022)'),
    'B17': dict(First_author='Balappa', Year='2024', Country='India', Site='mixed', N='130', Timepoint='in-hospital',
                Design='Retrospective single-centre (Bangalore 2021); all 80 deaths + 50 sampled survivors'),
    'B22': dict(First_author='Bharathi', Year='2022', Country='India', Site='mixed', N='214', Timepoint='in-hospital',
                Design='Retrospective single-centre cohort (AIIMS Patna, CAM)'),
}

def est(rid, c):
    y = X[(X.Rec_ID == rid) & (X.Construct == c) & X.Usable.isin(['Y', 'overlap', 'crude only'])]
    if y.empty or not ((P.Rec_ID == rid) & (P.Construct == c)).any():
        return ''
    adj = y[y.Effect_type.str.lower().str.startswith('a')]
    return ('adjusted' + (' (severity)' if (adj.Severity_adjusted == 'Y').any() else '')) if len(adj) else 'crude'

rows = []
for rid in ids:
    if rid in NEW:
        b = dict(Rec_ID=rid, Source='Supplementary search 2026-11', **{k: v for k, v in NEW[rid].items() if k != 'Design'})
        design = NEW[rid]['Design']
    else:
        b = T38[T38.Rec_ID == rid].iloc[0].to_dict()
        design = ST.loc[rid, 'Design'] if rid in ST.index else ''
    b['Design'] = design or 'NR'
    b['Surgery'], b['Combination_AF'], b['Timing'] = est(rid, 'surgery'), est(rid, 'combination_af'), est(rid, 'af_timing')
    rows.append(b)
T1 = pd.DataFrame(rows)[['Rec_ID', 'First_author', 'Year', 'Country', 'Source', 'Design', 'Site', 'N', 'Timepoint', 'Surgery', 'Combination_AF', 'Timing']]
T1.to_csv(HERE/'T43_table1.csv', index=False, encoding='utf-8-sig')

# characteristic counts
num = pd.to_numeric(T1.N, errors='coerce')
n_r005 = float(T1.loc[T1.Rec_ID == 'R005', 'N'].iloc[0])
ch = {
    'studies': len(T1), 'year_min': T1.Year.min(), 'year_max': T1.Year.max(),
    'patients_sum_excl_R005_subgroup': int(num.sum() - n_r005), 'N_median': float(num.median()), 'N_min': int(num.min()), 'N_max': int(num.max()),
    'countries': T1.Country.value_counts().to_dict(), 'sites': T1.Site.value_counts().to_dict(),
    'surgery': T1.Surgery.replace('', 'none').value_counts().to_dict(),
    'combination': T1.Combination_AF.replace('', 'none').value_counts().to_dict(),
    'timing': T1.Timing.replace('', 'none').value_counts().to_dict(),
    'prospective': int(T1.Design.str.contains('rospective', case=False).sum() - T1.Design.str.contains('etrospective', case=False).sum()),
    'multicentre': int(T1.Design.str.contains('multi|nationwide|registry|consortium', case=False, regex=True).sum()),
}
pd.Series({k: str(v) for k, v in ch.items()}).to_csv(HERE/'T43_study_characteristics.csv', header=['value'], encoding='utf-8-sig')

# ---------------- Rule-based ROBINS-I assessment ----------------
ORDER = {'Low': 0, 'Moderate': 1, 'Serious': 2, 'Critical': 3, 'NI': -1}
D2_DESIGN_SUPPORT = {
    'B09': 'Immortal time addressed: landmark at day 1',
    'R070': 'The source reports a time-dependent Cox model. The pooled surgery estimate is crude.',
}
SELECTION_SERIOUS = {'B17': 'all deaths plus a sample of survivors (case-control-like sampling)'}
SUBGROUP_BY_DESIGN = {'B06', 'B10', 'R005', 'S1466'}
rob = []
for (rid, c), grp in P.groupby(['Rec_ID', 'Construct']):
    xr = X[(X.Rec_ID == rid) & (X.Construct == c) & X.Usable.isin(['Y', 'overlap', 'crude only'])]
    adj = xr[xr.Effect_type.str.lower().str.startswith('a')]
    sev = (adj.Severity_adjusted == 'Y').any()
    r = adj.iloc[0] if len(adj) else xr.iloc[0]
    d = {}
    # D1 confounding
    if len(adj) and sev:
        d['D1'] = ('Moderate', 'Adjusted for at least one prespecified severity marker: ' + (r.Covariates[:160] or 'see extraction'))
    elif len(adj):
        d['D1'] = ('Serious', 'Adjusted, but no severity marker in the model: ' + (r.Covariates[:160] or 'covariates not reported'))
    else:
        d['D1'] = ('Critical', 'Unadjusted comparison; confounding by indication (fitness for surgery/treatment) not addressed')
    # D2 selection / immortal time
    if c == 'surgery':
        if rid in D2_DESIGN_SUPPORT:
            d['D2'] = ('Low', D2_DESIGN_SUPPORT[rid])
        elif rid in SELECTION_SERIOUS:
            d['D2'] = ('Serious', SELECTION_SERIOUS[rid])
        else:
            d['D2'] = ('Moderate', 'Surgery occurs after diagnosis and immortal time is not addressed; usually within days of diagnosis, short relative to follow-up')
    elif c == 'combination_af':
        d['D2'] = ('Moderate', 'Regimen classified after start of follow-up; combinations may be started after early failure')
    else:
        d['D2'] = ('Moderate', 'Patients who die early cannot accrue a long delay; time zero differs between studies')
    # D3 classification of interventions
    if rid == 'B14':
        d['D3'] = ('Moderate', 'Surgery labels in Table/Fig-3 contradict text; direction taken from text, abstract and Cox table')
    elif rid == 'B09' and c == 'combination_af':
        d['D3'] = ('Moderate', 'Reference group mixes monotherapy, other drugs and no first-line therapy')
    elif c == 'af_timing':
        d['D3'] = ('Moderate', 'Delay defined from symptom onset, admission or diagnosis depending on study')
    else:
        d['D3'] = ('Low', 'Intervention status recorded from treatment records')
    # D4 deviations
    d['D4'] = ('Low', 'Effect of starting the intervention; all-cause mortality')
    # D5 missing data
    tot = pd.to_numeric(T1.loc[T1.Rec_ID == rid, 'N'], errors='coerce').iloc[0]
    try:
        n2 = sum(float(xr.iloc[0][k]) for k in ('a_exp_died', 'b_exp_surv', 'c_ref_died', 'd_ref_surv'))
    except (ValueError, IndexError):
        n2 = np.nan
    if rid == 'B09':
        d['D5'] = ('Moderate', 'Complete-case analysis; surgery missing in 64 of 433 landmark patients (15%)')
    elif rid in SUBGROUP_BY_DESIGN:
        d['D5'] = ('Low', 'Analysis restricted to a prespecified site subgroup')
    elif np.isfinite(n2) and np.isfinite(tot) and tot > 0:
        q = n2/tot
        lvl = 'Low' if q >= 0.95 else 'Moderate' if q >= 0.80 else 'Serious'
        d['D5'] = (lvl, f'2x2 table covers {int(n2)} of {int(tot)} patients ({q:.0%})')
    else:
        d['D5'] = ('NI', 'Analysed sample size is absent from the extraction for this comparison')
    # D6 outcome
    d['D6'] = ('Low', 'All-cause death is objective')
    # D7 selection of reported result
    txt = (r.Model + ' ' + r.Covariates + ' ' + r.Note).lower()
    if len(adj) and (re.search(r'univariab|stepwise|candidate|significant|backward|forward', txt) or not r.Covariates.strip()):
        d['D7'] = ('Moderate', 'Final model built by data-driven selection or covariates incompletely reported')
    else:
        d['D7'] = ('Low', 'No indication of selective reporting for this comparison')
    known = [v[0] for v in d.values() if v[0] != 'NI']
    overall = max(known, key=lambda z: ORDER[z])
    rob.append(dict(Rec_ID=rid, Construct=c, Estimate_used=('adjusted' if len(adj) else 'crude'), Severity_adjusted='Y' if sev else 'N',
                    **{f'{k}': v[0] for k, v in d.items()}, Overall=overall,
                    **{f'{k}_support': v[1] for k, v in d.items()}))
ROB = pd.DataFrame(rob)
ROB.to_csv(HERE/'T43_robins_i.csv', index=False, encoding='utf-8-sig')

# ---------------- Rule-based GRADE summary of findings ----------------
p0_s = float(CR.loc[CR.Construct == 'surgery', 'median_control_risk'].iloc[0])
def absolute(OR, p0):
    o = p0/(1-p0)*OR
    return o/(1+o)
def per1000(OR, lo, hi, p0):
    f = lambda x: round((absolute(x, p0)-p0)*1000)
    return f(OR), f(hi), f(lo)  # point, least benefit, most benefit
def lay(c, l):
    return S[(S.Construct == c) & (S.Layer == l)].iloc[0]
def robdist(c, l):
    sub = P[(P.Construct == c) & (P.Layer == l)][['Rec_ID']].merge(ROB[ROB.Construct == c], on='Rec_ID')
    return sub.Overall.value_counts().to_dict()
sof = []
def row(outcome, c, l, p0, p0_note, rob_d, inc_d, ind_d, imp_d, pub_d, up, notes):
    r = lay(c, l)
    pt, least, most = per1000(r.OR, r.HK_lo, r.HK_hi, p0)
    score = -sum(x[0] for x in (rob_d, inc_d, ind_d, imp_d, pub_d)) + up[0]
    cert = {2: 'High', 1: 'Moderate', 0: 'Low'}.get(score, 'Very low') if score >= 0 else 'Very low'
    # observational evidence starts at Low (score 0 = Low)
    cert = 'Low' if score == 0 else 'Moderate' if score == 1 else 'High' if score >= 2 else 'Very low'
    sof.append(dict(Outcome=outcome, k=int(r.k), OR_HK=f"{r.OR:.2f} ({r.HK_lo:.2f}-{r.HK_hi:.2f})", I2=f"{r.I2:.0f}%",
                    PI=f"{r.PI_lo:.2f}-{r.PI_hi:.2f}" if pd.notna(r.get('PI_lo')) else '',
                    Assumed_control_risk=f"{p0*1000:.0f} per 1000 ({p0_note})",
                    Risk_difference=f"{pt:+d} per 1000 ({most:+d} to {least:+d})",
                    RoB_distribution=str(robdist(c, l)), Risk_of_bias=rob_d[1], Inconsistency=inc_d[1], Indirectness=ind_d[1],
                    Imprecision=imp_d[1], Publication_bias=pub_d[1], Upgrade=up[1], Certainty=cert, Notes=notes))
cr_note = f"median of {int(CR.loc[CR.Construct=='surgery','n_studies'].iloc[0])} studies' non-surgery groups"
sa = SENS.set_index('Analysis')
row('Death, surgery vs no surgery: severity-adjusted estimates', 'surgery', 'severity-adjusted only', p0_s, cr_note,
    (0, 'Not downgraded: all severity-adjusted studies Moderate overall (no Serious/Critical)'),
    (1, 'Downgraded: I2 85%, prediction interval crosses 1'),
    (0, 'Not downgraded'),
    (0, f"Not downgraded: CI excludes 1 (note aOR-only subset {sa.loc['Surgery, severity-adjusted, aOR only','OR']:.2f}, {sa.loc['Surgery, severity-adjusted, aOR only','HK_lo']:.2f}-{sa.loc['Surgery, severity-adjusted, aOR only','HK_hi']:.2f})"),
    (0, 'Not downgraded: Egger P=0.46 (all studies)'),
    (1, 'Upgraded for large effect: approximate RR < 0.5 at the assumed control risk, consistent across all layers'),
    'Primary evidence for surgery')
row('Death, surgery vs no surgery: all estimates', 'surgery', 'all (adjusted if available)', p0_s, cr_note,
    (1, 'Downgraded: 23/40 estimates crude (ROBINS-I Critical) or not severity-adjusted (Serious)'),
    (0, 'Not downgraded: I2 76% but 37/40 point estimates below 1'),
    (0, 'Not downgraded'), (0, 'Not downgraded'), (0, 'Not downgraded: Egger P=0.46'),
    (0, 'No upgrade (serious risk of bias)'), 'Supporting')
row('Death, combination vs single-agent antifungal therapy', 'combination_af', 'all (adjusted if available)', 0.5, 'assumed; no 2x2 data in reference arms',
    (0, 'Not downgraded: 6/8 estimates severity-adjusted'),
    (1, 'Downgraded: I2 76%; S0867 (critically ill haematology) points the other way'),
    (0, 'Not downgraded'), (1, 'Downgraded: CI 0.30-1.20 includes benefit and harm'), (0, 'Not assessed (k<10)'),
    (0, 'None'), '')
row('Death, per additional day of antifungal delay', 'af_timing', 'per-day estimates', 0.5, 'assumed',
    (1, 'Downgraded: 3/4 estimates crude'), (0, 'Not downgraded: I2 49%'),
    (1, 'Downgraded: time zero differs (symptom onset, admission, diagnosis)'),
    (0, 'Not downgraded for the per-day estimate itself; note 1.05 per day compounds to about 1.4 over a week'),
    (0, 'Not assessed (k<10)'), (0, 'None'), 'Risk difference shown per 1 day of delay')
SOF = pd.DataFrame(sof)
SOF.to_csv(HERE/'T43_grade_sof.csv', index=False, encoding='utf-8-sig')

with pd.option_context('display.width', 250, 'display.max_colwidth', 60):
    print(ch)
    print(ROB.groupby(['Construct', 'Overall']).size())
    print(ROB[['Rec_ID', 'Construct', 'D1', 'D2', 'D3', 'D4', 'D5', 'D6', 'D7', 'Overall']].to_string())
    print(SOF[['Outcome', 'k', 'OR_HK', 'Risk_difference', 'RoB_distribution', 'Certainty']].to_string())
