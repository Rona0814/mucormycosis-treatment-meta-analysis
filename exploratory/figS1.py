# Supplementary Figure S1: exploratory treatment comparisons (PROSPERO amendment), updated 2026-11-29 with screening-audit studies
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

analysis_dir = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description="Generate Supplementary Figure S1.")
parser.add_argument("output_dir", nargs="?", type=Path, default=analysis_dir / "outputs")
output_dir = parser.parse_args().output_dir
figure_dir = output_dir / "fig"
plt.rcParams["font.family"] = (
    "Inter" if any(font.name == "Inter" for font in font_manager.fontManager.ttflist) else "sans-serif"
)
with (analysis_dir / "reference_results" / "pooled.csv").open(encoding="utf-8-sig", newline="") as baseline:
    R = [r for r in csv.DictReader(baseline) if r["Layer"]=="all" and r["Measure"]=="binary"]
with (output_dir / "S1_update_results.csv").open(encoding="utf-8-sig", newline="") as updated:
    U = {r["Code"]: r for r in csv.DictReader(updated) if r["Analysis"]=="all, with screening-audit studies"}
def get(code):
    if code in U: u = U[code]; return dict(k=u["k"], est=u["est"], lo=u["lo"], hi=u["hi"], I2=u["I2"], new=True)
    r = [x for x in R if x["Code"]==code][0]; return dict(k=r["k"], est=r["est"], lo=r["lo"], hi=r["hi"], I2=r["I2"], new=False)
rows = [("h","Surgical strategy"),("m","Early vs delayed surgery","SURG_EARLY"),("m","Complete resection vs partial debridement","SURG_COMPLETE"),
        ("m","Repeated vs single debridement","SURG_REPEAT"),("m","Endoscopic vs open surgery","SURG_ENDO"),("m","Orbital exenteration vs none","SURG_EXENT"),
        ("h","Antifungal choice"),("m","Lipid vs conventional AmB","AF_LIPID"),("m","High- vs standard-dose AmB","AF_HIGHDOSE"),
        ("m","First-line isavuconazole/posaconazole vs AmB","AF_AZOLE1L"),("m","Step-down to oral azole","AF_STEPDOWN"),("m","Breakthrough on mould-active prophylaxis","AF_BREAKTHROUGH"),
        ("h","Local and adjunctive therapy"),("m","Retrobulbar AmB (TRAMB)","ADJ_TRAMB"),("m","G-CSF, GM-CSF or granulocytes","ADJ_GCSF")]
NAVY, TXT, REF = "#1F4E89", "#182737", "#6B7280"; XL, XH = 0.01, 500
f2 = lambda x: f"{float(x):.2f}"
n = len(rows); fig = plt.figure(figsize=(11, 0.4*n+1.9)); ax = fig.add_axes([0.47, 0.17, 0.22, 0.78])
ax.set_xscale("log"); ax.set_xlim(XL, XH); ax.set_ylim(n+0.3, -0.9); ax.axvline(1, color=REF, ls="--", lw=1)
ax.set_yticks([]); [s.set_visible(False) for k,s in ax.spines.items() if k!="bottom"]
ax.set_xticks([0.01,0.1,1,10,100]); ax.set_xticklabels(["0.01","0.1","1","10","100"], fontsize=10); ax.minorticks_off()
import matplotlib.transforms as mt
tr = mt.blended_transform_factory(fig.transFigure, ax.transData)
for X,t in [(0.745,"k"),(0.76,"OR (95% CI)"),(0.94,"I²")]: ax.text(X, -0.6, t, transform=tr, fontsize=11, weight="bold", color=TXT, ha="right" if t=="k" else "left")
for i, r in enumerate(rows):
    if r[0]=="h": ax.text(0.03, i, r[1], transform=tr, fontsize=11.5, weight="bold", color=TXT, va="center"); continue
    _, lab, code = r; d = get(code); o, lo, hi = float(d["est"]), float(d["lo"]), float(d["hi"])
    ax.plot([max(lo,XL), min(hi,XH)], [i,i], color=NAVY, lw=2); ax.plot(o, i, marker="D", ms=8, color=NAVY)
    if hi > XH: ax.annotate("", xy=(XH, i), xytext=(XH*0.6, i), arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=2))
    ax.text(0.05, i, lab + (" †" if d["new"] else ""), transform=tr, fontsize=11, color=TXT, va="center")
    ax.text(0.745, i, str(int(float(d["k"]))), transform=tr, fontsize=11, color=TXT, va="center", ha="right")
    ax.text(0.76, i, f"{f2(o)} ({f2(lo)}–{f2(hi)})", transform=tr, fontsize=11, color=TXT, va="center")
    ax.text(0.94, i, f"{float(d['I2']):.0f}%", transform=tr, fontsize=11, color=TXT, va="center")
ax.set_xlabel("Odds ratio for death (REML, Hartung–Knapp 95% CI)\n< 1: lower mortality with the first-named option", fontsize=11, color=TXT)
fig.text(0.03, 0.02, "Exploratory comparisons added by PROSPERO amendment. † Updated with reports identified by the November 2026 screening audit.", fontsize=9.5, color=TXT)
figure_dir.mkdir(parents=True, exist_ok=True)
for e,kw in [("png",{"dpi":200}),("pdf",{}),("tiff",{"dpi":600,"pil_kwargs":{"compression":"tiff_lzw"}})]:
    fig.savefig(figure_dir / f"FigureS1_探索性比较汇总森林图_含补检.{e}", **kw)
