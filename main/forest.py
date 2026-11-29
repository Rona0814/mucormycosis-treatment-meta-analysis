# Figures 2 and 3, updated 2026-11-29 (T43 + screening-audit studies); REML + Hartung-Knapp from main.R output
import csv, math, subprocess, json
import os
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager
plt.rcParams["font.family"] = "Inter" if any(font.name == "Inter" for font in font_manager.fontManager.ttflist) else "sans-serif"
SCRIPT_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = Path(os.environ.get("MUCOR_MAIN_OUTPUT") or SCRIPT_DIR / "output")
FIGURE_DIR = OUTPUT_DIR / "fig"
FIGURE_DIR.mkdir(parents=True, exist_ok=True)

def rd(filename):
    with (OUTPUT_DIR / "out_final" / filename).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))
SUM, SEN, PS = rd("treatment_summary.csv"), rd("sensitivity.csv"), rd("treatment_per_study.csv")
def S(cons, lay): return [r for r in SUM if r["Construct"]==cons and r["Layer"]==lay][0]
def SE_(lab): return [r for r in SEN if r["Analysis"]==lab][0]
f2 = lambda x: f"{float(x):.2f}"
NAVY, GREY, TXT, REF = "#1F4E89", "#6B7280", "#182737", "#6B7280"
# ---------- Figure 2
rows = [("h","Surgery")] + [("m",lab,S("surgery",l)) for lab,l in [("All studies","all (adjusted if available)"),("Adjusted estimates","adjusted estimates only"),("Severity-adjusted","severity-adjusted only"),("Adjusted, not severity-adjusted","adjusted, not severity-adjusted"),("Crude estimates","crude only"),("Pulmonary","site: pulmonary"),("Rhino-orbito-cerebral","site: ROCM"),("Mixed sites","site: other/mixed"),("Without possible overlap","all, without uncertain-overlap studies")]] + \
 [("s","• OR estimates only",SE_("Surgery, all, OR only (HR replaced by crude 2x2 OR where available)")),("s","• Severity-adjusted, aOR only",SE_("Surgery, severity-adjusted, aOR only")),("s","• Plus zero-cell studies (+0.5)",SE_("Surgery, all + zero-cell studies (0.5 continuity correction)"))] + \
 [("h","Combination antifungal therapy"),("m","All studies",S("combination_af","all (adjusted if available)")),("m","Severity-adjusted",S("combination_af","severity-adjusted only")),("s","• Without S0867",SE_("Combination, all, without S0867"))] + \
 [("h","Antifungal delay"),("m","Per day of delay",S("af_timing","per-day estimates")),("m","Categorical delay",S("af_timing","categorical delay (adjusted if available)"))]
n = len(rows); fig = plt.figure(figsize=(10, 0.4*n+1.3)); ax = fig.add_axes([0.40, 0.09, 0.22, 0.86])
ax.set_xscale("log"); ax.set_xlim(0.05, 14); ax.set_ylim(n+0.3, -0.9); ax.axvline(1, color=REF, ls="--", lw=1)
ax.set_yticks([]); [s.set_visible(False) for k,s in ax.spines.items() if k!="bottom"]
ax.set_xticks([0.1,0.25,0.5,1,2,5]); ax.set_xticklabels(["0.1","0.25","0.5","1","2","5"], fontsize=10); ax.minorticks_off()
tr = ax.get_yaxis_transform()
for X,t in [(1.12,"k"),(1.20,"OR (95% CI)"),(1.95,"I²")]: ax.text(X, -0.6, t, transform=tr, fontsize=11, weight="bold", color=TXT, ha="right" if t=="k" else "left")
for i, r in enumerate(rows):
    if r[0]=="h": ax.text(-1.05, i, r[1], transform=tr, fontsize=11.5, weight="bold", color=TXT, va="center"); continue
    _, lab, d = r; c = NAVY if r[0]=="m" else GREY
    o, lo, hi = float(d["OR"]), float(d["HK_lo"]), float(d["HK_hi"])
    ax.plot([max(lo,0.05), min(hi,14)], [i,i], color=c, lw=2); ax.plot(o, i, marker="D" if r[0]=="m" else "o", ms=8, color=c)
    ax.text(-0.95, i, lab, transform=tr, fontsize=11, color=TXT, va="center")
    ax.text(1.12, i, d["k"], transform=tr, fontsize=11, color=TXT, va="center", ha="right")
    ax.text(1.20, i, f"{f2(o)} ({f2(lo)}–{f2(hi)})", transform=tr, fontsize=11, color=TXT, va="center")
    ax.text(1.95, i, f"{float(d['I2']):.0f}%", transform=tr, fontsize=11, color=TXT, va="center")
ax.set_xlabel("Odds ratio for death (REML, Hartung–Knapp 95% CI)   ← favours intervention", fontsize=11, color=TXT)
for e,kw in [("png",{"dpi":200}),("pdf",{}),("tiff",{"dpi":600,"pil_kwargs":{"compression":"tiff_lzw"}})]: fig.savefig(FIGURE_DIR / f"Figure2_各分析层汇总森林图_含补检.{e}", **kw)
plt.close(fig)
# ---------- Figure 3
with (SCRIPT_DIR / "data" / "table1_updated.csv").open(encoding="utf-8-sig", newline="") as stream:
    t1 = {row["Rec_ID"]: row for row in csv.DictReader(stream)}
def label(rid):
    a = t1[rid]["First_author"].split(); a = [w for w in a if not (w.isupper() and len(w)<=3) and not (len(w)<=4 and w.replace("-","").isupper())]
    return f"{' '.join(a)} {t1[rid]['Year']}"
allr = [r for r in PS if r["Construct"]=="surgery" and r["Layer"]=="all (adjusted if available)"]
groups = [("Severity-adjusted", [r for r in allr if r["kind"]=="adj" and r["sev"]=="Y"]),
          ("Adjusted, not severity-adjusted", [r for r in allr if r["kind"]=="adj" and r["sev"]!="Y"]),
          ("Crude", [r for r in allr if r["kind"]!="adj"])]
# subtotal via R
def pool(rs):
    js = json.dumps([[float(r["yi"]), float(r["se"])] for r in rs])
    code = f'suppressMessages(library(metafor)); m<-matrix(jsonlite::fromJSON(\'{js}\'),ncol=2); f<-rma(m[,1],sei=m[,2],method="REML",test="knha"); k<-nrow(m); I2<-max(0,(f$QE-(k-1))/f$QE)*100; cat(exp(f$b[1]),exp(f$ci.lb),exp(f$ci.ub),I2)'
    return [float(x) for x in subprocess.run(["Rscript","-e",code],capture_output=True,text=True).stdout.split()]
items = []
for g, rs in groups:
    items.append(("h", g)); rs = sorted(rs, key=lambda r: float(r["ES"]))
    for r in rs: items.append(("s", label(r["Rec_ID"]) + ("  (HR)" if r["etype"]=="HR" else ""), float(r["ES"]), float(r["lo"]), float(r["hi"]), r["Rec_ID"].startswith("CAN-")))
    p = pool(rs); items.append(("t", f"Subtotal (k={len(rs)}), I²={p[3]:.0f}%", *p[:3]))
ov = S("surgery","all (adjusted if available)"); items.append(("t", f"Overall (k={ov['k']}), I²={float(ov['I2']):.0f}%", float(ov["OR"]), float(ov["HK_lo"]), float(ov["HK_hi"])))
n = len(items); fig = plt.figure(figsize=(9.5, 0.235*n+1.3)); ax = fig.add_axes([0.36, 0.06, 0.42, 0.925])
ax.set_xscale("log"); ax.set_xlim(0.005, 40); ax.set_ylim(n-0.3, -0.7); ax.axvline(1, color=REF, ls="--", lw=1)
ax.set_yticks([]); [s.set_visible(False) for k,s in ax.spines.items() if k!="bottom"]
ax.set_xticks([0.01,0.1,1,10]); ax.set_xticklabels(["0.01","0.1","1","10"], fontsize=12)
tr = ax.get_yaxis_transform()
for i, it in enumerate(items):
    if it[0]=="h": ax.text(-0.73, i, it[1], transform=tr, fontsize=11.5, weight="bold", color=TXT, va="center"); continue
    if it[0]=="s":
        _, lab, es, lo, hi, new = it
        ax.plot([max(lo,0.005), min(hi,40)], [i,i], color=TXT, lw=1); ax.plot(es, i, "s", ms=5, color=TXT)
        ax.text(-0.70, i, lab + ("  †" if new else ""), transform=tr, fontsize=10.5, color=TXT, va="center")
        ax.text(1.08, i, f"{f2(es)} ({f2(lo)}–{f2(hi)})", transform=tr, fontsize=10.5, color=TXT, va="center")
    else:
        _, lab, o, lo, hi = it
        ax.fill([lo,o,hi,o],[i,i-0.38,i,i+0.38], color=NAVY)
        ax.text(-0.70, i, lab, transform=tr, fontsize=10.5, weight="bold", color=NAVY, va="center")
        ax.text(1.08, i, f"{f2(o)} ({f2(lo)}–{f2(hi)})", transform=tr, fontsize=10.5, weight="bold", color=NAVY, va="center")
ax.set_xlabel("OR (or HR) for death, surgery vs no surgery   ← favours surgery\n† study added by the 2026-11 screening audit", fontsize=10.5, color=TXT)
for e,kw in [("png",{"dpi":200}),("pdf",{}),("tiff",{"dpi":600,"pil_kwargs":{"compression":"tiff_lzw"}})]: fig.savefig(FIGURE_DIR / f"Figure3_手术逐研究森林图_按校正分组_含补检.{e}", **kw)
print("ok", [ (g, len(rs)) for g, rs in groups])
