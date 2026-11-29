# Figure 1 PRISMA 2020 flow, updated 2026-11-29 with screening-audit arm (other methods)
import os
from pathlib import Path

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib import font_manager as fm
plt.rcParams["font.family"] = "Inter" if any(font.name == "Inter" for font in fm.fontManager.ttflist) else "sans-serif"
SCRIPT_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = Path(os.environ.get("MUCOR_MAIN_OUTPUT") or SCRIPT_DIR / "output")
FIGURE_DIR = OUTPUT_DIR / "fig"
FIGURE_DIR.mkdir(parents=True, exist_ok=True)
MM = 1/25.4
W, H = 178, 246
fig = plt.figure(figsize=(W*MM, H*MM)); ax = fig.add_axes([0,0,1,1]); ax.set_xlim(0,W); ax.set_ylim(H,0); ax.axis("off")
FILL, FINAL, EDGE, TXT, ARR = "#EDF4F7", "#E2EEF4", "#486679", "#182737", "#546573"
TS, DS = 11, 9.5; LH = 4.6  # title / detail font sizes (pt), detail line height (mm)
LX, LW = 3, 80; RX, RW = 95, 80
def box(x, y, w, title, n, lines=(), fill="white", h=None):
    hh = h or (11 if not lines else 11 + LH*len(lines) + 1.5)
    ax.add_patch(FancyBboxPatch((x, y), w, hh, boxstyle="round,pad=0,rounding_size=1.2", fc=fill, ec=EDGE, lw=0.8))
    ty = y + (hh/2 if not lines else 6.2)
    ax.text(x+3.8, ty, title, fontsize=TS, weight="bold", color=TXT, va="center")
    if n is not None: ax.text(x+w-3.8, ty, f"n = {n}", fontsize=TS, weight="bold", color=TXT, va="center", ha="right")
    for i, (lab, v) in enumerate(lines):
        yy = y + 12.3 + LH*i; ind = 4.3 if lab.startswith("  ") else 0
        ax.text(x+3.8+ind, yy, lab.strip(), fontsize=DS, color=TXT, va="center")
        if v != "": ax.text(x+w-3.8, yy, v, fontsize=DS, color=TXT, va="center", ha="right")
    return (x, y, w, hh)
def arrow(x1, y1, x2, y2):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>,head_length=0.5,head_width=0.22", color=ARR, lw=0.8, shrinkA=0, shrinkB=0))
def line(xs, ys): ax.plot(xs, ys, color=ARR, lw=0.8, solid_capstyle="butt")
cx = lambda b: b[0]+b[2]/2; bot = lambda b: b[1]+b[3]; mid = lambda b: b[1]+b[3]/2
g = 4.0
b1 = box(LX, 3, LW, "Records identified", "5,956", [("Initial PubMed search","182"),("Supplementary PubMed search","1,739"),("Four-database search batch","4,035"),("PubMed, Embase, Web of Science, CENTRAL","")], FILL)
r1 = box(RX, 3, RW, "Removed before screening", None, [("Cross-batch duplicates","875"),("Other exclusions","1,242"),("  Conference abstracts","907"),("  Reviews, letters and preprints","335")], h=b1[3])
b2 = box(LX, bot(b1)+g, LW, "Records screened", "3,839", [("PubMed-only search batches","1,921"),("Four-database search batch","1,918")], FILL)
r2 = box(RX, b2[1], RW, "Records excluded", "3,385", [("Title and abstract screening","1,634"),("Keyword prescreening","1,751")], h=b2[3])
b3 = box(LX, bot(b2)+g, LW, "Full texts sought", "454", fill=FILL)
r3 = box(RX, b3[1], RW, "Reports not retrieved", "17")
b4 = box(LX, bot(b3)+g, LW, "Full texts assessed", "437", fill=FILL)
reasons = [("Mixed mould data, no separate results","68"),("Case report or fewer than 10 patients","37"),("No extractable factor–mortality data","33"),("Review or systematic review","11"),("Literature-pooled case series","8"),("No mortality outcome","5"),("Animal or in vitro study","4"),("Incidence only","3"),("Duplicate report of an included study","2"),("Preprint","1")]
r4 = box(RX, b4[1], RW, "Full texts excluded", "172", reasons)
b5 = box(LX, bot(b4)+g+14, LW, "Eligible full-text reports", "265", [("Cohort overlaps removed","−4"),("Retained from database search","261")], FILL)
# screening-audit arm (other methods), right column; exclusion reasons given in the legend and Table S1
a1 = box(RX, bot(r4)+g, RW, "Screening audit records", "38", [("Removed before full-text review","22"),("Full texts not retrieved","1"),("Full texts excluded","6")], FILL)
a3 = box(RX, bot(a1)+g, RW, "Audit reports included", "9", fill=FILL)
b6 = box(LX, a3[1], LW, "Systematic review", "270", [("Database search","261"),("Screening audit","9")], FINAL)
yb = bot(b6)+g+2
b7 = box(LX, yb, LW, "Main treatment synthesis", "49", [("Surgery (43 in the overall pool)","45"),("Combination antifungal therapy","10"),("Timing of antifungal therapy","8")], FINAL)
r7 = box(RX, yb, RW, "Sensitivity analysis only", "4", [("Studies with zero cells","")], h=b7[3])
# arrows
for b, r in [(b1,r1),(b2,r2),(b3,r3),(b4,r4)]: arrow(b[0]+b[2], mid(b), r[0], mid(b))
for a, b in [(b1,b2),(b2,b3),(b3,b4)]: arrow(cx(a), bot(a), cx(b), b[1])
arrow(cx(b4), bot(b4), cx(b5), b5[1])
arrow(cx(b5), bot(b5), cx(b6), b6[1])
arrow(cx(a1), bot(a1), cx(a3), a3[1])
arrow(RX, mid(a3), LX+LW, mid(a3))
yy = bot(b6)+ (g+2)/2
line([cx(b6)]*2, [bot(b6), yy]); line([cx(b6), cx(r7)], [yy, yy])
arrow(cx(b6), yy, cx(b7), b7[1]); arrow(cx(r7), yy, cx(r7), r7[1])
Hn = bot(b7)+3; ax.set_ylim(Hn, 0); fig.set_size_inches(W*MM, Hn*MM)
print("height mm", round(Hn,1))
for ext, kw in [("pdf",{}),("png",{"dpi":150}),("tiff",{"dpi":600,"pil_kwargs":{"compression":"tiff_lzw"}})]:
    fig.savefig(FIGURE_DIR / f"Figure1_PRISMA_含补检_双栏大字版.{ext}", **kw)
