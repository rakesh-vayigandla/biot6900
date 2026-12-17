"""Figures for Portfolio Deliverable 3.

Figure 1 is a schematic of the T2D multimodal application.
Figure 2 replots performance numbers recorded in the Lab 11 report
(module11/Module11_Report.md, sections 4 and 5). No model is refitted here:
every value is transcribed from that run.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

BLUE, ORANGE, GREY, INK, LINE = "#2B6A8F", "#C8691B", "#9AA0A6", "#1A1A1A", "#CCCCCC"
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": "#888",
                     "axes.linewidth": 0.7, "xtick.color": "#444", "ytick.color": "#444"})

# ---------------------------------------------------------------- Figure 1
fig, ax = plt.subplots(figsize=(10, 3.5))
ax.set_xlim(0, 100); ax.set_ylim(0, 40); ax.axis("off")

def block(x, y, w, h, title, body, color, dashed=False, fc="white"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.0",
                 linewidth=1.5, edgecolor=color, facecolor=fc,
                 linestyle=(0, (4, 2.5)) if dashed else "solid"))
    ax.text(x + w/2, y + h - 2.7, title, ha="center", va="top", fontsize=9.5,
            color=color, fontweight="bold")
    ax.text(x + w/2, y + h - 6.4, body, ha="center", va="top", fontsize=7.5,
            color="#777" if dashed else INK, linespacing=1.5)

def arrow(x1, y1, x2, y2, color="#666"):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=11,
                 linewidth=1.15, color=color, shrinkA=0, shrinkB=0))

LW, LX = 27.0, 1.0
block(LX, 27.5, LW, 11.5, "Clinical / EHR",
      "age, HbA1c, BMI, eGFR, prior CVD\n+ NLP concepts from notes  [Lab 9]", BLUE)
block(LX, 14.0, LW, 11.5, "Genomic",
      "CSF1, TNFRSF11A, CTSZ, IL17RB,\nLPL (negative weight)  [Parts I and II]", ORANGE)
block(LX, 0.5, LW, 11.5, "Imaging",
      "not acquired in this cohort\n[Lab 10 supplies methods only]", GREY, dashed=True, fc="#F7F7F7")

MX, MW = 36.0, 24.0
block(MX, 13.0, MW, 14.0, "Early fusion",
      "standardize each block,\nconcatenate, and fit one model\non the joint vector", INK, fc="#FAFAFA")
ax.text(MX + MW/2, 10.6, "late fusion averages per-modality probabilities\n"
        "and cannot represent a cross-modal interaction  [Lab 11]",
        ha="center", va="top", fontsize=7.0, color="#777", style="italic", linespacing=1.5)

RX, RW = 68.5, 30.5
block(RX, 25.5, RW, 11.5, "Continuous risk score",
      "prognostic: HR 1.367 per SD\n(1.174 to 1.592), split into tertiles", BLUE)
block(RX, 3.0, RW, 11.5, "Enrollment decision",
      "predictive: interaction HR 0.574\n(p = 0.00042), randomize the top 40%", ORANGE)

for y in (33.25, 19.75, 6.25):
    arrow(LX + LW + 0.6, y, MX - 0.7, 20.0)
arrow(MX + MW + 0.7, 20.0, RX - 0.8, 29.0)
arrow(RX + RW/2, 25.0, RX + RW/2, 15.3)
ax.text(RX + RW/2, 20.2, "threshold", ha="center", va="center", fontsize=7.2, color="#666",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="none"))
fig.savefig("figures/fig1_integration_schematic.png", dpi=220, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- Figure 2
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 3.25), gridspec_kw={"width_ratios": [1.12, 1]})

names = ["clinical only", "imaging only", "genomics only", "late fusion", "joint fusion", "early fusion"]
vals  = [0.559, 0.599, 0.712, 0.716, 0.815, 0.831]
cols  = [GREY, GREY, GREY, BLUE, BLUE, ORANGE]
ypos = np.arange(len(names))
a1.barh(ypos, vals, height=0.56, color=cols)
a1.axvline(0.712, ls=":", lw=1.1, color="#555")
for y, v in zip(ypos, vals):
    a1.text(v + 0.006, y, f"{v:.3f}", va="center", fontsize=8.2,
            color=INK, fontweight="bold" if v == 0.831 else "normal")
a1.set_yticks(ypos); a1.set_yticklabels(names, fontsize=8.4)
a1.set_xlim(0.5, 0.90); a1.set_ylim(-0.65, 6.15)
a1.text(0.705, 5.9, "best single modality", fontsize=7.2, color="#555", ha="right", va="center")
a1.set_xlabel("test AUC, 185 held-out patients", fontsize=8.6)
a1.set_title("A.  Where you combine decides whether fusion helps", fontsize=9.2, loc="left", color=INK)
a1.grid(axis="x", color=LINE, lw=0.6); a1.set_axisbelow(True)
for s in ("top", "right", "left"): a1.spines[s].set_visible(False)
a1.tick_params(axis="y", length=0)

sub  = ["Her2\n(n=25)", "LumB\n(n=39)", "Basal\n(n=43)", "LumA\n(n=78)"]
auc  = np.array([0.872, 0.891, 0.805, 0.805])
lo   = np.array([0.699, 0.773, 0.662, 0.707])
hi   = np.array([0.993, 0.978, 0.921, 0.899])
x = np.arange(len(sub))
a2.errorbar(x, auc, yerr=[auc - lo, hi - auc], fmt="o", ms=6, color=BLUE,
            ecolor=BLUE, elinewidth=1.4, capsize=4, capthick=1.4)
a2.axhline(0.831, ls=":", lw=1.1, color="#555")
a2.set_xlim(-1.30, 3.45)
a2.text(-1.25, 0.838, "pooled 0.831", fontsize=7.2, color="#555", ha="left", va="bottom")
a2.set_xticks(x); a2.set_xticklabels(sub, fontsize=8.2)
a2.set_ylim(0.60, 1.03); a2.set_ylabel("subgroup AUC", fontsize=8.6)
a2.set_title("B.  Every subgroup interval overlaps every other", fontsize=9.2, loc="left", color=INK)
a2.grid(axis="y", color=LINE, lw=0.6); a2.set_axisbelow(True)
for s in ("top", "right"): a2.spines[s].set_visible(False)

fig.tight_layout(pad=0.6)
fig.savefig("figures/fig3_performance_subgroup.png", dpi=220, bbox_inches="tight")
plt.close(fig)
print("wrote both figures")
