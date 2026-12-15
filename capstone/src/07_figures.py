#!/usr/bin/env python3
"""Report figures. Palette is Okabe-Ito, validated colourblind-safe (worst adjacent
pair delta-E 11.0 under deuteranopia), and every series is also direct-labelled or
distinguished by marker, so identity never rests on colour alone."""
import os, warnings
import numpy as np, pandas as pd, matplotlib as mpl
warnings.filterwarnings("ignore")
mpl.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve, roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
RES  = os.path.join(HERE, "..", "results"); FIG = os.path.join(HERE, "..", "figures")
RAW  = os.path.join(HERE, "..", "data", "raw")
os.makedirs(FIG, exist_ok=True)

C = {"INH": "#0072B2", "RIF": "#D55E00", "MXF": "#009E73"}
M = {"INH": "o", "RIF": "s", "MXF": "^"}
NAME = {"INH": "isoniazid", "RIF": "rifampicin / rpoB", "MXF": "moxifloxacin / gyrA"}
# Per-GENE palette for figure 1, which faceted by drug would hide the whole point: the two
# isoniazid genes behave in opposite ways. All four are Okabe-Ito steps and every panel is
# additionally distinguished by marker shape, so identity never rests on colour alone.
CG = {"rpoB": "#D55E00", "gyrA": "#009E73", "inhA": "#0072B2", "katG": "#CC79A7"}
MG = {"rpoB": "s",       "gyrA": "^",       "inhA": "D",       "katG": "o"}
mpl.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.5,
                     "axes.axisbelow": True, "figure.dpi": 200})

a  = pd.read_csv(os.path.join(RES, "mutation_level.csv"))
cu = pd.read_csv(os.path.join(RES, "catalogue_uncertainty.csv"))
mc = pd.read_csv(os.path.join(RES, "model_comparison.csv"))

# ---------------------------------------------------------------- Figure 1
# Faceted by GENE, not by drug, because the relationship between distance and resistance
# tracks the drug's relationship to the PROTEIN, not the drug itself. Isoniazid supplies
# both cases and is therefore the control: katG ACTIVATES the prodrug, so loss of function
# anywhere confers resistance and distance should carry little information; inhA is what
# the activated drug then BINDS, so distance should behave there as it does for rifampicin
# and moxifloxacin. Three direct-binding targets first, the activator last.
from scipy import stats as _st
d = a[(a.n_solo >= 2) & a.dist_to_drug.notna()]
PANELS = [("rpoB", "rifampicin / rpoB",   "drug BINDS it"),
          ("gyrA", "moxifloxacin / gyrA", "drug BINDS it (with DNA)"),
          ("inhA", "isoniazid / inhA",    "activated drug BINDS it"),
          ("katG", "isoniazid / katG",    "ACTIVATES the prodrug")]
LABELS = {"rpoB": [("S450L", 6, -14), ("H445D", 6, 6)],
          "gyrA": [("D94G", 7, -4), ("A90V", -4, -16)],
          "inhA": [("I21V", 7, -4), ("S94A", 6, 6)],
          "katG": [("S315T", 9, -11)]}
# x shared on purpose: the comparison between panels is the argument, so the panels must
# be on the same scale. It also makes an honest limitation visible, namely that InhA is a
# small protein (269 aa) with a central ligand, so it has almost no territory beyond 15 A
# and its "far" box is reported at 10 A instead.
# Canvas kept narrow with larger internal text: in the report this figure is scaled to
# the text column width, so a wide canvas means unreadably small labels in print.
fig, axes = plt.subplots(1, 4, figsize=(10.6, 3.5), sharey=True, sharex=True)
for ax_, (gene, title, mech) in zip(axes, PANELS):
    g_   = d[d.GENE == gene]
    ctl_ = g_[g_.is_phylo_marker.astype(bool)]       # lineage markers: shown, never counted
    s_   = g_[~g_.is_phylo_marker.astype(bool)]
    # rho excludes the lineage markers. They are known-susceptible variants that mostly sit
    # far from the drug, so counting them would inflate every correlation in this figure
    # with five hand-picked points.
    rho, pv = _st.spearmanr(s_.dist_to_drug, s_.frac_resistant)
    ax_.scatter(s_.dist_to_drug, 100*s_.frac_resistant, s=16 + 6*np.log1p(s_.n_solo),
                c=CG[gene], marker=MG[gene], alpha=0.8, edgecolor="white", linewidth=0.4)
    cut = 10 if gene == "inhA" else 15      # InhA's residues do not reach 15 A from its ligand
    ax_.axvline(cut, ls=":", lw=1, color="#999")
    far = s_[s_.dist_to_drug > cut]
    near = s_[s_.dist_to_drug < 5]
    txt = (f">{cut} A: {far.frac_resistant.mean():.0%} resistant (n={len(far)})\n"
           f"<5 A:  {near.frac_resistant.mean():.0%} resistant (n={len(near)})"
           if len(far) and len(near) else f">{cut} A: no mutations")
    ax_.text(0.96, 0.60, txt, transform=ax_.transAxes, ha="right", va="top", fontsize=8.5,
             color="#333", bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#ccc", lw=0.6))
    ax_.set_title(f"{title}\n{mech}\nrho = {rho:.2f}, p = {pv:.2g}", fontsize=9.5)
    ax_.set_xlabel("distance to drug / cofactor (A)", fontsize=10)
    for mut, dx, dy in LABELS.get(gene, []):
        r_ = s_[s_.MUTATION == mut]
        if len(r_):
            r_ = r_.iloc[0]
            ax_.annotate(mut, (r_.dist_to_drug, 100*r_.frac_resistant), fontsize=9.5,
                         xytext=(dx, dy), textcoords="offset points",
                         color=CG[gene], weight="bold")
    # the labelled negative controls, drawn hollow so they are visibly not part of the fit
    if len(ctl_):
        ax_.scatter(ctl_.dist_to_drug, 100*ctl_.frac_resistant, s=58, facecolor="none",
                    edgecolor="#444", linewidth=1.2, zorder=5)

# Name one control so the reader knows what the hollow markers are. katG R463L is the
# clearest: a lineage marker 52 A from the heme, 2,513 isolates, 11% resistant against a
# 49% cohort base rate.
_k = d[(d.GENE == "katG") & (d.MUTATION == "R463L")]
if len(_k):
    _k = _k.iloc[0]
    axes[3].annotate("R463L lineage marker\n(hollow = negative control)",
                     (_k.dist_to_drug, 100*_k.frac_resistant), fontsize=8.5, color="#444",
                     xycoords="data", xytext=(0.34, 0.24), textcoords="axes fraction", ha="left",
                     arrowprops=dict(arrowstyle="-", color="#888", lw=0.8))
axes[0].set_ylabel("isolates resistant (%)", fontsize=10.5)
for _a in axes: _a.tick_params(labelsize=9.5)
fig.suptitle("Distance to the drug predicts resistance wherever the drug BINDS the protein, "
             "including the second isoniazid gene, and fails only for the prodrug activator",
             fontsize=11.5, y=1.05)
fig.text(0.5, -0.06, "each point is one mutation with >=2 solo-attributable isolates; marker area scales with support. "
                     "the two isoniazid panels share a drug and differ only in mechanism. "
                     "InhA is a 269-residue protein with a central ligand, so it has almost no residues beyond 15 A and its far-box is cut at 10 A",
         ha="center", fontsize=8.5, color="#666")
plt.tight_layout(); plt.savefig(f"{FIG}/fig1_distance_vs_resistance.png", bbox_inches="tight"); plt.close()

# ---------------------------------------------------------------- Figure 2
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.4))
x = np.arange(3); drugs = ["INH", "RIF", "MXF"]
cu = cu.set_index("drug").loc[drugs].reset_index()
b = ax[0].bar(x, cu.pct_U, color=[C[d] for d in drugs], edgecolor="white", linewidth=0.8)
for xi, v in zip(x, cu.pct_U): ax[0].text(xi, v+0.15, f"{v:.1f}%", ha="center", fontsize=8.5)
ax[0].set_xticks(x); ax[0].set_xticklabels([NAME[d].split(" / ")[0] for d in drugs], fontsize=8)
ax[0].set_ylabel("isolate-drug pairs the catalogue\ncannot call (%)")
ax[0].set_title("How often the catalogue is uncertain", fontsize=9.5)
ax[0].set_ylim(0, max(cu.pct_U)*1.25)

# Coverage is derived, not hardcoded: of the isolate-drug pairs the catalogue calls U,
# the ones carrying a solo-attributable mutation in the gene whose structure we model,
# and the measured resistance rate within exactly that covered set.
_ph = pd.read_csv(os.path.join(RES, "isolate_drug_phenotypes.csv.gz"), low_memory=False)
_so = pd.read_csv(os.path.join(RES, "solo_isolates.csv.gz"), low_memory=False)
# Lineage-marker control rows must be dropped here. They are isolates carrying NO candidate
# resistance mutation, added by script 04 purely to give the markers an honest label. They
# are not "covered by a solo-attributable resistance mutation", and counting them inflates
# coverage from 49.6% to 69.3% and distorts every per-drug rate in this panel.
_so = _so[~_so.is_phylo.astype(bool)]
cov, cov_n = {}, {}
for _d in ["INH", "RIF", "MXF"]:
    _u = _ph[(_ph.DRUG == _d) & (_ph.PREDICTION == "U")]
    _c = _u[_u.UNIQUEID.isin(set(_so.loc[_so.DRUG == _d, "UNIQUEID"]))]
    cov[_d] = 100 * (_c.phenotype == "R").mean()
    cov_n[_d] = len(_c)
b = ax[1].bar(x, [cov[d] for d in drugs], color=[C[d] for d in drugs], edgecolor="white", linewidth=0.8)
for xi, d_ in zip(x, drugs):
    ax[1].text(xi, cov[d_]+1.2, f"{cov[d_]:.1f}%", ha="center", fontsize=8.5)
    ax[1].text(xi, 1.2, f"n={cov_n[d_]}", ha="center", fontsize=7, color="white")
ax[1].set_xticks(x); ax[1].set_xticklabels([NAME[d].split(" / ")[0] for d in drugs], fontsize=8)
ax[1].set_ylabel("of those, actually resistant (%)")
ax[1].set_title("How dangerous that uncertainty is", fontsize=9.5)
ax[1].set_ylim(0, 55)
ax[1].text(0.5, -0.30, "left: uncertainty burden. right: among covered uncertain pairs, the measured resistance rate",
           transform=ax[1].transAxes, ha="center", fontsize=7, color="#666")
plt.tight_layout(); plt.savefig(f"{FIG}/fig2_catalogue_uncertainty.png", bbox_inches="tight"); plt.close()

# ---------------------------------------------------------------- Figure 3
# Colour carries one distinction only: a single feature block (neutral) against a
# combination (accent). Identity is on the x-axis and every bar prints its value, so
# nothing here depends on colour alone. Palette checked for CVD separation and contrast.
GREY, ORANGE, BLUE = "#7D7D7D", "#D55E00", "#0072B2"
g = mc[mc.validation == "grouped_cv"]
h = mc[mc.validation.str.startswith("holdout")]
fig, ax = plt.subplots(1, 2, figsize=(9.4, 3.6))

POOLED = [("sequence only",              "sequence",            GREY),
          ("structure only",             "structure",           GREY),
          ("language model only",        "ESM-2",               GREY),
          ("sequence + structure",       "seq + struct\n(deployed)", ORANGE),
          ("sequence + structure + PLM", "  + ESM-2\n(not deployed)", BLUE)]
vals = [g[g.block == b].rf_auc.iloc[0] for b, _, _ in POOLED]
ax[0].bar(np.arange(len(POOLED)), vals, color=[c for _, _, c in POOLED],
          edgecolor="white", linewidth=0.8)
for i, v in enumerate(vals):
    ax[0].text(i, v + 0.012, f"{v:.3f}", ha="center", fontsize=8)
ax[0].axhline(0.5, ls="--", lw=1, color="#888")
ax[0].set_xticks(np.arange(len(POOLED)))
ax[0].set_xticklabels([l for _, l, _ in POOLED], fontsize=7)
ax[0].set_ylabel("AUC"); ax[0].set_ylim(0.4, 1.0)
ax[0].set_title("Pooled, grouped by mutation", fontsize=9.5)

# The leave-one-drug-out panel keeps only the three blocks that matter for the argument;
# five grouped series per drug would be unreadable at print size.
LODO = [("sequence only", "sequence", GREY),
        ("sequence + structure", "+ structure (deployed)", ORANGE),
        ("sequence + structure + PLM", "+ ESM-2", BLUE)]
w = 0.26
for i, (b_, lbl, c_) in enumerate(LODO):
    v = [h[(h.validation == f"holdout_{d}") & (h.block == b_)].rf_auc.iloc[0] for d in drugs]
    ax[1].bar(np.arange(3) + (i - 1) * w, v, w, label=lbl,
              color=c_, edgecolor="white", linewidth=0.8)
ax[1].axhline(0.5, ls="--", lw=1, color="#888")
ax[1].set_xticks(np.arange(3)); ax[1].set_xticklabels([f"held out:\n{d}" for d in drugs], fontsize=8)
ax[1].set_ylim(0.4, 1.0); ax[1].set_ylabel("AUC")
ax[1].set_title("Trained on two targets, tested on the third", fontsize=9.5)
ax[1].legend(frameon=False, fontsize=7.5, loc="upper left")
plt.tight_layout(); plt.savefig(f"{FIG}/fig3_model_comparison.png", bbox_inches="tight"); plt.close()

# ---------------------------------------------------------------- Figure 4
rt = pd.read_csv(os.path.join(RES, "reclassification_table.csv"))
y  = (rt.measured_frac_resistant > 0.5).astype(int)
fig, ax = plt.subplots(figsize=(4.8, 4.5))
# All three curves, because the claim of the project is the gap between them.
# Orange is the deployed model throughout the deck and report; blue is the ESM-2
# extension, drawn but explicitly not deployed (see report section 7).
CURVES = [("p_sequence_only", 1.6, (0, (1, 1.6)), "#7D7D7D", "sequence only"),
          ("p_resistant",     2.5, "solid",      "#D55E00", "+ structure (deployed)"),
          ("p_with_plm",      1.9, (0, (5, 2)),  "#0072B2", "+ ESM-2 (not deployed)")]
for col, lw_, ls_, cl_, lbl in CURVES:
    if col not in rt.columns:
        continue
    fpr, tpr, _ = roc_curve(y, rt[col])
    ax.plot(fpr, tpr, color=cl_, lw=lw_, ls=ls_,
            label=f"{lbl} (AUC {roc_auc_score(y, rt[col]):.3f})")
ax.plot([0, 1], [0, 1], ls="-", lw=0.9, color="#CCCCCC", label="chance")
ax.scatter([0], [0], s=55, color="#333", zorder=5)
ax.annotate(f"current practice:\ntreat uncertain as susceptible\n(catches 0 of {int(y.sum())})",
            (0, 0), xycoords="data", xytext=(0.37, 0.40), textcoords="axes fraction",
            fontsize=7.5, color="#333", ha="left", va="center",
            arrowprops=dict(arrowstyle="->", color="#888", lw=0.8))
ax.set_xlabel("false positive rate"); ax.set_ylabel("true positive rate")
ax.set_title(f"Held-out catalogue-uncertain mutations\n(n={len(rt)}, {int(y.sum())} resistance-causing)",
             fontsize=9.5)
ax.legend(frameon=False, fontsize=7.5, loc="lower right")
ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
plt.tight_layout(); plt.savefig(f"{FIG}/fig4_uncertain_roc.png", bbox_inches="tight"); plt.close()

print("wrote figures/fig1..fig4")
