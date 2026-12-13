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
NAME = {"INH": "isoniazid / katG", "RIF": "rifampicin / rpoB", "MXF": "moxifloxacin / gyrA"}
mpl.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.5,
                     "axes.axisbelow": True, "figure.dpi": 200})

a  = pd.read_csv(os.path.join(RES, "mutation_level.csv"))
cu = pd.read_csv(os.path.join(RES, "catalogue_uncertainty.csv"))
mc = pd.read_csv(os.path.join(RES, "model_comparison.csv"))

# ---------------------------------------------------------------- Figure 1
# Faceted by target, because the relationship between distance and resistance is NOT the
# same across targets: it tracks the drug's mechanism of action. rpoB and gyrA are bound
# directly by their drugs; katG is the enzyme that activates the isoniazid prodrug, so
# loss of function anywhere causes resistance and distance carries little information.
from scipy import stats as _st
d = a[(a.n_solo >= 2) & a.dist_to_drug.notna()]
MECH = {"RIF": "drug binds the protein directly",
        "MXF": "drug binds the protein-DNA complex",
        "INH": "enzyme ACTIVATES the prodrug"}
fig, axes = plt.subplots(1, 3, figsize=(9.6, 3.6), sharey=True)
for ax_, drug in zip(axes, ["RIF", "MXF", "INH"]):
    s_ = d[d.DRUG == drug]
    rho, pv = _st.spearmanr(s_.dist_to_drug, s_.frac_resistant)
    ax_.scatter(s_.dist_to_drug, 100*s_.frac_resistant, s=16 + 6*np.log1p(s_.n_solo),
                c=C[drug], marker=M[drug], alpha=0.8, edgecolor="white", linewidth=0.4)
    ax_.axvline(15, ls=":", lw=1, color="#999")
    far = s_[s_.dist_to_drug > 15]
    ax_.text(0.97, 0.80, f">15 A:\n{far.frac_resistant.mean():.0%} resistant\n(n={len(far)})",
             transform=ax_.transAxes, ha="right", va="top", fontsize=8, color="#333",
             bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#ccc", lw=0.6))
    ax_.set_title(f"{NAME[drug]}\n{MECH[drug]}\nSpearman rho = {rho:.2f} (p={pv:.3g})",
                  fontsize=8.5)
    ax_.set_xlabel("distance to drug / cofactor (A)", fontsize=8.5)
    for mut, dx, dy in {"RIF": [("S450L", 6, -14), ("H445D", 6, 6)],
                        "MXF": [("D94G", 7, -4), ("A90V", -4, -16)],
                        "INH": [("S315T", 9, -11)]}[drug]:
        r_ = s_[s_.MUTATION == mut]
        if len(r_):
            r_ = r_.iloc[0]
            ax_.annotate(mut, (r_.dist_to_drug, 100*r_.frac_resistant), fontsize=7.5,
                         xytext=(dx, dy), textcoords="offset points", color=C[drug], weight="bold")
axes[2].scatter([52.28], [55.9], s=70, facecolor="none", edgecolor="#444", linewidth=1.3, zorder=5)
axes[2].annotate("R463L\nlineage marker", (52.28, 55.9), fontsize=7, color="#444",
                 xytext=(-30, -42), textcoords="offset points", ha="right",
                 arrowprops=dict(arrowstyle="-", color="#888", lw=0.8))
axes[0].set_ylabel("isolates resistant (%)")
fig.suptitle("Distance to the drug predicts resistance for direct-binding targets, not for a prodrug activator",
             fontsize=10, y=1.04)
fig.text(0.5, -0.06, "each point is one mutation with >=2 solo-attributable isolates; marker area scales with support",
         ha="center", fontsize=7, color="#666")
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
g = mc[mc.validation == "grouped_cv"]
h = mc[mc.validation.str.startswith("holdout")]
fig, ax = plt.subplots(1, 2, figsize=(7.8, 3.5))
blocks = ["sequence only", "structure only", "sequence + structure"]
bc = ["#999999", "#8C8C8C", "#D55E00"]
vals = [g[g.block == b].rf_auc.iloc[0] for b in blocks]
ax[0].bar(np.arange(3), vals, color=bc, edgecolor="white", linewidth=0.8)
for i, v in enumerate(vals): ax[0].text(i, v+0.012, f"{v:.3f}", ha="center", fontsize=8.5)
ax[0].axhline(0.5, ls="--", lw=1, color="#888")
ax[0].set_xticks(np.arange(3)); ax[0].set_xticklabels(["sequence", "structure", "both"], fontsize=8)
ax[0].set_ylabel("AUC"); ax[0].set_ylim(0.4, 1.0)
ax[0].set_title("Pooled, grouped by mutation", fontsize=9.5)

w = 0.26
for i, b_ in enumerate(blocks):
    v = [h[(h.validation == f"holdout_{d}") & (h.block == b_)].rf_auc.iloc[0] for d in drugs]
    ax[1].bar(np.arange(3)+(i-1)*w, v, w, label=b_.replace("sequence + structure","both"),
              color=bc[i], edgecolor="white", linewidth=0.8)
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
# Both curves, because the whole claim of the project is the gap between them.
for col, lw_, ls_, cl_, lbl in [("p_sequence_only", 1.8, (0, (5, 2)), "#0072B2", "sequence only"),
                                ("p_resistant",     2.4, "solid",     "#D55E00", "sequence + structure")]:
    fpr, tpr, _ = roc_curve(y, rt[col])
    ax.plot(fpr, tpr, color=cl_, lw=lw_, ls=ls_,
            label=f"{lbl} (AUC {roc_auc_score(y, rt[col]):.3f})")
ax.plot([0, 1], [0, 1], ls=":", lw=1, color="#888", label="chance")
ax.scatter([0], [0], s=55, color="#333", zorder=5)
ax.annotate(f"current practice:\ntreat uncertain as susceptible\n(catches 0 of {int(y.sum())})",
            (0, 0), xycoords="data", xytext=(0.46, 0.33), textcoords="axes fraction",
            fontsize=7.5, color="#333", ha="left", va="center",
            arrowprops=dict(arrowstyle="->", color="#888", lw=0.8))
ax.set_xlabel("false positive rate"); ax.set_ylabel("true positive rate")
ax.set_title(f"Held-out catalogue-uncertain mutations\n(n={len(rt)}, {int(y.sum())} resistance-causing)",
             fontsize=9.5)
ax.legend(frameon=False, fontsize=8, loc="lower right")
ax.set_xlim(-0.02, 1.02); ax.set_ylim(-0.02, 1.02)
plt.tight_layout(); plt.savefig(f"{FIG}/fig4_uncertain_roc.png", bbox_inches="tight"); plt.close()

print("figures written:")
for f in sorted(os.listdir(FIG)):
    print(f"  {f}  ({os.path.getsize(os.path.join(FIG,f))/1024:.0f} KB)")
