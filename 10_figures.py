import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test

os.makedirs("figures", exist_ok=True)

clin = pd.read_csv("ipf_clinical.csv")
clin["cohort"] = clin["cohort"].str.capitalize()
clin["years"] = clin["time"] / 365.25

screen = pd.read_csv("freiburg_cox_screen.csv")
coef_map = screen.set_index("gene")["coef"]
genes = screen.sort_values("p").head(100)["gene"].tolist()

e1 = pd.read_csv("gene_expr_gpl14550.csv", index_col=0)
e2 = pd.read_csv("gene_expr_gpl17077.csv", index_col=0)

def score(cohort, expr):
    sub = clin[clin["cohort"] == cohort].copy()
    s = [g for g in sub["gsm"] if g in expr.columns]
    sub = sub.set_index("gsm").loc[s]
    g = [x for x in genes if x in expr.index]
    X = expr.loc[g, s]
    Z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
    sub["score"] = (Z.T.values * np.sign(coef_map.loc[g].values)).mean(axis=1)
    return sub.reset_index()

def km_tertile(d, title, path):
    d = d.copy()
    d["group"] = pd.qcut(d["score"], 3, labels=["Low", "Middle", "High"])
    shades = {"Low": "#a8c4dd", "Middle": "#5b8db8", "High": "#1f4e79"}
    fig, ax = plt.subplots(figsize=(5.5, 4.2))
    kmf = KaplanMeierFitter()
    for g in ["Low", "Middle", "High"]:
        s = d[d["group"] == g]
        kmf.fit(s["years"], s["event"], label="%s risk (n=%d)" % (g, len(s)))
        kmf.plot_survival_function(ax=ax, ci_show=False, color=shades[g], linewidth=2)
    p = multivariate_logrank_test(d["years"], d["group"], d["event"]).p_value
    ax.set_title("%s  (log-rank p = %.2g)" % (title, p), fontsize=11)
    ax.set_xlabel("Years from bronchoalveolar lavage")
    ax.set_ylabel("Overall survival")
    ax.set_ylim(0, 1.02)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="#e8eaee", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    print(path, "log-rank p =", p)

km_tertile(score("Siena", e1), "Siena validation cohort", "figures/km_signature_siena.png")
km_tertile(score("Leuven", e2), "Leuven validation cohort", "figures/km_signature_leuven.png")

labels = ["Random genes,\nrandom signs", "Random genes,\nFreiburg signs", "GAP index", "100-gene signature,\nFreiburg signs"]
vals = [0.497, 0.618, 0.663, 0.769]
cols = ["#c8ccd4", "#8a8f98", "#5b6472", "#b5472a"]

fig, ax = plt.subplots(figsize=(7, 3.4))
y = np.arange(len(vals))
ax.hlines(y, 0.5, vals, color=cols, linewidth=3)
ax.scatter(vals, y, color=cols, s=90, zorder=3)
for i, v in enumerate(vals):
    ax.text(v + 0.006, i, "%.3f" % v, va="center", fontsize=9, color="#3d434d")
ax.axvline(0.5, color="#aeb4bd", linewidth=1)
ax.text(0.5, -0.85, "chance", ha="center", fontsize=8, color="#8a8f98")
ax.set_ylim(-1.1, len(vals) - 0.4)
ax.set_yticks(y)
ax.set_yticklabels(labels, fontsize=9)
ax.set_xlim(0.47, 0.82)
ax.set_xlabel("Concordance index, Siena validation cohort")
ax.spines[["top", "right", "left"]].set_visible(False)
ax.tick_params(axis="y", length=0)
fig.tight_layout()
fig.savefig("figures/ladder.png", dpi=300)

ns = [10, 20, 50, 100, 200, 500, 1000]
cs = [0.765, 0.780, 0.793, 0.789, 0.784, 0.792, 0.779]

fig, ax = plt.subplots(figsize=(6, 4))
ax.plot(ns, cs, "o-", color="#b5472a", linewidth=2, markersize=7, zorder=3)
ax.axhline(0.709, color="#5b6472", linestyle="--", linewidth=1.5)
ax.axhline(0.634, color="#aeb4bd", linestyle=":", linewidth=1.5)
ax.text(10, 0.714, "GAP", fontsize=9, color="#5b6472", va="bottom")
ax.text(10, 0.639, "random signature median", fontsize=9, color="#8a8f98", va="bottom")
ax.set_xscale("log")
ax.set_xticks(ns)
ax.set_xticklabels([str(n) for n in ns])
ax.set_xlim(8, 1300)
ax.set_ylim(0.55, 0.85)
ax.set_xlabel("Genes in signature")
ax.set_ylabel("Concordance index, Leuven")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#e8eaee", linewidth=0.8)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig("figures/signature_size.png", dpi=300)