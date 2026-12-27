import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index

clin = pd.read_csv("ipf_clinical.csv")
clin["cohort"] = clin["cohort"].str.capitalize()
clin["years"] = clin["time"] / 365.25

gene_expr = pd.read_csv("gene_expr_gpl14550.csv", index_col=0)
screen = pd.read_csv("freiburg_cox_screen.csv")

N = 100
sig = screen.sort_values("p").head(N)
genes = sig["gene"].tolist()
weights = np.sign(sig["coef"].values)

def score_cohort(name):
    sub = clin[clin["cohort"] == name].copy()
    samples = [g for g in sub["gsm"] if g in gene_expr.columns]
    sub = sub.set_index("gsm").loc[samples]
    X = gene_expr.loc[genes, samples]
    Z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1), axis=0)
    sub["score"] = (Z.T.values * weights).mean(axis=1)
    return sub.reset_index()

for name in ["Freiburg", "Siena"]:
    d = score_cohort(name)
    cph = CoxPHFitter().fit(d[["years", "event", "score"]], duration_col="years", event_col="event")
    c = concordance_index(d["years"], -d["score"], d["event"])
    print(name, len(d), "HR %.2f" % np.exp(cph.params_["score"]), "p %.3g" % cph.summary.loc["score", "p"], "C %.3f" % c)

d = score_cohort("Siena")
d["z"] = (d["score"] - d["score"].mean()) / d["score"].std()
cph = CoxPHFitter().fit(d[["years", "event", "z"]], duration_col="years", event_col="event")
print(cph.summary[["coef", "exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]])
d2 = d.dropna(subset=["gap"])
cph2 = CoxPHFitter().fit(d2[["years", "event", "z", "gap"]], duration_col="years", event_col="event")
print(cph2.summary[["coef", "exp(coef)", "p"]])
print(concordance_index(d2["years"], -cph2.predict_partial_hazard(d2), d2["event"]))
print("n with gap:", len(d2))
print("GAP alone in Siena:", concordance_index(d2["years"], -d2["gap"], d2["event"]))

rng = np.random.default_rng(0)
coef_map = screen.set_index("gene")["coef"]
all_genes = screen["gene"].values

sie = clin[clin["cohort"] == "Siena"].copy()
samples = [g for g in sie["gsm"] if g in gene_expr.columns]
sie = sie.set_index("gsm").loc[samples]

Xall = gene_expr[samples]
sd = Xall.std(axis=1)
keep = sd[sd > 0].index
Xall = Xall.loc[keep]
Zall = Xall.sub(Xall.mean(axis=1), axis=0).div(Xall.std(axis=1), axis=0)

pool = np.array([g for g in all_genes if g in Zall.index])
Zmat = Zall.loc[pool].values
pos = {g: i for i, g in enumerate(pool)}
signs = np.sign(coef_map.loc[pool].values)

yrs = sie["years"].values if "years" in sie else (sie["time"].values / 365.25)
ev = sie["event"].values

null_c = []
for i in range(1000):
    idx = rng.choice(len(pool), 100, replace=False)
    s = (Zmat[idx].T * signs[idx]).mean(axis=1)
    null_c.append(concordance_index(yrs, -s, ev))

null_c = np.array(null_c)
obs = 0.769
print("median %.3f  90th %.3f  95th %.3f  max %.3f" % (np.median(null_c), np.percentile(null_c, 90), np.percentile(null_c, 95), null_c.max()))
print("p = %.4f" % (((null_c >= obs).sum() + 1) / (len(null_c) + 1)))

null_rand = []
for i in range(1000):
    idx = rng.choice(len(pool), 100, replace=False)
    w = rng.choice([-1.0, 1.0], 100)
    s = (Zmat[idx].T * w).mean(axis=1)
    null_rand.append(concordance_index(yrs, -s, ev))
null_rand = np.array(null_rand)
print("random signs: median %.3f  95th %.3f" % (np.median(null_rand), np.percentile(null_rand, 95)))
print("frac random-sign-fitted beating GAP: %.3f" % (null_c >= 0.6628).mean())

fig, ax = plt.subplots(figsize=(7, 4.5))
ax.hist(null_c, bins=40, color="#c8ccd4", edgecolor="white", linewidth=0.5)
ax.axvline(0.6628, color="#5b6472", linestyle="--", linewidth=2)
ax.axvline(obs, color="#b5472a", linewidth=2)
top = ax.get_ylim()[1]
ax.set_ylim(0, top * 1.18)
ax.text(0.6628, top * 1.14, "GAP index \n0.663 ", color="#5b6472", fontsize=9, ha="right", va="top")
ax.text(obs, top * 1.14, " 100-gene signature\n 0.769", color="#b5472a", fontsize=9, ha="left", va="top")
ax.set_xlim(null_c.min() - 0.02, obs + 0.05)
ax.set_xlabel("Concordance index, Siena validation cohort")
ax.set_ylabel("Random signatures")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#e8eaee", linewidth=0.8)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig("null_distribution.png", dpi=300)