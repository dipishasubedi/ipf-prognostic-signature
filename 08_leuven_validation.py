import numpy as np
import pandas as pd
import GEOparse
import matplotlib.pyplot as plt
import GEOparse
from lifelines.utils import concordance_index
from utils import read_expression
from lifelines import CoxPHFitter

clin = pd.read_csv("ipf_clinical.csv")

clin["cohort"] = clin["cohort"].str.capitalize()

clin["years"] = clin["time"] / 365.25

screen = pd.read_csv("freiburg_cox_screen.csv")

coef_map = screen.set_index("gene")["coef"]

genes = screen.sort_values("p").head(100)["gene"].tolist()

gpl = GEOparse.get_GEO(geo="GPL17077", destdir="./data")

gpl.table[["ID", "GENE_SYMBOL"]].dropna().to_csv("gpl17077_annotation.csv", index=False)

expr2 = read_expression("GSE70866-GPL17077_series_matrix.txt.gz")
ann2 = pd.read_csv("gpl17077_annotation.csv").set_index("ID")["GENE_SYMBOL"]
expr2 = expr2[expr2.index.isin(ann2.index)]
expr2["symbol"] = ann2.reindex(expr2.index).values
expr2["_mean"] = expr2.drop(columns="symbol").mean(axis=1)
expr2 = expr2.sort_values("_mean", ascending=False)
gene_expr2 = expr2.drop_duplicates(subset="symbol").set_index("symbol").drop(columns="_mean")
gene_expr2.to_csv("gene_expr_gpl17077.csv")
print(gene_expr2.shape)

found = [g for g in genes if g in gene_expr2.index]
print("signature genes on GPL17077: %d / %d" % (len(found), len(genes)))
w2 = np.sign(coef_map.loc[found].values)

leu = clin[clin["cohort"] == "Leuven"].copy()

s2 = [g for g in leu["gsm"] if g in gene_expr2.columns]

leu = leu.set_index("gsm").loc[s2]

X2 = gene_expr2.loc[found, s2]

Z2 = X2.sub(X2.mean(axis=1), axis=0).div(X2.std(axis=1), axis=0)

leu["score"] = (Z2.T.values * w2).mean(axis=1)

leu = leu.reset_index()

print("Leuven n =", len(leu))
print("signature C: %.3f" % concordance_index(leu["years"], -leu["score"], leu["event"]))
print("GAP C: %.3f" % concordance_index(leu["years"], -leu["gap"], leu["event"]))

leu["z"] = (leu["score"] - leu["score"].mean()) / leu["score"].std()

print("corr(score, gap) = %.3f" % leu[["score", "gap"]].corr().iloc[0, 1])

cph = CoxPHFitter().fit(leu[["years", "event", "z", "gap"]], duration_col="years", event_col="event")

print(cph.summary[["coef", "exp(coef)", "p"]])
print("combined C: %.3f" % concordance_index(leu["years"], -cph.predict_partial_hazard(leu), leu["event"]))

rng = np.random.default_rng(0)
pool2 = np.array([g for g in screen["gene"].values if g in gene_expr2.index])
Xa = gene_expr2.loc[pool2, s2]
sd = Xa.std(axis=1)
pool2 = pool2[(sd > 0).values]
Xa = Xa.loc[pool2]
Za = Xa.sub(Xa.mean(axis=1), axis=0).div(Xa.std(axis=1), axis=0).values
sg = np.sign(coef_map.loc[pool2].values)
yrs = leu["years"].values
ev = leu["event"].values

null_c = []
for i in range(10000):
    idx = rng.choice(len(pool2), 100, replace=False)
    s = (Za[idx].T * sg[idx]).mean(axis=1)
    null_c.append(concordance_index(yrs, -s, ev))
null_c = np.array(null_c)

print("median %.3f  95th %.3f  max %.3f" % (np.median(null_c), np.percentile(null_c, 95), null_c.max()))
print("p = %.5f" % (((null_c >= 0.789).sum() + 1) / (len(null_c) + 1)))
print("frac beating GAP: %.3f" % (null_c >= 0.709).mean())

for N in [10, 20, 50, 100, 200, 500, 1000]:
    gs = screen.sort_values("p").head(N)
    g2 = [g for g in gs["gene"] if g in gene_expr2.index]
    w = np.sign(coef_map.loc[g2].values)
    Xn = gene_expr2.loc[g2, s2]
    Zn = Xn.sub(Xn.mean(axis=1), axis=0).div(Xn.std(axis=1), axis=0)
    sc = (Zn.T.values * w).mean(axis=1)
    print("N=%4d  found %4d  Leuven C %.3f" % (N, len(g2), concordance_index(yrs, -sc, ev)))

cph.check_assumptions(leu[["years", "event", "z", "gap"]], show_plots=False)

fig, ax = plt.subplots(figsize=(7, 4.5))
ax.hist(null_c, bins=50, color="#c8ccd4", edgecolor="white", linewidth=0.4)
ax.axvline(0.709, color="#5b6472", linestyle="--", linewidth=2)
ax.axvline(0.789, color="#b5472a", linewidth=2)
top = ax.get_ylim()[1]
ax.set_ylim(0, top * 1.18)
ax.text(0.709, top * 1.14, "GAP index\n0.709 ", color="#5b6472", fontsize=9, ha="right", va="top")
ax.text(0.789, top * 1.14, " 100-gene signature\n 0.789", color="#b5472a", fontsize=9, ha="left", va="top")
ax.set_xlim(null_c.min() - 0.02, max(null_c.max(), 0.789) + 0.05)
ax.set_xlabel("Concordance index, Leuven validation cohort")
ax.set_ylabel("Random signatures")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="#e8eaee", linewidth=0.8)
ax.set_axisbelow(True)
fig.tight_layout()
fig.savefig("null_distribution_leuven.png", dpi=300)