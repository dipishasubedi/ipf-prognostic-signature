import time
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter

gene_expr = pd.read_csv("gene_expr_gpl14550.csv", index_col=0)
clin = pd.read_csv("ipf_clinical.csv")
clin["cohort"] = clin["cohort"].str.capitalize()
fre = clin[clin["cohort"] == "Freiburg"].copy()
fre["years"] = fre["time"] / 365.25
samples = [g for g in fre["gsm"] if g in gene_expr.columns]
fre = fre.set_index("gsm").loc[samples]
X = gene_expr[samples]
print(X.shape, fre.shape)

base = fre[["years", "event", "age", "male"]].reset_index(drop=True)

def screen(genes):
    out = []
    cph = CoxPHFitter()
    for g in genes:
        v = X.loc[g].values
        s = np.std(v)
        if s == 0:
            continue
        d = base.copy()
        d["gene"] = (v - np.mean(v)) / s
        try:
            cph.fit(d, duration_col="years", event_col="event")
            out.append((g, cph.params_["gene"], cph.summary.loc["gene", "p"]))
        except Exception:
            continue
    return out

t0 = time.time()
_ = screen(gene_expr.index[:100])
print("100 genes took", round(time.time() - t0, 1), "s")

def screen(genes, report=2000):
    out = []
    cph = CoxPHFitter()
    for i, g in enumerate(genes):
        if i % report == 0:
            print(i, flush=True)
        v = X.loc[g].values
        s = np.std(v)
        if s == 0:
            continue
        d = base.copy()
        d["gene"] = (v - np.mean(v)) / s
        try:
            cph.fit(d, duration_col="years", event_col="event")
            out.append((g, cph.params_["gene"], cph.summary.loc["gene", "p"]))
        except Exception:
            continue
    return out

def fdr_bh(p):
    p = np.asarray(p)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1)
    return out

t0 = time.time()
res = screen(gene_expr.index)
print("done in", round((time.time() - t0) / 60, 1), "min")

res = pd.DataFrame(res, columns=["gene", "coef", "p"])
res["hr"] = np.exp(res["coef"])
res["fdr"] = fdr_bh(res["p"].values)
res = res.sort_values("p").reset_index(drop=True)
res.to_csv("freiburg_cox_screen.csv", index=False)

print(len(res), (res["fdr"] < 0.05).sum())
print(res.head(20))