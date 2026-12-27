import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index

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
    sub["z"] = (sub["score"] - sub["score"].mean()) / sub["score"].std()
    return sub.reset_index()

rows = []
for cohort, expr in [("Freiburg", e1), ("Siena", e1), ("Leuven", e2)]:
    d = score(cohort, expr)
    r = {"cohort": cohort, "n": len(d), "events": int(d["event"].sum())}
    r["sig_C"] = concordance_index(d["years"], -d["score"], d["event"])
    r["gap_C"] = concordance_index(d["years"], -d["gap"], d["event"])
    r["corr_sig_gap"] = d[["score", "gap"]].corr().iloc[0, 1]
    c = CoxPHFitter().fit(d[["years", "event", "z", "gap"]], duration_col="years", event_col="event")
    r["sig_HR_adj"] = np.exp(c.params_["z"])
    r["sig_p_adj"] = c.summary.loc["z", "p"]
    r["gap_p_adj"] = c.summary.loc["gap", "p"]
    r["joint_C"] = concordance_index(d["years"], -c.predict_partial_hazard(d), d["event"])
    rows.append(r)

res = pd.DataFrame(rows)
res.to_csv("results_table.csv", index=False)
print(res.to_string(index=False))