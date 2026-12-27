import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import multivariate_logrank_test

ipf = pd.read_csv("ipf_clinical.csv")
ipf["cohort"] = ipf["cohort"].str.capitalize()

def stage(g):
    if g <= 3: return "I"
    if g <= 5: return "II"
    return "III"

ipf["gap_stage"] = ipf["gap"].apply(stage)
ipf["years"] = ipf["time"] / 365.25

print(ipf.groupby("gap_stage").agg(n=("gsm","size"), deaths=("event","sum")))

kmf = KaplanMeierFitter()
ax = None
for s in ["I", "II", "III"]:
    m = ipf["gap_stage"] == s
    kmf.fit(ipf.loc[m, "years"], ipf.loc[m, "event"], label=f"GAP {s} (n={m.sum()})")
    ax = kmf.plot_survival_function(ax=ax, ci_show=False)
plt.xlabel("Years")
plt.ylabel("Survival probability")
plt.title("IPF survival by GAP stage, GSE70866")
plt.savefig("km_gap.png", dpi=150, bbox_inches="tight")

lr = multivariate_logrank_test(ipf["years"], ipf["gap_stage"], ipf["event"])
print("log-rank p =", lr.p_value)

cph = CoxPHFitter()
cph.fit(ipf[["years", "event", "gap"]], duration_col="years", event_col="event")
cph.print_summary()
print("C-index:", cph.concordance_index_)