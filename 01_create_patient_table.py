import gzip
import pandas as pd

def read_clinical(path):
    accs, rows = None, []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            if parts[0] == "!Sample_geo_accession":
                accs = parts[1:]
            elif parts[0] == "!Sample_characteristics_ch1":
                rows.append(parts[1:])
    recs = [{} for _ in accs]
    for row in rows:
        for i, cell in enumerate(row):
            if cell and ":" in cell:
                k, v = cell.split(":", 1)
                recs[i][k.strip()] = v.strip()
    df = pd.DataFrame(recs)
    df.insert(0, "gsm", accs)
    return df

a = read_clinical("GSE70866-GPL14550_series_matrix.txt.gz")
b = read_clinical("GSE70866-GPL17077_series_matrix.txt.gz")
a["platform"] = "GPL14550"
b["platform"] = "GPL17077"

clin = pd.concat([a, b], ignore_index=True)
clin = clin.rename(columns={
    "sex (0=female, 1=male)": "male",
    "time to death (days)": "time",
    "survival status, 0 = censored, 1 = death": "event",
})
for c in ["age", "male", "time", "event", "gap"]:
    clin[c] = pd.to_numeric(clin[c], errors="coerce")

print(clin.shape)
print(clin.groupby(["cohort", "diagnosis"]).size())
print(clin["event"].value_counts(dropna=False))
print(clin["gap"].describe())
ipf = clin[clin["diagnosis"].str.contains("IPF", case=False, na=False) & clin["time"].notna()].copy()
print(ipf.shape)
ipf.to_csv("ipf_clinical.csv", index=False)