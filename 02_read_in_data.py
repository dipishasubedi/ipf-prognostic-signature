import gzip
import pandas as pd

def read_expression(path):
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for i, line in enumerate(f):
            if line.startswith("!series_matrix_table_begin"):
                skip = i + 1
                break
    df = pd.read_csv(path, sep="\t", skiprows=skip, index_col=0, compression="gzip", comment="!")
    df.columns = [c.strip().strip('"') for c in df.columns]
    df.index = [str(i).strip().strip('"') for i in df.index]
    return df

expr = read_expression("GSE70866-GPL14550_series_matrix.txt.gz")
clin = pd.read_csv("ipf_clinical.csv")

print(expr.shape)
print(expr.iloc[:5, :4])
print(expr.isna().sum().sum())

c = clin[clin["platform"] == "GPL14550"]
shared = [g for g in c["gsm"] if g in expr.columns]
print(len(c), len(shared))


