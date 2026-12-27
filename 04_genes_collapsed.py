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
ann = pd.read_csv("gpl14550_annotation.csv")
ann = ann.set_index("ID")["GENE_SYMBOL"]
expr = expr[expr.index.isin(ann.index)]
expr["symbol"] = ann.reindex(expr.index).values

print(expr["symbol"].notna().sum(), expr["symbol"].nunique())

expr["_mean"] = expr.drop(columns="symbol").mean(axis=1)
expr = expr.sort_values("_mean", ascending=False)
gene_expr = expr.drop_duplicates(subset="symbol").set_index("symbol").drop(columns="_mean")

print(gene_expr.shape)
print(gene_expr.iloc[:3, :4])
gene_expr.to_csv("gene_expr_gpl14550.csv")