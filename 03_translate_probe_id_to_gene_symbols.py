import GEOparse

gpl = GEOparse.get_GEO(geo="GPL14550", destdir="./data")
ann = gpl.table[["ID", "GENE_SYMBOL"]].dropna()
ann = ann[ann["GENE_SYMBOL"].astype(str).str.strip() != ""]
print(ann.shape)
print(ann.head())
ann.to_csv("gpl14550_annotation.csv", index=False)