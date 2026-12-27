import gzip

path = "GSE70866-GPL14550_series_matrix.txt.gz"

with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            break
        if line.startswith(("!Sample_geo_accession", "!Sample_title", "!Sample_characteristics_ch1")):
            print(line.strip()[:300])
            print()