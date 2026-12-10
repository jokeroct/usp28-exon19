"""Step 3: does the neighbouring exon "19a" distort exon 19 PSI?

Valero et al. 2001 describe two USP28 exons here: 19a (62 aa = 186 bp) and 19b.
This script lists, from the authors' annotation (hg19), the segments and introns
between exon 18 and exon 20, so we can see which junctions count as inclusion or
exclusion of our exon (hum.12181.s13, 96 bp), and saves read counts for 19a.
Run from the repo root: python scripts/03_check_exon19a.py > results/03_exon19a_check.txt
"""
import gzip, io, zlib
import pandas as pd

RAW = "data/raw/human."
LO, HI = 113675590, 113679159  # hg19: exon 20 start to exon 18 end (minus strand)

print("Segments and introns between exon 20 and exon 18 (hg19, minus strand):")
for line in gzip.open(RAW + "sajr.gz", "rt"):
    f = line.split("\t")
    if len(f) > 8 and "gene_id=hum.12181;" in f[8] and LO <= int(f[3]) and int(f[4]) <= HI:
        print(f"  {f[3]}-{f[4]}  {int(f[4]) - int(f[3]) + 1:>5} bp  {f[8].strip()}")

s15 = (113678673, 113678744)  # 72 bp
s16 = (113678745, 113678858)  # 114 bp
print(f"\nExon 19a (Ensembl hg38 113807951-113808136, 186 bp) in hg19 = {s15[0]}-{s16[1]} "
      f"({s16[1] - s15[0] + 1} bp) = segments s15 + s16")
assert s16[1] - s15[0] + 1 == 186

def read_partial(path):
    data = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(open(path, "rb").read()).decode()
    return pd.read_csv(io.StringIO("\n".join(data.split("\n")[:-1])), index_col=0)

psi = read_partial(RAW + "psi.gz")
# s15 (the 72-bp part only in the long form of 19a) is not in the PSI download; s16 is in both forms
segs = ["hum.12181.s13", "hum.12181.s16"]
assert all(s in psi.index for s in segs)
tissue = psi.columns.str.split(".").str[1]
print("\nMedian app PSI per organ (all ages pooled; descriptive only):")
print(psi.loc[segs].T.groupby(tissue).median().round(2).to_string())
