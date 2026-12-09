"""Step 2: pull exon 19 (segment hum.12181.s13) read counts from the Kaessmann data.

Inputs (data/raw/, from apps.kaessmannlab.org/alternative-splicing, "Download data", species human):
  human.psi.gz, human.i.gz, human.e.gz, human.sajr.gz
The server sometimes cuts downloads short; files are read up to the last complete line,
and the script stops if the exon row is missing.

Outputs:
  results/02_label_check.txt   which count file really holds inclusion reads
  results/02_exon19_counts.csv one row per sample: tissue, stage, inclusion, exclusion, app PSI
Run from the repo root: python scripts/02_extract_exon19.py
"""
import gzip, io, zlib
import pandas as pd

RAW, SEG = "data/raw/human.", "hum.12181.s13"

def read_partial(path):
    data = zlib.decompressobj(16 + zlib.MAX_WBITS).decompress(open(path, "rb").read()).decode()
    lines = data.split("\n")[:-1]  # last line may be cut
    return pd.read_csv(io.StringIO("\n".join(lines)), index_col=0)

# 1. Confirm the segment's coordinates in the authors' own annotation (hg19).
with gzip.open(RAW + "sajr.gz", "rt") as f:
    ann = next(l for l in f if f"segment_id={SEG};" in l).split("\t")
assert (ann[0], ann[3], ann[4], ann[6]) == ("11", "113677211", "113677306", "-"), ann

psi, f_i, f_e = (read_partial(RAW + k + ".gz") for k in ("psi", "i", "e"))
assert (psi.columns == f_i.columns).all() and (psi.columns == f_e.columns).all()

# 2. Label check: inclusion reads should rise with PSI and exclusion reads should fall.
ids = psi.index.intersection(f_i.index).intersection(f_e.index)
p, i, e = (pd.Series(x.loc[ids].values.ravel()) for x in (psi, f_i, f_e))
ok = p.notna() & (i + e > 0)
r_i = p[ok].corr(i[ok] / (i[ok] + e[ok]), method="spearman")
r_e = p[ok].corr(e[ok] / (i[ok] + e[ok]), method="spearman")
with open("results/02_label_check.txt", "w") as out:
    out.write(f"segments compared: {len(ids)}; sample-segment pairs with PSI: {int(ok.sum())}\n")
    out.write(f"Spearman(PSI, i/(i+e)) = {r_i:.3f}\nSpearman(PSI, e/(i+e)) = {r_e:.3f}\n")
    out.write("Conclusion: the file labelled 'e' holds inclusion reads and 'i' holds exclusion reads\n"
              if r_e > 0.9 and r_i < -0.9 else "Conclusion: labels as named, or unclear; check by hand\n")
print(open("results/02_label_check.txt").read())
assert r_e > 0.9 and r_i < -0.9, "label check failed; inspect by hand"
incl, excl = f_e, f_i

# 3. Exon 19 table.
assert SEG in ids, "exon row missing (download cut too early?)"
parts = psi.columns.str.split(".")
tab = pd.DataFrame({
    "sample": psi.columns,
    "tissue": [x[1] for x in parts],
    "stage": [x[2] for x in parts],
    "inclusion_reads": incl.loc[SEG].astype(int).values,
    "exclusion_reads": excl.loc[SEG].astype(int).values,
    "psi_app": psi.loc[SEG].values,
})
tab.to_csv("results/02_exon19_counts.csv", index=False)
print(tab.groupby("tissue").size().to_string())
