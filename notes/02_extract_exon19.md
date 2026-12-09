# Step 2: get the exon 19 read counts

**What it does.** Reads the three human tables from the Kaessmann splicing app (PSI, and two
read-count tables), checks which count table is which, and saves one row per sample for
exon 19 (segment hum.12181.s13): organ, stage, inclusion reads, exclusion reads, and the
app's PSI. It first checks, in the authors' own annotation file, that the segment is at
hg19 chr11:113,677,211-113,677,306 (minus strand), the coordinates confirmed in step 1.

**Why the label check.** In the authors' code that writes these downloads
(github.com/iaaaka/evo-devo, `shiny/prepare.data.R`), inclusion counts go into the file
named "e" and exclusion counts into the file named "i". The script tests this on about
37,000 segments: the app's PSI rises with e/(i+e) (Spearman 0.999) and falls with i/(i+e)
(-0.999). So the labels are swapped, and the script uses "e" as inclusion.

**How the app's PSI is computed.** For exon 19, the app's PSI equals
inclusion / (inclusion + 1.95 x exclusion) in every sample. The 1.95 is a length correction:
inclusion reads can land on two junctions plus the exon body, exclusion reads only on one
junction. This is a property of the SAJR software the authors used.

**What could go wrong.** The server cut all three count/PSI downloads short (the gzip files
are incomplete). The script reads each file up to its last complete line and stops if the
exon 19 row is missing. Exon 19 was present in all three, and the label check used the
~37,000 segments that all three files share. md5 of the files used:
psi 0144af4c2897c2edd3e417ca0ed127b0, i 104b8126d172223feafcb1db5cc5cac6,
e 4ba2d6325e1393e9e5e2767dfebc3edd, sajr 347b539207788841ca8bedd92aed30c9 (complete).
