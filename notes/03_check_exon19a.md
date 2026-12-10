# Step 3: the neighbouring exon "19a"

**Why.** Valero et al. (Genome Biol 2001) describe two alternative USP28 exons between
exons 18 and 20: "19a" (62 aa) and "19b". If 19a were mixed into our counts, the exon 19
PSI could be wrong.

**What we found.**
- Ensembl has a 186-bp exon (= 62 aa) at hg38 chr11:113,807,951-113,808,136, just upstream
  of our exon. This matches Valero's 19a. It is in 14 Ensembl transcripts, including the
  Ensembl canonical one (USP28-217, which has both 19a and our exon). Neither RefSeq isoform
  used by Belal et al. has it.
- So our 96-bp exon is Valero's "19b" [Likely: 19a's length matches; Valero gives no
  coordinates]. Order along the mRNA: exon 18, 19a, 19b (ours), exon 20.
- In the Kaessmann annotation, 19a is segments s15 (72 bp) + s16 (114 bp); Ensembl also
  has a 114-bp short form, which is s16 alone.

**Does 19a distort our PSI?** No [Likely]. The script lists the junctions around our exon
(s13). Reads that skip our exon come from two junctions: 19a to exon 20 (i9) and exon 18 to
exon 20 (i10). Reads that include it come from the exon body and the junctions into and out
of it, whether they come from 19a or exon 18 (i8, i11, i12, i13). So every transcript that
skips 19b counts as exclusion and every one that keeps it counts as inclusion, whatever
happens at 19a. The 1.95 factor in step 2 fits this: inclusion reads have two junctions plus
the exon body, exclusion reads one junction.

**What it does change: interpretation.** Our PSI counts every 19b-containing transcript,
with or without 19a. Short reads cannot tell whether 19a and 19b sit in the same molecule.
The paper will say "exon 19 (19b) inclusion", not "the long RefSeq isoform".

**Side observation (descriptive, pooled over ages).** Median app PSI for 19a (s16) is
0.67 in heart, 0.25 in cerebellum, 0.11 in brain, and 0.02-0.05 in kidney, liver, ovary,
testis. It is not part of the frozen tests.
