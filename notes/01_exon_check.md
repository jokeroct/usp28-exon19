# Step 1: which exon is "exon 19"?

**What it does.** Downloads the exon positions of the two RefSeq USP28 transcripts
(long NM_020886.4, short NM_001346258.2) from the UCSC Genome Browser API, and lists
which exons the long one has but the short one lacks. It also asks Ensembl which
USP28 transcripts contain that exon.

**Why.** Exon numbers differ between papers and databases (Valero 2001 used "19a/19b").
Genomic coordinates are the only safe identifier. Every later step relies on this one.

**Result.** Exactly one exon differs: exon 19 of NM_020886.4, 96 bp (= 32 aa, keeps the
reading frame), hg38 chr11:113,806,489-113,806,584 on the minus strand. These are the
same coordinates as the Kaessmann segment hum.12181.s13 (hg19 chr11:113,677,211-113,677,306).

**What could go wrong.** RefSeq versions change. The accession versions (.4, .2) are
pinned, so a newer version would not match and the script would print nothing for it.
UCSC coordinates are 0-based starts; the script adds 1 to report 1-based positions,
matching Ensembl and VastDB.
