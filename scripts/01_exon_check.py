"""Step 1: confirm which genomic exon is USP28 "exon 19".

Compares RefSeq NM_020886.4 (long) and NM_001346258.2 (short) exons from the
UCSC API (hg38, hg19), and lists Ensembl transcripts containing the exon.
Run: python scripts/01_exon_check.py > results/01_exon_check.txt
"""
import json, ssl, urllib.request, certifi
CTX=ssl.create_default_context(cafile=certifi.where())
def get(u):
    return json.load(urllib.request.urlopen(urllib.request.Request(u, headers={"Accept":"application/json"}), timeout=60, context=CTX))
# UCSC RefSeq (hg38 and hg19)
for g, s, e in [("hg38",113790000,113950000),("hg19",113660000,113820000)]:
    d = get(f"https://api.genome.ucsc.edu/getData/track?genome={g};track=ncbiRefSeq;chrom=chr11;start={s};end={e}")
    for t in d["ncbiRefSeq"]:
        if t["name"] in ("NM_020886.4","NM_001346258.2"):
            st=[int(x) for x in t["exonStarts"].strip(",").split(",")]; en=[int(x) for x in t["exonEnds"].strip(",").split(",")]
            ex=sorted(zip(st,en), reverse=(t["strand"]=="-"))
            print(g, t["name"], t["strand"], "nexons", len(ex))
            for i,(a,b) in enumerate(ex,1):
                if 113677000<a<113677500 or 113806300<a<113806800: print("   exon",i, f"{a+1}-{b}", b-a,"bp")
            globals().setdefault("ex_"+g,{})[t["name"]]=set(ex)
    L,S= globals()["ex_"+g]["NM_020886.4"], globals()["ex_"+g]["NM_001346258.2"]
    print(g,"exons in long only:",[(a+1,b,b-a) for a,b in sorted(L-S)],"short only:",[(a+1,b,b-a) for a,b in sorted(S-L)])
# Ensembl GRCh38
d=get("https://rest.ensembl.org/lookup/symbol/homo_sapiens/USP28?expand=1")
for t in d["Transcript"]:
    hit=[x for x in t["Exon"] if x["start"]==113806489 and x["end"]==113806584]
    if hit: print("Ensembl", t["id"], t.get("display_name"), t.get("biotype"), "is_canonical",t.get("is_canonical"), "has exon", hit[0]["id"])
