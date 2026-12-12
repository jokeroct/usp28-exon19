# USP28 exon 19 inclusion across human organ development

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25116670.svg)](https://doi.org/10.5281/zenodo.25116670)

Analysis code for a preprint by Mohan Das Adhikari (Independent researcher).
The final manuscript is in `manuscript/` (Word and PDF). The preprint is on Zenodo:
https://doi.org/10.5281/zenodo.25116670

**Question.** USP28 has two main isoforms that differ by one 96-bp exon (exon 19,
32 amino acids): long NM_020886.4 includes it, short NM_001346258.2 skips it.
Belal et al. (Nat Commun 2025, doi:10.1038/s41467-025-66341-3) showed that the
short isoform is critical for p53 stabilisation after a prolonged mitosis in cultured cells. This project measures how
exon 19 inclusion (PSI) changes across human organ development, using public
data from Mazin et al. (Nat Genet 2021).

**Exon 19 coordinates.** hg38 chr11:113,806,489-113,806,584 (-);
hg19 chr11:113,677,211-113,677,306. By coordinates, it matches Kaessmann segment
hum.12181.s13, VastDB HsaEX0069695 and Ensembl ENSE00001106032
(see `results/01_exon_check.txt`).

## How to cite
Adhikari, M. D. (2026). *USP28 exon 19 inclusion rises during human brain development*
(Version v1) [Preprint]. Zenodo. https://doi.org/10.5281/zenodo.25116670

This DOI always points to the latest version. Version 1 alone is
https://doi.org/10.5281/zenodo.25116671.

## Layout
- `scripts/` numbered analysis steps, run in order from the repo root
- `notes/` a plain-language note for each step: what it does, why, what could go wrong
- `results/` outputs committed with the code
- `data/raw/` downloaded data (not committed; each script records its source)

## Run
Python 3.13; packages in `requirements.txt`.

    python scripts/01_exon_check.py > results/01_exon_check.txt
    python scripts/02_extract_exon19.py
    python scripts/03_check_exon19a.py > results/03_exon19a_check.txt
    python scripts/bbreg.py            # self-check of the model code
    python scripts/04_main_analysis.py
    python scripts/05_figure1.py       # final Figure 1
    python scripts/06_posthoc_checks.py  # post hoc, added after review (not in frozen plan)

## Use of AI tools
I used Claude (Anthropic), an AI assistant, to write the analysis code and the draft of
the manuscript. I analyzed and reviewed the results, and I take full responsibility for the work. The analysis plan in `docs/analysis_plan.md` was frozen (git tag `plan-frozen`)
before the tests were run.

## Data and licence
Input data are public: per-sample splicing read counts from the evo-devo alternative
splicing app (apps.kaessmannlab.org/alternative-splicing; Mazin et al., Nat Genet 2021,
doi:10.1038/s41588-021-00851-w). The raw files are not redistributed here; `results/`
holds only the exon 19 counts extracted from them. Code is released under
the MIT licence (`LICENSE`).
