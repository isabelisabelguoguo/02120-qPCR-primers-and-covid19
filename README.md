# 02120 qPCR primers and covid-19
#qPCR
# qPCR primer specificity across SARS-CoV-2 variants

02-120 Programming for Scientists, Fall 2026.

## Website (public)

**https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/**

- **Newest website version:** [How a COVID Test Finds the Virus](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/website_learn/):
  for a general audience. An animation of PCR, how the probe works, the
  Version 3 designer with simple settings (including primer and probe
  length), and a comparison with NCBI Primer-BLAST that marks exact matches.
  One button runs Primer-BLAST live on NCBI with the same settings and
  temperature rules (about a minute). Examples: the N gene, the Omicron
  spike gene, and a 62-base fake genome.
- [Version 1](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/website/):
  designs primers on GC content only.
- [Version 2](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/website_temperature/):
  adds melting temperature.
- [Version 3](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/website_structures/):
  adds primer-dimer and hairpin checks and user-set reaction conditions.

All four run in the browser. They are published from `website/`,
`website_temperature/`, `website_structures/` and `website_learn/` by
`.github/workflows/pages.yml` on every push.

### How the designer works (Version 3)

1. Find the target gene in the genome (either strand).
2. At every position in the gene, pick one forward primer, one reverse
   primer (18-24 bases) and one probe (18-30 bases): the length whose Tm is
   closest to 63 C for primers or 70 C for the probe (with the default 55 C
   annealing step), with 40-60 % GC.
3. Pair forward and reverse primers into 60-150 bp products (Tms within
   4 C) and put the probe nearest the middle (at least 2 C above the primers).
4. Rank every design: closest to the target Tms and shortest product first.
5. Go down the ranking, skipping designs that overlap an earlier pick, form
   hairpins or primer dimers, or bind anywhere else in the genome. Keep the
   first 3.

Version 1 picks lengths by GC (closest to 50 %) instead of Tm; Version 2
skips the hairpin and dimer checks.

## Scientific question

Do qPCR primer sets designed early in the pandemic still match the genomes of
Alpha, Delta, and Omicron? Which targets keep matching, which acquire
mismatches, and where in the primer do those mismatches fall?

## Results

We checked the CDC's three N-gene assays (N1, N2, N3: forward primer,
reverse primer and probe each), published in early 2020, against one genome
each of Alpha, Beta, Delta and Omicron BA.1 (`journal/variant_check.py`,
mismatch allowance 2).

**Do the early primers still match?** Yes. All three assays still make
exactly one product of the original size on every variant (N1 72 bp, N2
67 bp, N3 72 bp), and every primer still matches perfectly.

**Which targets keep matching, and which gain mismatches?**

| Assay | Alpha | Beta | Delta | Omicron BA.1 |
|---|---|---|---|---|
| N1 | match | match | match | 1 mismatch in the probe |
| N2 | match | match | match | match |
| N3 | match | match | match | match |

Only one of the 45 checks (9 oligos × 5 genomes, the original included)
has a mismatch: the N1 probe on Omicron.

**Where does the mismatch fall?** In the probe, not a primer: Omicron's
C28311T change sits at base 3 from the probe's 5' end, 22 bases from its
3' end, so the first model gives it no 3'-end risk. The second model shows
it lowers the probe's melting temperature from 71.2 to 64.3 C (-6.8 C).
That is still about 9 C above the 55 C annealing step, so the probe stays
bound and the assay still lights up, though the signal may come a little
later.

**Checks on these results:** NCBI BLAST finds the same binding sites and the
same mismatch counts (36 of 36). The first file labelled "Alpha" turned out
to be Beta (#42), so a real Alpha genome was added (#73).

**Why it matters for new designs:** the CDC chose stretches of the N gene
that stayed the same across variants. Primers our designer picks from one
genome can land on a variant's mutations: on the N gene, only 4 of 12
Version 3 designs worked on all variants, against 3 of 3 for the CDC.
Ranking designs that match every variant first fixed this (12 of 12, #74).

**Limits:** one genome per variant, and mismatches are judged by our
models, not by a lab test.

## What the program will do

Given a primer pair and a genome, predict every PCR product the pair would
amplify. A k-mer index locates candidate binding sites on both strands,
mismatches are allowed and scored by distance from the 3' end, and sites
facing each other at a plausible distance are paired into products. A harness
runs published primer sets against each variant genome and reports which
targets survive.

## Checks

- CDC N1, N2, and N3 must each give one product on the reference genome, at
  the amplicon sizes published in Lu et al. (2020).
- Primer sites planted by hand in short synthetic sequences, including
  reverse-strand and single-mismatch cases.
- Nearest-neighbor melting temperatures compared against Primer3 at matched
  salt and oligo concentrations.

## What the models account for

Besides whether the bases pair:

**Where and how a primer binds (first model, `first_model_factor_specificity.py`)**
1. Distance of each mismatch from the primer's 3' end
2. Mismatch severity (which base faces which: severe or mild)
3. Specificity: exactly one product, no stray products elsewhere in the
   genome (and none in the human genome, checked with Primer-BLAST)
4. Product length: primers must face each other 20-1000 bases apart
5. Probe binding inside the product (otherwise "no signal")
6. Small insertions/deletions (a 1-base gap in the primer's 5' half)
7. Missing data: sites touching N bases are "not assessable"
8. Degenerate bases (Y = C or T, R = A or G, N = any, ...)

**Temperature and structure (second model, `second_model_annealing_temp.py`)**

9. Melting temperature (Tm), nearest-neighbor model, matches Primer3 to 0.01 C
10. Annealing temperature: fraction of each oligo bound, and how much a
    mismatch lowers the Tm
11. Reaction conditions: salt, Mg2+, dNTPs and oligo concentrations (user-set)
12. qPCR temperature rules: primer Tm 6-13 C above annealing, primers within
    4 C of each other, probe 2 C above the primers
13. Primer dimers (fail below -9 kcal/mol)
14. Hairpins (fail below -3 kcal/mol, or -2 with a primer's 3' end in the stem)

**Primer designer only (`primer_design.py` and the websites)**

15. GC content 40-60 %
16. Primer length 18-24 bases
17. Conservation: designs that match every given variant genome rank first

**Not accounted for yet:** runs of one base, AT stretches and a 3' GC clamp;
Tm at insertion/deletion sites and for two side-by-side mismatches; folding
of the virus RNA at the binding site; a predicted Ct or copying efficiency;
more than one genome per variant. 

## Demo Script

journal/presentation_script.md
(journal/presentation_script.md).

## Data
see data folder
## Running it
first model does not account for annealing temperature, but includes pseudoprimers, solve-by-hand cases, and checks CDC primers
second model does attempt to account for annealing temperature but still needs some work
**first website applies our primer specificity model in reverse: it finds possible primers for a given genome and target gene while accounting for specificity, mismatch allowance, GC content, 3' distance of mismatches, mismatch severity, etc.
Limitation: it does not yet include annealing temperature, but the website's first version was tested against reverse-engineered test cases, CDC primers, and we generated some possible cases to see how the primers our website produces compares with NCBI BLAST **
**update** ran comparison against NCBI primer-BLAST primers and created second model to account for annealing temperature. Two versions are located at the top of this document.
