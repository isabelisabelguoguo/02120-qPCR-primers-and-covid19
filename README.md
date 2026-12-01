# 02120 qPCR primers and covid-19
#qPCR
# qPCR primer specificity across SARS-CoV-2 variants

02-120 Programming for Scientists, Fall 2026.

## Website (public)

**https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/**

- [Version 1](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/website/):
  designs primers on GC content only.
- [Version 2](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/website_temperature/):
  adds melting temperature.
- [Version 3](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/website_structures/):
  adds primer-dimer and hairpin checks and user-set reaction conditions.

All three run in the browser. They are published from `website/`,
`website_temperature/` and `website_structures/` by
`.github/workflows/pages.yml` on every push.

## Scientific question

Do qPCR primer sets designed early in the pandemic still match the genomes of
Alpha, Delta, and Omicron? Which targets keep matching, which acquire
mismatches, and where in the primer do those mismatches fall?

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

## Presentation

A 5-minute script for a general audience, with short answers to likely
questions: [`journal/presentation_script.md`](journal/presentation_script.md).

## Data
see data folder
## Running it
first model does not account for annealing temperature, but includes pseudoprimers, solve-by-hand cases, and checks CDC primers
second model does attempt to account for annealing temperature but still needs some work
**first website applies our primer specificity model in reverse: it finds possible primers for a given genome and target gene while accounting for specificity, mismatch allowance, GC content, 3' distance of mismatches, mismatch severity, etc.
Limitation: it does not yet include annealing temperature, but the website's first version was tested against reverse-engineered test cases, CDC primers, and we generated some possible cases to see how the primers our website produces compares with NCBI BLAST **
**update** ran comparison against NCBI BLAST primers and created second model to account for annealing temperature. Two versions are located at the top of this document.
