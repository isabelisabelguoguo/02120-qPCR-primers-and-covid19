# 02120 qPCR primers and covid-19
#qPCR
# qPCR primer specificity across SARS-CoV-2 variants

02-120 Programming for Scientists, Fall 2026.

## Website

### [How a COVID Test Finds the Virus](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/website_learn/)

A free web page that designs the short pieces of DNA (two **primers** and,
if you want one, a **probe**) that a qPCR test uses to detect one gene, in
any genome you give it. The examples use SARS-CoV-2, and the page also shows how a COVID test
works. It runs in your browser; there is nothing to install.

**How to use it**

1. **Watch (optional).** Press **Play** in the first section to see, step
   by step, how a PCR test finds and copies the virus. The second section
   shows what the probe does.
2. **Choose a sequence.** In **Design primers**, click an example (the N
   gene, the Omicron spike gene, or a short fake sequence), or paste your
   own: the whole genome in the left box and the gene you want to detect
   in the right box.
3. **Keep the settings, or change them.** The starting values match a
   standard COVID test, so you can leave them as they are. The probe is
   optional: untick **Design a probe** to get primers only, for a test
   that uses a glowing dye such as SYBR Green instead of a probe, or for
   plain PCR.
4. **Click Design primers.** After a few seconds you get up to 3 designs.
   Each shows where the primers (and probe) sit on the gene, their sequences
   (ready to order, written 5' to 3'), and a Copy button for each.
5. **Compare with NCBI (optional).** At the bottom, click **Run
   Primer-BLAST with these settings**. About a minute later, the
   suggestions from NCBI's own primer tool appear next to ours. Any primer
   or probe that is exactly the same is outlined, and each NCBI design
   names the closest of ours.

**Good to know**

- Every design is checked to make just one product in the genome you
  pasted. It is not checked against other viruses.
- Without a probe, the dye also lights up on stray products such as
  primers stuck to each other, so a melt curve after the run is needed to
  check there is one clean product.
- No designs? Try a wider product length, or a different part of the gene.
- These are computer predictions; a real test would still need lab checks.

<br>

---

*Read more*

---

## Scientific question

Do qPCR primer sets designed early in the pandemic still match the genomes of
Alpha, Delta, and Omicron? Which targets keep matching, which acquire
mismatches, and where in the primer do those mismatches fall?

## Results

We checked the CDC's three N-gene assays (N1, N2, N3: forward primer,
reverse primer and probe each), published in early 2020, against one genome
each of Alpha, Beta, Delta and Omicron BA.1 (`journal/variant_check.py`,
mismatch allowance 2). These variant genomes were collected between March
and November 2021, about 14 to 22 months after the CDC released the
primers in January 2020.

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
same mismatch counts (36 of 36).

**How our designer differs from the CDC's primers and NCBI Primer-BLAST:**

| | CDC N1-N3 (2020) | NCBI Primer-BLAST | Our designer |
|---|---|---|---|
| How primers are chosen | by experts, from the first genomes | Primer3, from one template | automatically, from one genome (and other variants if given) |
| Melting temperature | lab-tested | same calculation as ours (agrees within 0.005 C) | same calculation, with qPCR rules: primers 6-13 C above annealing, probe at least 2 C above the primers |
| Probe | built for qPCR, ~10 C above the primers | an internal oligo, often not warm enough (6 of 10 less than 2 C above the primers on the Omicron spike) | built for qPCR, aimed 7 C above the primers |
| Off-target check | lab-tested | BLAST against a chosen database (we used the human genome) | our first model on the whole virus genome, with mismatches and 3'-end risk |
| Hairpins and primer dimers | lab-tested | self-complementarity scores | rejects designs above set energy limits |
| Variants | chose regions that stayed the same | not considered | can rank designs that match every given variant first |
| Works on all variants | N gene: 3 of 3 | Omicron spike: 10 of 10 (N gene not tested) | N gene: 4 of 12; 12 of 12 with variant ranking |

In short, our designer uses the same temperature science as Primer-BLAST
but adds qPCR probe rules and checks across variants, which is what kept
the CDC's primers working. It does not yet check other viruses or the human
genome, which Primer-BLAST does.

**Limits:** one genome per variant, and mismatches are judged by our
models, not by a lab test.

## What we built based on these findings

- **First model: where primers bind** (`first_model_factor_specificity.py`).
  Given primers, a probe and a genome, it finds every binding site on both
  strands, allows mismatches and scores how close they are to the 3' end,
  and lists every product. This is what showed the CDC primers still work
  on every variant.
- **Second model: temperature and structure**
  (`second_model_annealing_temp.py`). Melting temperature, how much a
  mismatch lowers it, whether each oligo stays bound at the annealing step,
  and hairpins and primer dimers. This showed the Omicron N1 probe mismatch
  costs 6.8 C but leaves the probe bound.
- **Primer designer** (`primer_design.py`). Runs the two models in reverse:
  given a genome and a target gene, it suggests primer and probe sets that
  make one product, suit qPCR temperatures, and (optionally) match every
  variant, as the CDC's did.
- **Websites.** The designer in the browser (Versions 1-3), and a page for
  a general audience that explains the test and compares our designs with
  NCBI Primer-BLAST, run live.

### Website versions

All run in the browser and are published from `website/`,
`website_temperature/`, `website_structures/` and `website_learn/` by
`.github/workflows/pages.yml` on every push
([home page](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/)).

- [How a COVID Test Finds the Virus](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/website_learn/) (newest): Version 3 with simple
  settings, an optional probe, the explainer and live Primer-BLAST.
- [Version 1](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/website/):
  designs primers on GC content only.
- [Version 2](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/website_temperature/):
  adds melting temperature.
- [Version 3](https://isabelisabelguoguo.github.io/02120-qPCR-primers-and-covid19/website_structures/):
  adds primer-dimer and hairpin checks and user-set reaction conditions.

### How the designer works (Version 3)

1. Find the target gene in the genome (either strand).
2. At every position in the gene, pick one forward primer, one reverse
   primer (18-24 bases) and one probe (18-30 bases): the length whose Tm is
   closest to 63 C for primers or 70 C for the probe (with the default 55 C
   annealing step), with 40-60 % GC.
3. Pair forward and reverse primers into 60-150 bp products (Tms within
   4 C) and put the probe nearest the middle (at least 2 C above the primers).
   The probe can be turned off (primers only); then nothing has to fit
   between the primers and products can be as short as 36 bp.
4. Rank every design: closest to the target Tms and shortest product first.
5. Go down the ranking, skipping designs that overlap an earlier pick, form
   hairpins or primer dimers, or bind anywhere else in the genome. Keep the
   first 3.

Version 1 picks lengths by GC (closest to 50 %) instead of Tm; Version 2
skips the hairpin and dimer checks.

## Checks

**Fake examples with known answers.** Small made-up genomes where we know
in advance what should happen, so a wrong result is easy to spot:
- Primer sites planted by hand in short sequences, including the reverse
  strand, single mismatches and small gaps, with the expected products
  worked out by hand.
- Five designer cases (`test_cases_web_specificity.txt`): a 200-base target
  inside random sequence, some with a second copy of the target elsewhere.
  An exact copy must reject every design (it would make two products); a
  copy with a change every 6th base is too different to count; a change
  every 12th base is close enough to bind; a target over 70 % GC must stop
  with an error. All five give the expected result.
- The shortest fake example (62 bases) on the website, run through NCBI
  Primer-BLAST live: Primer-BLAST picked the same reverse primer and probe
  as our top design.

**Real examples against published primers.**
- The CDC's N1, N2 and N3 give one product each on the original genome, at
  the sizes published by Lu et al. (2020).
- NCBI BLAST finds the same binding sites and mismatch counts as our first
  model for every CDC oligo on every variant (36 of 36).

**Against NCBI Primer-BLAST and Primer3.**
- Melting temperatures match Primer3 to 0.01 C and Primer-BLAST to
  0.005 C at the same salt and primer amounts.
- On the N gene, all 10 of Primer-BLAST's designs are among the
  designs our designer considered.

**Code checks.** Three test suites, one per model and one for the designer,
all pass (`journal/test_*.py`), and `check_website_port.py` confirms each
website gives the same designs as the Python on every test case.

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
