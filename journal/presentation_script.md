# 5-minute presentation script (for a general audience)

About 700 words, roughly 5 minutes at a normal pace. Stage directions in
[brackets]. Results are from Logs 14-16 of `diary.md`.

---

## 1. The hook (~30 s)

"When you took a COVID test at a clinic, the most accurate kind was a **PCR
test**. Those tests were designed in early 2020, using the very first version
of the virus.

But the virus kept changing. We got Alpha, then Delta, then Omicron. So my
question was: **do the tests designed at the start of the pandemic still work
on the later variants?**"

## 2. How a PCR test works (~1 min)

"A virus's genome is a long string of letters: A, C, G and T. For COVID it's
about 30,000 letters.

A PCR test uses **primers**. These are short pieces of DNA, about 20 letters
long, built to stick to one exact spot on the virus. You use two of them, one
at each end of a short stretch. When both stick, the machine copies the
stretch between them millions of times.

There's also a third piece called the **probe**. It sticks in the middle and
lights up when copying happens. Light means a positive test.

The problem is that when the virus mutates, a letter can change right where a
primer sticks. A small change might not matter. But if it lands at the
**3′ end**, the tip where copying starts, the test can fail and miss the
virus."

[Diagram:]

```
virus:  ─────[primer→]══════[probe]══════[←primer]─────
```

## 3. What I built (~1 min 15 s)

"I wrote a program in Python that works like a **virtual PCR test**.

You give it a set of primers and a virus genome. It searches both strands of
the genome for every place the primers could stick, even with a couple of
mismatched letters. It records how far each mismatch is from the 3′ end, and
pairs up primers that face each other into products, the stretches that
would get copied.

Then it gives each product a verdict:
- **product**: the test works
- **at risk**: probably works, but there's a mismatch near the tip
- **no signal**: the DNA copies but the probe doesn't light up
- **not assessable**: the genome has missing data at that spot

I checked the program against the real CDC tests on the original virus. It
found exactly one product for each, at exactly the published size. I also
checked it against **NCBI BLAST**, the standard tool scientists use for this,
and the two **agreed on all 36 primer–genome pairs**."

## 4. Results (~1 min 15 s)

"I tested the CDC's three tests, called N1, N2 and N3, on five genomes: the
original virus, Alpha, Beta, Delta and Omicron.

**The main result: every CDC test still works on every variant.** The only
mismatch I found was in the N1 probe on Omicron, and it wasn't bad enough to
break the test.

Then I flipped the program around. Instead of checking primers, I built a
website that **designs** new primers for any gene. There are three versions,
each adding a layer:
- **Version 1** picks primers by their letter content.
- **Version 2** adds melting temperature, how warm the primer can get before
  it falls off.
- **Version 3** checks whether primers stick to each other or fold up on
  themselves.

When I tested my own designs on all the variants, I found something
surprising. Only **4 to 7 of the 12 designs** worked on every variant. The
failures all had the same cause: they sat on spots where a variant had
mutated. So I added a feature that ranks designs by whether they **match
every variant**. With it, **12 out of 12 top designs worked on all
variants**, and one landed on almost the same spot as the CDC's own N3
test."

[Show the website live here.]

## 5. Limits and takeaway (~45 s)

"There are limits. I tested **one genome per variant**, out of about 9
million in public databases. And no program can predict a mutation that
hasn't happened yet. When I designed using only the older variants, one top
design still failed on Omicron, because of a deletion nobody had seen before.

And a computer can only predict. Only a lab test proves a primer works.

**The takeaway:** the original CDC tests held up well because they target
parts of the virus that rarely change. If you design a test, choosing a
stable spot matters more than anything else. And you can check that on a
computer, in seconds, before spending money in the lab.

Thank you!"

---

## Tips
- Show the website live during section 4.
- If running long, shorten section 3, since the audience doesn't need every
  verdict.

## Likely questions and short answers
- **Why is high GC bad?** G–C pairs hold much more strongly than A–T (3
  hydrogen bonds instead of 2, and, more importantly, stronger stacking on
  neighbouring pairs). A GC-rich primer can hold on at the wrong spot despite
  mismatches and get copied there, has too high a Tm for its partner, and
  forms dimers and hairpins. Too little GC and it falls off. We keep 40–60 %.
- **Why do stray products come from GC-rich spots, not AT-rich ones?** At the
  annealing temperature (~55–60 °C), G–C pairs have spare strength to make up
  for a couple of mismatches, so a wrong spot still holds and gets copied.
  A–T pairs barely hold a perfect match, so a wrong AT-rich spot just falls
  off: nothing is copied (weak signal, not a false product).
- **What does a negative ΔG mean?** Energy is released when strands pair.
  More negative = more stable. Our limits: dimers fail below −9 kcal/mol,
  hairpins below −3 (−2 with a 3′ end in the stem).
- **How many genomes did you test?** Five, one per strain (reference, Alpha,
  Beta, Delta, Omicron). About 9 million are on NCBI (17 million+ on GISAID).
- **Could you test them all?** Our first model takes ~0.15 s per whole genome
  (~0.01 s on just the N gene), so ~16 days on one core for 9 million, plus
  ~270 GB to download. A random sample of ~1,000 per strain would give
  percentages to about ±3 % in minutes.
- **How do you know a product is the one you want?** Forward × reverse (not
  forward × forward), at the published position and length, with the probe
  binding inside. The CDC table is the answer key (`cdc_reference_check.py`).
