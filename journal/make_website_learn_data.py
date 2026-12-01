# =============================================================================
# EXAMPLE DATA FOR website_learn/ (the "How a COVID test finds the virus" site)
# =============================================================================
# Writes website_learn/example_data.js with three ready-made examples. The two
# real ones carry the NCBI Primer-BLAST results saved for that same target,
# so the website can compare its designs with Primer-BLAST's at once:
#
#   1. reference genome NC_045512.2, N gene (28274-29533)
#        Primer-BLAST: data/ncbi_blast/primer_blast_n_gene_design.txt
#   2. Omicron BA.1 genome OL672836.1, spike gene (21497-25309)
#        Primer-BLAST: data/ncbi_blast/primer_blast_omicron_spike.txt
#   3. a fake 62-base genome that is its own target: the shortest random
#      sequence (seed search, see FAKE) that still gives a design at the
#      default settings. No saved Primer-BLAST results; the website can
#      run Primer-BLAST live.
#
# Primer-BLAST positions are 1-based on its template, which is the target
# gene itself, so they are positions inside the target.
#
# Run it with:  python3 journal/make_website_learn_data.py
# =============================================================================

import json
import os

from first_model_factor_specificity import read_fasta

PROJECT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BLAST = os.path.join(PROJECT, "data", "ncbi_blast")

EXAMPLES = [
    ("N gene, original virus (2020)", "data/reference/NC_045512.2.fasta", 28274, 29533,
     "N gene", "primer_blast_n_gene_design.txt"),
    ("Spike gene, Omicron BA.1", "data/variants/Omicron_BA.1_OL672836.1.fasta", 21497, 25309,
     "spike gene", "primer_blast_omicron_spike.txt"),
]

# random.Random(43 * 1000 + 62): 62 bases, the shortest found that passes
# every check (GC, Tm, hairpins, dimers, one product) with the genome = target
FAKE = "GTGAAGATCCCTTGCCGATGCGGTTCGGCAGGCGAGGTTAATCCCCCAACATTTTTGCTGGC"

ROLES = {"Forward primer": "forward", "Reverse primer": "reverse", "Internal oligo": "probe"}


def read_primer_blast(path):
    """[{forward, reverse, probe: {seq, start, end, tm}, product_length}] from a saved page."""
    pairs = []
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if line.startswith("Primer pair"):
                pairs.append({})
            elif fields[0] in ROLES and pairs:
                start, end = sorted((int(fields[4]), int(fields[5])))
                pairs[-1][ROLES[fields[0]]] = {"seq": fields[1], "start": start, "end": end,
                                               "tm": float(fields[6])}
            elif fields[0] == "Product length" and pairs:
                pairs[-1]["product_length"] = int(fields[1])
    return [p for p in pairs if "forward" in p and "reverse" in p]


def main():
    examples = []
    for label, fasta, start, end, gene, blast_file in EXAMPLES:
        name, genome = read_fasta(os.path.join(PROJECT, fasta))
        examples.append({
            "label": label,
            "genome_name": name,
            "genome": genome,
            "target_name": f"{gene}, genome positions {start}-{end}",
            "target": genome[start - 1:end],
            "primer_blast": read_primer_blast(os.path.join(BLAST, blast_file)),
        })
    examples.append({"label": "Fake: 62 bases", "genome_name": "fake genome (62 bases)",
                     "genome": FAKE, "target_name": "the whole fake genome", "target": FAKE,
                     "primer_blast": []})
    out = os.path.join(PROJECT, "website_learn", "example_data.js")
    with open(out, "w") as handle:
        handle.write("// Made by journal/make_website_learn_data.py: two genomes with a target gene\n"
                     "// and NCBI Primer-BLAST's saved designs for it, and one 62-base fake.\n")
        handle.write("window.LEARN_EXAMPLES = " + json.dumps(examples) + ";\n")
    for e in examples:
        print(f"{e['label']}: genome {len(e['genome'])} bases, target {len(e['target'])}, "
              f"{len(e['primer_blast'])} Primer-BLAST pairs")


if __name__ == "__main__":
    main()
