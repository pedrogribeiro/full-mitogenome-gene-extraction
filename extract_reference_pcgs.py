#!/usr/bin/env python3
"""
Extract the 13 protein-coding genes from an annotated mitogenome GenBank
record, translate each to amino acids under the invertebrate mito code
(table 5), and write one combined FASTA of AA reference sequences.

These references are the anchor for Phase 1 multi-copy resolution:
candidate sample contigs are scored by %AA identity against them.

Gene names are read from the CDS /gene qualifier and matched exactly
(case-insensitive) to the 13 targets, so tRNAs, rRNAs, and anything else
are ignored. ND4 vs ND4L never collide (exact match).

Usage:
    python extract_reference_pcgs.py <ref.gb> <out.faa>
"""

import sys
from Bio import SeqIO
from Bio.Seq import Seq

TABLE = 5  # invertebrate mitochondrial

PCGS = [
    "COX1", "COX2", "COX3",
    "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6",
    "ATP6", "ATP8", "CYTB",
]
PCG_UP = {g.upper(): g for g in PCGS}


def main():
    if len(sys.argv) != 3:
        sys.exit("Usage: python extract_reference_pcgs.py <ref.gb> <out.faa>")
    gb, out = sys.argv[1], sys.argv[2]

    rec = SeqIO.read(gb, "genbank")
    found = {}

    for feat in rec.features:
        if feat.type != "CDS":
            continue
        names = feat.qualifiers.get("gene", [])
        canon = None
        for nm in names:
            canon = PCG_UP.get(nm.upper())
            if canon:
                break
        if canon is None or canon in found:
            continue

        nt = feat.extract(rec.seq)  # honors strand + coordinates
        aa = nt.translate(table=TABLE)
        aa = str(aa).rstrip("*")  # drop terminal stop if present
        found[canon] = aa

    missing = [g for g in PCGS if g not in found]
    if missing:
        sys.stderr.write("WARNING: genes not found in reference: "
                         + ", ".join(missing) + "\n")

    with open(out, "w") as fh:
        for g in PCGS:
            if g in found:
                fh.write(f">{g}\n{found[g]}\n")

    print(f"Reference PCGs extracted: {len(found)}/13")
    for g in PCGS:
        if g in found:
            print(f"  {g:5s} {len(found[g])} aa")
    print(f"\nWritten: {out}")


if __name__ == "__main__":
    main()
