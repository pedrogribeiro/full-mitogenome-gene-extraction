#!/usr/bin/env python3
"""
Phase 0 — gene inventory across MitoFinder per-sample GFFs.

Reads every *_raw.gff under <results_dir>, tallies the 15 target genes
(13 PCGs + 2 rRNAs) per sample, and writes:
  - a samples x genes TSV of per-gene counts, with total-present and
    multi-copy flag columns
  - a printed summary (samples with all 15, gene-count distribution,
    full list of multi-copy sample x gene pairs)

Gene names are matched EXACTLY (case-insensitive) on column 9 of the GFF,
so ND4 and ND4L are never confused. tRNAs are ignored by not being in the
target set. Sample IDs come from the GFF seqid (col 1), stripped of the
'.mitogenome[.N]' suffix, so single- and multi-contig samples collapse to
one ID and multi-contig copies of a gene are summed (the NUMT signal).

Usage:
    python gene_inventory.py <results_dir> <out.tsv>
"""

import sys
import os
import glob

# 13 PCGs + 2 rRNAs, in a fixed display order. Matched case-insensitively.
TARGET_GENES = [
    "COX1", "COX2", "COX3",
    "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6",
    "ATP6", "ATP8", "CYTB",
    "rrnL", "rrnS",
]
TARGET_UP = {g.upper(): g for g in TARGET_GENES}  # uppercase -> canonical


def sample_id_from_seqid(seqid):
    """PSY_0056.mitogenome.2 -> PSY_0056 ; PSY_0100.mitogenome -> PSY_0100."""
    marker = ".mitogenome"
    if marker in seqid:
        return seqid.split(marker)[0]
    return seqid  # fallback: use the raw seqid


def main():
    if len(sys.argv) != 3:
        sys.exit("Usage: python gene_inventory.py <results_dir> <out.tsv>")

    results_dir, out_tsv = sys.argv[1], sys.argv[2]

    gffs = glob.glob(os.path.join(results_dir, "**", "*_raw.gff"), recursive=True)
    if not gffs:
        sys.exit(f"No *_raw.gff found under {results_dir}")

    # counts[sample][canonical_gene] = int
    counts = {}
    for gff in gffs:
        with open(gff) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9:
                    continue
                if f[2].lower() != "gene":
                    continue
                name = f[8].strip()
                canon = TARGET_UP.get(name.upper())
                if canon is None:
                    continue  # tRNA or anything not in the target set
                sample = sample_id_from_seqid(f[0])
                counts.setdefault(sample, {}).setdefault(canon, 0)
                counts[sample][canon] += 1

    samples = sorted(counts)

    # write TSV
    header = ["sample"] + TARGET_GENES + ["total_genes_present", "multicopy_genes"]
    with open(out_tsv, "w") as out:
        out.write("\t".join(header) + "\n")
        for s in samples:
            row = [s]
            present = 0
            multi = []
            for g in TARGET_GENES:
                c = counts[s].get(g, 0)
                row.append(str(c))
                if c >= 1:
                    present += 1
                if c > 1:
                    multi.append(f"{g}({c})")
            row.append(str(present))
            row.append(";".join(multi))
            out.write("\t".join(row) + "\n")

    # printed summary
    n = len(samples)
    full = [s for s in samples if all(counts[s].get(g, 0) >= 1 for g in TARGET_GENES)]
    dist = {}
    for s in samples:
        p = sum(1 for g in TARGET_GENES if counts[s].get(g, 0) >= 1)
        dist[p] = dist.get(p, 0) + 1
    multi_pairs = []
    for s in samples:
        for g in TARGET_GENES:
            c = counts[s].get(g, 0)
            if c > 1:
                multi_pairs.append((s, g, c))

    print(f"Samples parsed:            {n}")
    print(f"Samples with all 15 genes: {len(full)}")
    print("\nGene-count distribution (genes present -> n samples):")
    for p in sorted(dist, reverse=True):
        print(f"  {p:2d} genes : {dist[p]} samples")
    print(f"\nMulti-copy (sample x gene) pairs to resolve: {len(multi_pairs)}")
    for s, g, c in multi_pairs:
        print(f"  {s}\t{g}\t{c} copies")
    print(f"\nTSV written: {out_tsv}")


if __name__ == "__main__":
    main()
