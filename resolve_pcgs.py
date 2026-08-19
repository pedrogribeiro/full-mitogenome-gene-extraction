#!/usr/bin/env python3
"""
Phase 1 resolver, step 2 of 2 — APPLY.

Reads the (possibly hand-edited) decisions file from check_pcgs.py and
merges each chosen multi-copy winner into its per-gene FASTA.

For each uncommented 'sample<tab>gene<tab>chosen_contig_fasta' line, the
coordinates are looked up in multicopy_pending.tsv (joined on
sample+gene+contig), the chosen copy is extracted as nucleotide, and
written into <genes_dir>/<GENE>.fasta as >SAMPLE.

Idempotent by rebuild: for each affected gene, the file is rewritten from
its CURRENT single-copy records (whatever extract_sample_pcgs.py wrote)
PLUS the resolved winners for that gene. Any prior copy of a resolved
sample already in the file is dropped first, so re-running never
duplicates and never appends blindly.

Usage:
    python resolve_pcgs.py <results_dir> <genes_dir> <pending.tsv> <decisions.tsv>
"""

import sys
import os
from Bio import SeqIO
from Bio.SeqFeature import SeqFeature, FeatureLocation


def read_pending(pending_tsv):
    """(sample,gene,contig) -> (start,end,strand)."""
    coords = {}
    with open(pending_tsv) as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            sample, gene, ncop, contig, start, end, strand, length = f[:8]
            coords[(sample, gene, contig)] = (int(start), int(end), strand)
    return coords


def read_decisions(dec_tsv):
    """List of (sample, gene, chosen_contig) from uncommented lines."""
    chosen = []
    with open(dec_tsv) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            chosen.append((f[0], f[1], f[2]))
    return chosen


def find_contigs(results_dir):
    paths = {}
    for root, _, files in os.walk(results_dir):
        for fn in files:
            if fn.endswith(".fasta") and "_mtDNA_contig_" in fn:
                paths[fn] = os.path.join(root, fn)
    return paths


def extract_nt(fasta, start1, end1, strand):
    seq = SeqIO.read(fasta, "fasta").seq
    loc = FeatureLocation(start1 - 1, end1, strand=(-1 if strand == "-" else 1))
    return str(SeqFeature(loc, type="gene").extract(seq))


def read_fasta_records(path):
    """Return list of (header, seq) preserving order; [] if file absent."""
    recs = []
    if not os.path.exists(path):
        return recs
    for r in SeqIO.parse(path, "fasta"):
        recs.append((r.id, str(r.seq)))
    return recs


def main():
    if len(sys.argv) != 5:
        sys.exit("Usage: python resolve_pcgs.py <results_dir> <genes_dir> "
                 "<pending.tsv> <decisions.tsv>")
    results_dir, genes_dir, pending_tsv, dec_tsv = sys.argv[1:5]

    coords = read_pending(pending_tsv)
    chosen = read_decisions(dec_tsv)
    contig_paths = find_contigs(results_dir)

    # gene -> {sample: winner_seq}
    winners = {}
    for sample, gene, contig in chosen:
        key = (sample, gene, contig)
        if key not in coords:
            sys.exit(f"ERROR: {sample}/{gene}/{contig} not in pending log "
                     f"(check the chosen_contig spelling in decisions.tsv)")
        s, e, strand = coords[key]
        path = contig_paths.get(contig)
        if path is None:
            sys.exit(f"ERROR: contig FASTA not found: {contig}")
        seq = extract_nt(path, s, e, strand)
        winners.setdefault(gene, {})[sample] = seq

    # rebuild each affected gene file: current records (minus any resolved
    # sample) + the winners for that gene
    print("Resolved winners merged per gene:")
    for gene, sample_seq in sorted(winners.items()):
        path = os.path.join(genes_dir, f"{gene}.fasta")
        current = read_fasta_records(path)
        resolved_samples = set(sample_seq)
        kept = [(h, s) for (h, s) in current if h not in resolved_samples]
        merged = kept + [(smp, sq) for smp, sq in sorted(sample_seq.items())]
        with open(path, "w") as out:
            for h, s in merged:
                out.write(f">{h}\n{s}\n")
        print(f"  {gene:5s} +{len(sample_seq)} winner(s) -> {len(merged)} total")

    # final per-gene totals across ALL gene files in the dir
    print("\nFinal per-gene sequence counts:")
    for fn in sorted(os.listdir(genes_dir)):
        if fn.endswith(".fasta"):
            n = sum(1 for _ in SeqIO.parse(os.path.join(genes_dir, fn), "fasta"))
            print(f"  {fn:14s} {n}")


if __name__ == "__main__":
    main()
