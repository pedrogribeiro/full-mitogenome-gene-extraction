#!/usr/bin/env python3
"""
Phase 1 — extract the 13 PCGs from every kept sample into per-gene
nucleotide multi-FASTAs.

For each sample the extractor walks every '*_contig_N_raw.gff', pairs it
1:1 with its '*_contig_N.fasta' (filename substitution _raw.gff -> .fasta,
verified single-record, contig-local coordinates), and extracts each PCG
by coordinate + strand as NUCLEOTIDE.

  - single-copy gene (exactly one annotation across all the sample's
    contigs) -> written to <outdir>/<GENE>.fasta as >PSY_XXXX
  - multi-copy gene (2+ annotations) -> HELD BACK, not written, logged to
    <outdir>/multicopy_pending.tsv for the resolver to adjudicate by
    %AA identity to the reference.

All 13 per-gene files are rebuilt fresh each run (never appended =
idempotent). Samples listed in the drop file are skipped.

Usage:
    python extract_sample_pcgs.py <results_dir> <outdir> <drop_file>
"""

import sys
import os
import glob
from Bio import SeqIO
from Bio.SeqFeature import SeqFeature, FeatureLocation

PCGS = [
    "COX1", "COX2", "COX3",
    "ND1", "ND2", "ND3", "ND4", "ND4L", "ND5", "ND6",
    "ATP6", "ATP8", "CYTB",
]
PCG_UP = {g.upper(): g for g in PCGS}


def sample_id_from_seqid(seqid):
    marker = ".mitogenome"
    return seqid.split(marker)[0] if marker in seqid else seqid


def load_drops(drop_file):
    drops = set()
    with open(drop_file) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            drops.add(line.split()[0])  # first token = sample ID
    return drops


def parse_gff_genes(gff_path):
    """Yield (canonical_gene, start1, end1, strand) for PCG 'gene' lines."""
    with open(gff_path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2].lower() != "gene":
                continue
            canon = PCG_UP.get(f[8].strip().upper())
            if canon is None:
                continue
            start, end, strand = int(f[3]), int(f[4]), f[6]
            yield canon, start, end, strand


def extract_seq(contig_seq, start1, end1, strand):
    """GFF is 1-based inclusive; FeatureLocation is 0-based half-open."""
    loc = FeatureLocation(start1 - 1, end1, strand=(-1 if strand == "-" else 1))
    feat = SeqFeature(loc, type="gene")
    return str(feat.extract(contig_seq))


def main():
    if len(sys.argv) != 4:
        sys.exit("Usage: python extract_sample_pcgs.py "
                 "<results_dir> <outdir> <drop_file>")
    results_dir, outdir, drop_file = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(outdir, exist_ok=True)

    drops = load_drops(drop_file)

    # sample -> gene -> list of (seq, contig_basename, start, end, strand)
    per_sample = {}

    gffs = sorted(glob.glob(os.path.join(results_dir, "**", "*_contig_*_raw.gff"),
                            recursive=True))
    # some single-contig samples use '*_mtDNA_contig_raw.gff' (no number)
    gffs += sorted(glob.glob(os.path.join(results_dir, "**",
                                          "*_mtDNA_contig_raw.gff"),
                             recursive=True))

    contig_cache = {}
    for gff in gffs:
        fasta = gff.replace("_raw.gff", ".fasta")
        if not os.path.exists(fasta):
            sys.stderr.write(f"WARNING: no contig FASTA for {gff}\n")
            continue
        if fasta not in contig_cache:
            rec = SeqIO.read(fasta, "fasta")  # verified single-record
            contig_cache[fasta] = rec.seq
        contig_seq = contig_cache[fasta]

        sample = None
        for canon, s, e, strand in parse_gff_genes(gff):
            # derive sample from the contig header once
            if sample is None:
                sample = sample_id_from_seqid(
                    SeqIO.read(fasta, "fasta").id)
            if sample in drops:
                continue
            seq = extract_seq(contig_seq, s, e, strand)
            per_sample.setdefault(sample, {}).setdefault(canon, []).append(
                (seq, os.path.basename(fasta), s, e, strand))

    # split single-copy vs multi-copy
    gene_records = {g: [] for g in PCGS}   # gene -> list of (sample, seq)
    pending = []                            # (sample, gene, candidates...)

    for sample in sorted(per_sample):
        for gene in PCGS:
            hits = per_sample[sample].get(gene, [])
            if len(hits) == 1:
                gene_records[gene].append((sample, hits[0][0]))
            elif len(hits) > 1:
                pending.append((sample, gene, hits))

    # write per-gene multi-FASTAs (fresh rebuild)
    for gene in PCGS:
        with open(os.path.join(outdir, f"{gene}.fasta"), "w") as out:
            for sample, seq in gene_records[gene]:
                out.write(f">{sample}\n{seq}\n")

    # write pending log
    pend_path = os.path.join(outdir, "multicopy_pending.tsv")
    with open(pend_path, "w") as out:
        out.write("sample\tgene\tn_copies\tcontig\tstart\tend\tstrand\tlength\n")
        for sample, gene, hits in pending:
            for seq, contig, s, e, strand in hits:
                out.write(f"{sample}\t{gene}\t{len(hits)}\t{contig}\t"
                          f"{s}\t{e}\t{strand}\t{len(seq)}\n")

    # summary
    print("Per-gene sequences written (single-copy samples):")
    for gene in PCGS:
        print(f"  {gene:5s} {len(gene_records[gene])}")
    n_pending = len(pending)
    print(f"\nMulti-copy (sample x gene) held pending: {n_pending}")
    for sample, gene, hits in pending:
        print(f"  {sample}\t{gene}\t{len(hits)} copies")
    print(f"\nPer-gene FASTAs: {outdir}/<GENE>.fasta")
    print(f"Pending log:     {pend_path}")


if __name__ == "__main__":
    main()
