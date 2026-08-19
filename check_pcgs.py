#!/usr/bin/env python3
"""
Phase 1 resolver, step 1 of 2 — REPORT.

For every multi-copy sample x gene held back by extract_sample_pcgs.py,
score each candidate contig's copy by % amino-acid identity to the gene's
reference protein (local alignment, BLOSUM62, translation table 5), and:

  - print a decision table (sample, gene, contig, nt length, internal
    stops, %id to reference)
  - write a PRE-FILLED decisions file defaulting to the top-scoring
    candidate per sample x gene, with rejected candidates shown as
    commented lines so you can inspect and swap before applying.

You read the table, edit the decisions file if any call looks wrong,
then run resolve_pcgs.py to apply it.

Usage:
    python check_pcgs.py <results_dir> <pending.tsv> <pcg_refs.faa> <decisions_out.tsv>
"""

import sys
import os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.Align import PairwiseAligner, substitution_matrices

TABLE = 5

def load_refs(faa):
    return {r.id: str(r.seq) for r in SeqIO.parse(faa, "fasta")}

def build_aligner():
    a = PairwiseAligner()
    a.mode = "local"
    a.substitution_matrix = substitution_matrices.load("BLOSUM62")
    a.open_gap_score = -11
    a.extend_gap_score = -1
    return a

def pct_id(aligner, query_aa, ref_aa):
    """% identity over aligned columns of the best local alignment."""
    if not query_aa:
        return 0.0
    aln = aligner.align(ref_aa, query_aa)[0]
    # count identical aligned positions
    ref_a, qry_a = aln[0], aln[1]
    idn = tot = 0
    for rc, qc in zip(ref_a, qry_a):
        if rc == "-" or qc == "-":
            continue
        tot += 1
        if rc == qc:
            idn += 1
    return 100.0 * idn / tot if tot else 0.0

def extract_nt(fasta, start1, end1, strand):
    seq = SeqIO.read(fasta, "fasta").seq
    loc = FeatureLocation(start1 - 1, end1, strand=(-1 if strand == "-" else 1))
    return str(SeqFeature(loc, type="gene").extract(seq))

def translate_aa(nt):
    trimmed = nt[:len(nt) - (len(nt) % 3)]  # trim to codon multiple
    return str(Seq(trimmed).translate(table=TABLE))

def main():
    if len(sys.argv) != 5:
        sys.exit("Usage: python check_pcgs.py <results_dir> <pending.tsv> "
                 "<pcg_refs.faa> <decisions_out.tsv>")
    results_dir, pending_tsv, refs_faa, dec_out = sys.argv[1:5]

    refs = load_refs(refs_faa)
    aligner = build_aligner()

    # group pending rows by (sample, gene)
    groups = {}
    with open(pending_tsv) as fh:
        header = fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            sample, gene, ncop, contig, start, end, strand, length = f[:8]
            groups.setdefault((sample, gene), []).append(
                dict(contig=contig, start=int(start), end=int(end),
                     strand=strand, length=int(length)))

    # locate each contig fasta under results_dir (by basename)
    contig_paths = {}
    for root, _, files in os.walk(results_dir):
        for fn in files:
            if fn.endswith(".fasta") and "_mtDNA_contig_" in fn:
                contig_paths[fn] = os.path.join(root, fn)

    print(f"{'sample':10s} {'gene':5s} {'contig':50s} {'nt':>5s} "
          f"{'stops':>5s} {'%id':>6s}  pick")
    print("-" * 92)

    decisions = []  # (sample, gene, chosen_contig, alt_lines)
    for (sample, gene) in sorted(groups):
        ref = refs.get(gene)
        cands = groups[(sample, gene)]
        scored = []
        for c in cands:
            path = contig_paths.get(c["contig"])
            if path is None:
                scored.append((c, None, None, None)); continue
            nt = extract_nt(path, c["start"], c["end"], c["strand"])
            aa = translate_aa(nt)
            stops = aa.rstrip("*").count("*")   # internal stops
            pid = pct_id(aligner, aa.replace("*", ""), ref) if ref else 0.0
            scored.append((c, len(nt), stops, pid))

        # rank by %id desc (None last)
        scored.sort(key=lambda t: (t[3] is None, -(t[3] or 0)))
        best = scored[0]
        for i, (c, ln, stops, pid) in enumerate(scored):
            mark = "  <== CHOSEN" if i == 0 else ""
            pid_s = f"{pid:6.1f}" if pid is not None else "   n/a"
            ln_s = f"{ln:5d}" if ln is not None else "  n/a"
            st_s = f"{stops:5d}" if stops is not None else "  n/a"
            print(f"{sample:10s} {gene:5s} {c['contig']:50s} {ln_s} "
                  f"{st_s} {pid_s}{mark}")
        alt = [c for (c, *_ ) in scored[1:]]
        decisions.append((sample, gene, best[0]["contig"], alt))
        print()

    # write pre-filled decisions file
    with open(dec_out, "w") as out:
        out.write("# sample\tgene\tchosen_contig_fasta\n")
        out.write("# default = top %id candidate; edit the chosen line to "
                  "override, rejected candidates shown as comments\n")
        for sample, gene, chosen, alt in decisions:
            out.write(f"{sample}\t{gene}\t{chosen}\n")
            for a in alt:
                out.write(f"#   alt: {sample}\t{gene}\t{a['contig']}\n")

    print(f"Decisions file written: {dec_out}")
    print("Inspect it, edit any chosen line if needed, then run resolve_pcgs.py")


if __name__ == "__main__":
    main()
