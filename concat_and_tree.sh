#!/bin/bash
# Concatenate the per-gene alignments into a partitioned supermatrix (AMAS)
# and infer the tree (IQ-TREE). These are the commands as run; scheduler
# (PBS) boilerplate is intentionally omitted.

set -euo pipefail

ALN_DIR=alignedMitoGenes_nt        # directory of per-gene aligned FASTAs
PREFIX=PSY_fullMitoTree            # IQ-TREE output prefix
THREADS=8

# --- concatenate: supermatrix + RAxML-style partition file ---
python3 -m amas.AMAS concat \
    -i "${ALN_DIR}"/*.fasta -f fasta -d dna \
    -u phylip -t PSYfullMitoPCGs.phy \
    -p partitions.txt -y raxml

# --- (optional) matrix QC ---
python3 -m amas.AMAS summary \
    -i "${ALN_DIR}"/*.fasta -f fasta -d dna -o summary_inputs.txt
python3 -m amas.AMAS summary \
    -i PSYfullMitoPCGs.phy -f phylip -d dna -o summary_concat.txt

# --- tree: ModelFinder + partition merging, UFBoot + SH-aLRT ---
iqtree2 -s PSYfullMitoPCGs.phy -p partitions.txt \
    -m MFP+MERGE --prefix "${PREFIX}" \
    -B 1000 --alrt 1000 --bnni -T "${THREADS}"
