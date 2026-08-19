# Full mitogenome PCG phylogenomic pipeline (*Dahlica* / Psychidae)

Builds a partitioned protein-coding-gene supermatrix tree from MitoFinder
assemblies. The 13 mitochondrial PCGs (COX1–3, ND1–6, ND4L, ATP6, ATP8,
CYTB) are extracted per sample from the per-contig GFF + contig FASTA,
multi-copy annotations (NUMTs / shadow contigs) are resolved against a
reference by amino-acid identity, each gene is aligned separately, and the
alignments are concatenated into a partitioned matrix for IQ-TREE.

rRNAs, tRNAs, and the control region are deliberately excluded (unalignable
across this sampling; the whole-mitogenome alignment they produce is the
problem this pipeline avoids).

## Requirements

- Python 3 with Biopython (extraction / resolution scripts)
- MAFFT (alignment)
- AMAS (concatenation)
- IQ-TREE 2 (tree inference)
- R with `ape`, `ggtree`, `ggtreeExtra`, `ggplot2`, `dplyr`, `readr`,
  `ggnewscale`, `scales` (plotting)

## Inputs

- MitoFinder `results/` directory: per-sample `*.mitogenome/*_Final_Results/`
  containing `*_contig_N_raw.gff` and matching `*_contig_N.fasta`.
- Reference mitogenome GenBank (annotated) — here *Dahlica ochrostigma*
  MK890245.
- `dropped_samples.txt`: sample IDs to exclude, one per line.
- `traits_for_PSYtree_fullMito.csv`: `Sample, Species, Rep_Mode, Ploidy,
  Location` for tree annotation.

## Run order

1. **Inventory the assemblies**

   ```
   python3 scripts/gene_inventory.py <results_dir> gene_inventory.tsv
   ```
   Reports per-sample gene presence and flags multi-copy cases. Use it to
   decide sample drops (completeness) and to anticipate the resolution load.

2. **Extract the reference PCGs** (the identity yardstick)

   ```
   python3 scripts/extract_reference_pcgs.py <reference.gb> mitoGenesRef/pcg_refs.faa
   ```

3. **Extract sample PCGs** into per-gene multi-FASTAs

   ```
   python3 scripts/extract_sample_pcgs.py <results_dir> allMitoGenes dropped_samples.txt
   ```
   Single-copy genes are written directly; multi-copy cases are held in
   `allMitoGenes/multicopy_pending.tsv`.

4. **Resolve multi-copy genes** (report, then apply)

   ```
   python3 scripts/check_pcgs.py <results_dir> allMitoGenes/multicopy_pending.tsv \
       mitoGenesRef/pcg_refs.faa allMitoGenes/decisions.tsv
   # inspect the table; edit allMitoGenes/decisions.tsv if any call is wrong
   python3 scripts/resolve_pcgs.py <results_dir> allMitoGenes \
       allMitoGenes/multicopy_pending.tsv allMitoGenes/decisions.tsv
   ```
   Winners are chosen by % amino-acid identity to the reference (BLOSUM62
   local alignment, translation table 5). After this, every gene file holds
   one sequence per kept sample.

5. **Align each gene** (MAFFT L-INS-i, PBS array)

   ```
   qsub scripts/align_nt.pbs
   ```
   Direct-nucleotide alignment per gene into `alignedMitoGenes_nt/`. Edit
   the `PROJ` path and array range inside the script for your layout.

6. **Concatenate and infer the tree**

   ```
   bash scripts/concat_and_tree.sh
   ```
   AMAS builds the supermatrix + RAxML-style partition file; IQ-TREE runs
   ModelFinder with partition merging (`MFP+MERGE`), UFBoot (`-B 1000`) and
   SH-aLRT (`--alrt 1000`). (Commands only — wrap in your scheduler as
   needed.)

7. **Plot the tree**

   ```
   Rscript scripts/plot_fullMito_tree.R
   ```
   Reads the tree + trait table; renders tip-colour and annotated-strip
   versions. Set `tipColourVar` and the input filenames at the top.

## Notes

- **GFF-based extraction, not the `.gb`.** MitoFinder v1.4.1 frequently
  writes an empty per-sample `.gb`; the per-contig `*_raw.gff` + contig
  FASTA are reliable and are what these scripts use.
- **Single- vs multi-contig filenames** are both handled
  (`*_mtDNA_contig_raw.gff` and `*_mtDNA_contig_N_raw.gff`).
- **Idempotent by rebuild.** Extraction and resolution rewrite the per-gene
  files from scratch each run rather than appending, so re-running is safe.
- **Multi-copy resolution is human-reviewed:** `check_pcgs.py` proposes the
  top-identity candidate; you approve or override in `decisions.tsv` before
  `resolve_pcgs.py` applies it.
