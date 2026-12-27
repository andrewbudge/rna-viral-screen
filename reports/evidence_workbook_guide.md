# Evidence Workbook Guide — RNA Viral Screen

Guide to `<sample>_evidence.xlsx` from the pipeline’s `report` task. Applies to any sample/run; IDs and values vary by library and assembly. The workbook is a filtered view — full tool outputs stay in `calls/<tool>/attempts/0/work/` in the run directory. Thresholds below are the current defaults in `scripts/report.py` (tunable there).

## Conventions

- Blank = no hit for that contig in that tool.
- **E-value**: expected chance hits at this quality; smaller is better (`0` = below reporting precision).
- **% identity**: matched fraction of the alignment — meaningless without alignment length/coverage.
- **Bit score**: normalized alignment score; higher is better. “Best hit” = highest bit score. Not comparable across databases.
- Subject names are **full FASTA headers** (accession, product, organism), recovered from source FASTAs.

## Overview

Headline counts for the sample: read pairs before/after fastp, Q30 rates, duplication rate, assembly stats (contig count, total Mb, N50, longest, ≥500 bp count), candidate counts for each screen, hit counts per search, recruitment totals, geNomad call counts, Summary row count, and the inclusion criteria in force. Start here to sanity-check a run before digging into contigs.

## Summary

One row per contig meeting ≥1 inclusion criterion (anything plausibly viral), ranked by criteria count → geNomad score → RVDB bit score → depth. Confidence: **high** = ≥2 criteria, or viroid hit, or geNomad ≥0.9 with viral taxonomy; **medium** = one strong criterion with good read support (breadth ≥90%); **low** = the rest.

| Reason | Rule |
|---|---|
| `genomad_strong` / `genomad_plasmid_strong` | geNomad score ≥ 0.8 |
| `rvdb_strong` | RVDB-prot: e-value ≤1e-5, bitscore ≥50, identity ≥30%, length ≥50 aa, coverage ≥20% |
| `uniref50_viral` | UniRef50 hit to a viral cluster (TaxID under Viruses), bitscore ≥50, length ≥50 aa |
| `viroid` | Viroid BLASTN e-value ≤1e-5 |
| `retrotransposon` | RVDB description keyword match (RT/gag-pol/integrase/copia/…) — beware RdRp cross-hits |

Columns, grouped:

- **Contig/coverage:** `contig`, `length` (bp), `bowtie_breadth_pct` (% bases covered ≥1×; 100% = fully supported), `bowtie_depth` (mean × over full length), `bowtie_mapq` (~40 unique, ~1 multi-mapping).
- **geNomad:** `genomad_score`, `genomad_taxonomy`, `genomad_gene_taxonomy` (gene-level lineages, may be several).
- **RVDB:** `rvdb_subject` (full header), `rvdb_pident`, `rvdb_alnlen` (aa), `rvdb_evalue`, `rvdb_bitscore`, `rvdb_scovhsp` (% of subject covered).
- **UniRef50/viroid:** `uniref50_viral_hit_count`, `uniref50_best` + `uniref50_pident` (best hit overall, not necessarily viral), `viroid_pident`.
- **Judgement:** `inclusion_reasons`, `confidence`, `likely_host_gene` (`yes` = subject matches the `host_type` keyword set — plant default; animal/fungal/bacterial/generic available — heuristic filter only), `complete_genome_pct` (best single-alignment % of a complete genome covered; see below).

Illustrative pattern: a partial viral fragment shows geNomad ≈1 with viral taxonomy, a high-identity polymerase hit over a few hundred aa, viral UniRef50 support, 100% breadth at low depth, and `complete_genome_pct` ≪100. A host contaminant shows extreme depth with `likely_host_gene = yes`.

## fastp / bbduk

- **fastp:** before/after totals, Q20/Q30, GC, read lengths, per-reason losses, duplication, insert peak, adapter-trimmed count.
- **bbduk:** verbatim rRNA-depletion stats, one log line per row; check input reads and rRNA-matched fraction.

## Assembly

Top 200 longest contigs. Distinguish `spades_cov` (assembler k-mer estimate in the contig name) from `bowtie_depth`/`bowtie_breadth_pct` (independent remapping support — trust these; 0% breadth = unsupported).

## geNomad sheets

- **geNomad_virus:** score (0–1), FDR, hallmark genes (≥1 corroborates), topology, taxonomy. `Unclassified` is common for short contigs — not evidence against a virus.
- **geNomad_plasmid:** plasmid score/hallmarks/conjugation/AMR genes; header-only = no calls.
- **geNomad_taxonomy:** per-gene assignments with agreement fraction and lineage; useful when the contig call is `Unclassified`.

## RVDB_prot_best / UniRef50_best

Best hit per contig (by bit score) with full headers; top-25 lists live in the raw run outputs. Shared columns: identity, alignment length, mismatches/gaps, coordinates, e-value, bit score, query/subject lengths, `qcovhsp` (% contig), `scovhsp` (% subject), frame. `UniRef50_best` adds `viral = yes` when the cluster TaxID is under Viruses — the reliable viral test, since most UniRef50 hits are host proteins.

## viroid_blastn

All alignments for 150–450 bp candidates (12-column BLAST format). Empty = no hits. Summary only credits `viroid` at e-value ≤1e-5.

## Complete_genomes_best

Best contig hit per contig vs. complete viral genomes, sorted by `subject_cov_pct` (= % of reference genome covered by that one alignment). Near 100% = essentially complete genome (ends of circular genomes may clip). `qcovhsp` is the converse (% of contig). Multiple contigs may tile one reference — check their sum or `Read_recruitment` breadth.

## Read_recruitment

Cleaned reads mapped to all complete genomes; one row per reference with ≥1 mapped read (all others omitted). Columns: full `reference` header, `ref_length`, `mapped_reads`, `covbases`, `coverage_pct` (breadth — **sort by this**), `mean_depth` (over full length), `mean_mapq`.

Catches trace viruses too sparse to assemble. Warnings: (1) high `mapped_reads` with tiny breadth = cross-mapping to a conserved patch, not a real complete virus; (2) a few reads prove matching fragments, not expression or completeness; (3) recruitment cannot distinguish transcript from DNA carryover.

## Coverage

Full `samtools coverage` table for reads mapped to labelled contigs — the support data behind Summary’s Bowtie2 columns. `meandepth` averages over the full contig length (uncovered bases = 0); low MAPQ indicates multi-mapping contigs.

## Reading a workbook in four steps

1. **Overview** — does run scale/quality look sane?
2. **Summary** — filter `likely_host_gene` blank, `confidence = high`; require breadth ≈100%.
3. **Completeness** — `complete_genome_pct` / Complete_genomes_best per contig; Read_recruitment breadth for fragmented or unassembled viruses.
4. **Audit** — single-criterion rows (especially keyword-only `retrotransposon`) go to the best-hit sheets for manual review before reporting.
