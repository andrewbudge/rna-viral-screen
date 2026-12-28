#!/usr/bin/env python3
"""Build a multi-sheet XLSX evidence report for the rvs pipeline."""
import argparse
import json
import os
import re
import sys
from collections import defaultdict

from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

# Inclusion criteria for the Summary sheet (tunable)
GENOMAD_MIN_SCORE = 0.8
RVDB_MIN_EVALUE = 1e-5
RVDB_MIN_BITSCORE = 50.0
RVDB_MIN_PIDENT = 30.0
RVDB_MIN_LENGTH = 50
RVDB_MIN_COV = 20.0
UNIREP_MIN_BITSCORE = 50.0
UNIREP_MIN_LENGTH = 50
VIROID_MIN_EVALUE = 1e-5
RETRO_KW = re.compile(
    r"retrotranspos|reverse transcript|\breverse\b|\bgag\b|\bpol\b|"
    r"gag/pol|gag-pol|integrase|copia|gypsy|\bLTR\b|transposon|retroelement|retrovir",
    re.I,
)
HOST_KEYWORDS = {
    "plant": (
        r"photosystem|phytochrome|serine.threonine|ubiquitin|Hsp70|heat shock|"
        r"calmodulin|NADH|actin|tubulin|ribosomal|translation|elongation|DnaJ|"
        r"ATPase|ABC|NORK|WD40|cyclin|histone|thioredoxin|glycine-rich|oligopeptidase|"
        r"methyltransferase|Hsp90|valyl-tRNA|serine-hydroxymethyltransferase|chloroplast|plastid"
    ),
    "animal": (
        r"globin|hemoglobin|haemoglobin|albumin|keratin|collagen|insulin|immunoglobulin|"
        r"T-cell receptor|B-cell receptor|MHC|HLA|cytochrome|GAPDH|actin|tubulin|ribosomal|"
        r"histone|ubiquitin|chaperone|proteasome|mitochondri|ATP synthase|Hsp70|Hsp90|heat shock"
    ),
    "fungal": (
        r"chitin synthase|glucan|hydrophobin|ergosterol|mating-type|mating type|"
        r"actin|tubulin|ribosomal|histone|ubiquitin|chaperone|proteasome|mitochondri"
    ),
    "bacterial": (
        r"GroEL|GroES|FtsZ|recA|gyrase|flagellin|peptidoglycan|16S ribosomal|23S ribosomal|"
        r"ribosomal protein|chaperone|proteasome|ATPase|translation|elongation"
    ),
    "generic": (
        r"ribosomal|translation|elongation|histone|ubiquitin|chaperone|proteasome|"
        r"actin|tubulin|heat shock|Hsp70|Hsp90|ATPase|mitochondri|chloroplast|plastid"
    ),
}


def host_regex(host_type):
    key = (host_type or "plant").strip().lower()
    if key not in HOST_KEYWORDS:
        print("WARNING: unknown host_type %r; falling back to generic keywords" % host_type, file=sys.stderr)
        key = "generic"
    return re.compile(HOST_KEYWORDS[key], re.I)
NUM_RE = re.compile(r"^-?\d+$|^-?\d+\.\d+([eE][-+]?\d+)?$|^-?\d+[eE][-+]?\d+$")


def read_tsv(path):
    if not path or not os.path.exists(path):
        return []
    with open(path, encoding="utf-8", errors="replace") as f:
        return [line.rstrip("\r\n").split("\t") for line in f if line.strip()]


def fasta_stats(path):
    lengths = []
    if path and os.path.exists(path):
        with open(path, encoding="utf-8", errors="replace") as f:
            for line in f:
                if line.startswith(">"):
                    m = re.search(r"_length_(\d+)_", line)
                    lengths.append(int(m.group(1)) if m else 0)
    lengths.sort(reverse=True)
    total = sum(lengths)
    half, cum = total / 2.0, 0
    n50 = 0
    for ln in lengths:
        cum += ln
        if cum >= half:
            n50 = ln
            break
    return {
        "n": len(lengths),
        "total": total,
        "max": lengths[0] if lengths else 0,
        "n50": n50,
        "ge500": sum(1 for x in lengths if x >= 500),
        "ge1000": sum(1 for x in lengths if x >= 1000),
    }


def best_by_query(rows):
    best = {}
    for r in rows:
        if len(r) < 12:
            continue
        try:
            bits = float(r[11])
        except ValueError:
            continue
        q = r[0]
        if q not in best or bits > float(best[q][11]):
            best[q] = r
    return best


def pick_file(files, suffix, must_contain=None):
    for p in files:
        b = os.path.basename(p)
        if b.endswith(suffix) and (must_contain is None or must_contain in p):
            return p
    return None


def coerce(v):
    if NUM_RE.match(v):
        try:
            return int(v) if re.match(r"^-?\d+$", v) else float(v)
        except ValueError:
            return v
    return v


def add_sheet(wb, title, header, rows, max_width=55):
    ws = wb.create_sheet(title=title[:31])
    ws.append(header)
    for c in ws[1]:
        c.font = Font(bold=True, color="1F3864")
        c.fill = PatternFill("solid", fgColor="DDEBF7")
    for r in rows:
        ws.append([coerce(str(x)) if x is not None else "" for x in r])
    ws.freeze_panes = "A2"
    if rows:
        ws.auto_filter.ref = "A1:%s%d" % (get_column_letter(len(header)), len(rows) + 1)
    for i, col in enumerate(header, start=1):
        w = max(len(str(col)), min(max_width, max((len(str(r[i - 1])) for r in rows[:2000]), default=0)))
        ws.column_dimensions[get_column_letter(i)].width = min(max_width, max(10, w + 2))
    return ws


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--fastp", required=True)
    ap.add_argument("--bbduk", required=True)
    ap.add_argument("--spades", required=True)
    ap.add_argument("--viroid-cands", required=True)
    ap.add_argument("--large-cands", required=True)
    ap.add_argument("--viroid-hits", required=True)
    ap.add_argument("--rvdb", required=True)
    ap.add_argument("--uniref", required=True)
    ap.add_argument("--coverage", required=True)
    ap.add_argument("--genomad-files", nargs="*", default=[])
    ap.add_argument("--viral-uniref", required=True)
    ap.add_argument("--complete-hits", default="")
    ap.add_argument("--rvdb-headers", default="")
    ap.add_argument("--uniref-headers", default="")
    ap.add_argument("--complete-headers", default="")
    ap.add_argument("--recruit-idxstats", default="")
    ap.add_argument("--recruit-coverage", default="")
    ap.add_argument("--recruit-headers", default="")
    ap.add_argument("--host-type", default="plant")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    HOST_KW = host_regex(a.host_type)

    # Load data
    fastp = json.load(open(a.fastp))
    fsum = fastp["summary"]
    spades_stats = fasta_stats(a.spades)
    viroid_stats = fasta_stats(a.viroid_cands)
    large_stats = fasta_stats(a.large_cands)
    bbduk_lines = read_tsv(a.bbduk)
    viroid_rows = read_tsv(a.viroid_hits)
    rvdb_rows = read_tsv(a.rvdb)
    uniref_rows = read_tsv(a.uniref)
    complete_rows = read_tsv(a.complete_hits)
    cov_rows = read_tsv(a.coverage)
    genomad_files = a.genomad_files
    viral_uniref = set(x.strip().replace("UniRef50_", "") for x in open(a.viral_uniref) if x.strip())

    # Load parsed header lookups (multi-column from fetch_headers.py).
    # Format varies by source:
    #   rvdb:     sseqid  acc  product  organism
    #   uniref:   sseqid  cluster  protein_name  organism  taxid  repid
    #   complete: sseqid  acc  title
    #   recruit:  sseqid  acc  title
    def load_multi_headers(path, ncols=None):
        """Return dict sseqid → list of parsed fields.
        If ncols is given, enforces that many data columns (after sseqid)."""
        d = {}
        if path and os.path.exists(path):
            for line in open(path, encoding="utf-8", errors="replace"):
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) < 2:
                    continue
                sid = parts[0]
                fields = parts[1:]
                if ncols is not None and len(fields) != ncols:
                    # Back-compat: old single-column fallback
                    d[sid] = [""] * (ncols - 1) + [fields[0]]
                else:
                    d[sid] = fields
        return d

    rvdb_hdr = load_multi_headers(a.rvdb_headers, 3)       # acc, product, organism
    uniref_hdr = load_multi_headers(a.uniref_headers, 5)    # cluster, prot_name, organism, taxid, repid
    complete_hdr = load_multi_headers(a.complete_headers, 2)  # acc, title
    recruit_hdr = load_multi_headers(a.recruit_headers, 2)    # acc, title

    def rvdb_info(s):
        """Return (acc, product, organism); falls back to raw sseqid."""
        f = rvdb_hdr.get(s)
        if f:
            return (f[0], f[1], f[2])
        return ("", "", s)

    def uniref_info(s):
        """Return (cluster, prot_name, organism, taxid, repid)."""
        f = uniref_hdr.get(s)
        if f:
            return tuple(f[:5]) if len(f) >= 5 else (f[0] if f else "", "", "", "", "")
        return (s, "", "", "", "")

    def complete_info(s):
        """Return (acc, title); falls back to raw sseqid."""
        f = complete_hdr.get(s)
        if f:
            return (f[0], f[1])
        return ("", s)

    def recruit_info(s):
        """Return (acc, title); falls back to raw sseqid."""
        f = recruit_hdr.get(s)
        if f:
            return (f[0], f[1])
        return ("", s)

    # Read recruitment against complete genomes: join idxstats + coverage, keep mapped refs only
    recruit_cov = {}
    for r in read_tsv(a.recruit_coverage)[1:]:
        if len(r) >= 9:
            recruit_cov[r[0].lstrip("#")] = r
    recruit_rows = []
    recruit_total_reads = 0
    for r in read_tsv(a.recruit_idxstats):
        if len(r) < 4 or r[0] == "*":
            continue
        try:
            mapped = int(r[2])
            reflen = int(r[1])
        except ValueError:
            continue
        if mapped <= 0:
            continue
        recruit_total_reads += mapped
        c = recruit_cov.get(r[0], [])
        numreads = c[3] if len(c) > 3 else mapped
        covbases = c[4] if len(c) > 4 else ""
        breadth = c[5] if len(c) > 5 else ""
        depth = c[6] if len(c) > 6 else ""
        mapq = c[8] if len(c) > 8 else ""
        _acc, _title = recruit_info(r[0])
        recruit_rows.append([_title or r[0], reflen, numreads, covbases, breadth, depth, mapq])
    recruit_rows.sort(key=lambda x: (-int(x[2]) if str(x[2]).lstrip("-").isdigit() else 0,
                                     -(float(x[4]) if x[4] != "" else -1)))

    cov = {}
    for r in cov_rows[1:]:
        if len(r) >= 9:
            cov[r[0].lstrip("#")] = {"length": int(r[2]), "reads": int(r[3]),
                                     "covbases": int(r[4]), "breadth": float(r[5]),
                                     "depth": float(r[6]), "mapq": float(r[8])}
    rvdb_best = best_by_query(rvdb_rows)
    uniref_best = best_by_query(uniref_rows)
    viroid_best = best_by_query(viroid_rows)
    complete_best = best_by_query(complete_rows)
    def subject_cov_pct(r):
        try:
            return 100.0 * abs(int(r[9]) - int(r[8]) + 1) / int(r[13])
        except (ValueError, ZeroDivisionError, IndexError):
            return 0.0
    complete_pct = {}
    for r in complete_rows:
        if len(r) >= 15 and float(r[10]) <= 1e-5:
            pct = subject_cov_pct(r)
            if pct > complete_pct.get(r[0], 0):
                complete_pct[r[0]] = pct

    # Viral UniRef50 hits per contig (any hit to a viral cluster)
    uniref_viral = defaultdict(list)
    for r in uniref_rows:
        if len(r) < 12:
            continue
        sid = r[1].replace("UniRef50_", "")
        try:
            bits, ln, ev = float(r[11]), int(r[3]), float(r[10])
        except ValueError:
            continue
        if sid in viral_uniref and bits >= UNIREP_MIN_BITSCORE and ln >= UNIREP_MIN_LENGTH and ev <= 1e-5:
            uniref_viral[r[0]].append(r)

    # geNomad tables
    g_virus = pick_file(genomad_files, "virus_summary.tsv")
    g_plasmid = pick_file(genomad_files, "plasmid_summary.tsv")
    g_tax = pick_file(genomad_files, "taxonomy.tsv", "_annotate/")
    virus_rows = read_tsv(g_virus)[1:] if g_virus else []
    plasmid_rows = read_tsv(g_plasmid)[1:] if g_plasmid else []
    tax_rows = read_tsv(g_tax)[1:] if g_tax else []
    genomad_virus = {r[0]: r for r in virus_rows if r}
    genomad_plasmid = {r[0]: r for r in plasmid_rows if r}
    tax_by_contig = defaultdict(list)
    for r in tax_rows:
        if len(r) >= 5 and r[4] not in tax_by_contig[r[0]]:
            tax_by_contig[r[0]].append(r[4])

    # Retrotransposon-like RVDB hits per contig
    retro = defaultdict(list)
    for r in rvdb_rows:
        if len(r) < 16:
            continue
        try:
            bits, ev = float(r[11]), float(r[10])
        except ValueError:
            continue
        desc = rvdb_info(r[1])[1] or r[1]  # parsed product, fall back to raw sseqid
        if bits >= RVDB_MIN_BITSCORE and ev <= RVDB_MIN_EVALUE and RETRO_KW.search(desc):
            retro[r[0]].append(r)

    # --- Summary sheet: union of all requested evidence categories ---
    candidates = set(genomad_virus) | set(genomad_plasmid) | set(rvdb_best) | set(uniref_viral) | set(viroid_best) | set(retro)
    summary = []
    for q in sorted(candidates):
        reasons = []
        gv = genomad_virus.get(q)
        gp = genomad_plasmid.get(q)
        g_score, g_taxon = "", ""
        if gv:
            g_score = float(gv[6])
            g_taxon = gv[10] if len(gv) > 10 else ""
            if g_score >= GENOMAD_MIN_SCORE:
                reasons.append("genomad_strong")
        if gp and len(gp) > 5 and float(gp[5]) >= GENOMAD_MIN_SCORE:
            reasons.append("genomad_plasmid_strong")
            g_score = g_score or float(gp[5])

        rv = rvdb_best.get(q)
        rv_sub, rv_org, rv_pid, rv_len, rv_ev, rv_bits, rv_scov = "", "", "", "", "", "", ""
        if rv and len(rv) >= 16:
            _rv_acc, _rv_prod, _rv_org_val = rvdb_info(rv[1])
            rv_sub = _rv_prod or rv[1]
            rv_org = _rv_org_val
            rv_pid, rv_len = rv[2], rv[3]
            rv_ev, rv_bits, rv_scov = rv[10], rv[11], rv[14]
            try:
                if (float(rv[10]) <= RVDB_MIN_EVALUE and float(rv[11]) >= RVDB_MIN_BITSCORE
                        and float(rv[2]) >= RVDB_MIN_PIDENT and int(rv[3]) >= RVDB_MIN_LENGTH
                        and (float(rv[14]) >= RVDB_MIN_COV or float(rv[13]) >= RVDB_MIN_COV)):
                    reasons.append("rvdb_strong")
            except ValueError:
                pass
        if q in retro:
            reasons.append("retrotransposon")

        uv = uniref_best.get(q)
        if uv:
            _uv_cl, _uv_pn, _uv_org, _uv_tid, _uv_rid = uniref_info(uv[1])
            uv_sub = _uv_pn or uv[1]
            uv_org = _uv_org
        else:
            uv_sub, uv_pid, uv_org = "", "", ""
        uv_pid = uv[2] if uv else ""
        if q in uniref_viral:
            reasons.append("uniref50_viral")

        vd = viroid_best.get(q)
        vd_pid = vd[2] if vd else ""
        if vd and len(vd) >= 11 and float(vd[10]) <= VIROID_MIN_EVALUE:
            reasons.append("viroid")

        if not reasons:
            continue
        c = cov.get(q, {})
        breadth = c.get("breadth", "")
        depth = c.get("depth", "")
        n_crit = len(set(reasons))
        strong_nongenomad = any(x in reasons for x in ("rvdb_strong", "uniref50_viral", "viroid"))
        if n_crit >= 2 or "viroid" in reasons or (g_score and g_score >= 0.9 and "Viruses" in g_taxon):
            conf = "high"
        elif (g_score and g_score >= GENOMAD_MIN_SCORE) or strong_nongenomad or "retrotransposon" in reasons:
            conf = "medium" if breadth == "" or breadth >= 90 else "low"
        else:
            conf = "low"
        summary.append([
            q, c.get("length", int(re.search(r"_length_(\d+)_", q).group(1)) if re.search(r"_length_(\d+)_", q) else ""),
            breadth, depth, c.get("mapq", ""),
            g_score, g_taxon, "; ".join(tax_by_contig.get(q, []))[:200],
            rv_sub, rv_org, rv_pid, rv_len, rv_ev, rv_bits, rv_scov,
            len(uniref_viral.get(q, [])), uv_sub, uv_org, uv_pid, vd_pid,
            ";".join(sorted(set(reasons))), conf,
            "yes" if (rv_sub and HOST_KW.search(rv_sub)) else "",
            complete_pct.get(q, ""),
        ])
    summary.sort(key=lambda r: (
        -len(set(r[20].split(";"))),
        -(float(r[5]) if r[5] != "" else -1),
        -(float(r[13]) if r[13] != "" else -1),
        -(float(r[3]) if r[3] != "" else -1),
    ))
    sum_header = [
        "contig", "length", "bowtie_breadth_pct", "bowtie_depth", "bowtie_mapq",
        "genomad_score", "genomad_taxonomy", "genomad_gene_taxonomy",
        "rvdb_subject", "rvdb_organism", "rvdb_pident", "rvdb_alnlen", "rvdb_evalue", "rvdb_bitscore", "rvdb_scovhsp",
        "uniref50_viral_hit_count", "uniref50_best", "uniref50_organism", "uniref50_pident", "viroid_pident",
        "inclusion_reasons", "confidence", "likely_host_gene", "complete_genome_pct",
    ]

    # --- Workbook ---
    wb = Workbook()
    wb.remove(wb.active)
    sum_ws = add_sheet(wb, "Summary", sum_header, summary, max_width=120)
    conf_idx = sum_header.index("confidence") + 1
    conf_colors = {"high": "C6EFCE", "medium": "FFEB9C", "low": "F2F2F2"}
    for row in sum_ws.iter_rows(min_row=2, min_col=conf_idx, max_col=conf_idx):
        cell = row[0]
        if cell.value in conf_colors:
            cell.fill = PatternFill("solid", fgColor=conf_colors[cell.value])

    # Overview
    fb, fa = fsum["before_filtering"], fsum["after_filtering"]
    overview = [
        ["sample", a.sample],
        ["pipeline", "rvs (rnaviralSPAdes -> geNomad / DIAMOND / BLASTN -> Bowtie2)"],
        ["raw_read_pairs_fastp", fb["total_reads"] // 2],
        ["clean_read_pairs_fastp", fa["total_reads"] // 2],
        ["fastp_q30_rate_before", fb["q30_rate"]],
        ["fastp_q30_rate_after", fa["q30_rate"]],
        ["fastp_duplication_rate", fastp["duplication"]["rate"]],
        ["spades_contigs", spades_stats["n"]],
        ["spades_total_mb", round(spades_stats["total"] / 1e6, 2)],
        ["spades_n50", spades_stats["n50"]],
        ["spades_longest", spades_stats["max"]],
        ["spades_contigs_ge500bp", spades_stats["ge500"]],
        ["viroid_candidates_150_450bp", viroid_stats["n"]],
        ["large_candidates_ge500bp", large_stats["n"]],
        ["coverage_rows", len(cov)],
        ["rvdb_hit_rows", len(rvdb_rows)],
        ["rvdb_contigs_hit", len(rvdb_best)],
        ["uniref50_hit_rows", len(uniref_rows)],
        ["uniref50_viral_contigs", len(uniref_viral)],
        ["viroid_blastn_hits", len(viroid_rows)],
        ["complete_genomes_hit_rows", len(complete_rows)],
        ["complete_genomes_contigs_hit", len(complete_best)],
        ["recruitment_mapped_reads", recruit_total_reads],
        ["recruitment_refs_with_hits", len(recruit_rows)],
        ["recruitment_top_reference", recruit_rows[0][0] if recruit_rows else ""],
        ["complete_genome_pct", "max %% of a complete reference genome covered by a contig (100%% = full genome)"],
        ["genomad_viral_contigs", len(virus_rows)],
        ["genomad_plasmids", len(plasmid_rows)],
        ["summary_contigs", len(summary)],
        ["criterion_genomad_strong", "virus_score >= %s" % GENOMAD_MIN_SCORE],
        ["criterion_rvdb_strong", "evalue <= %s, bitscore >= %s, pident >= %s%%, alnlen >= %saa, cov >= %s%%" % (RVDB_MIN_EVALUE, RVDB_MIN_BITSCORE, RVDB_MIN_PIDENT, RVDB_MIN_LENGTH, RVDB_MIN_COV)],
        ["criterion_uniref50_viral", "hit to viral UniRef50 cluster (NCBI taxid under Viruses), bitscore >= %s" % UNIREP_MIN_BITSCORE],
        ["criterion_viroid", "viroid BLASTN evalue <= %s" % VIROID_MIN_EVALUE],
        ["criterion_retrotransposon", "RVDB subject description matches retrotransposon/RT/gag-pol/integrase keywords (note: RT/RdRp motif cross-hits possible)"],
        ["likely_host_gene", "yes = RVDB subject matches %s host-gene keywords (filter out to focus on viral candidates)" % (a.host_type or "plant").lower()],
    ]
    add_sheet(wb, "Overview", ["metric", "value"], overview, max_width=95)

    # fastp sheet
    frows = []
    for k in ("total_reads", "total_bases", "q20_rate", "q30_rate", "gc_content", "read1_mean_length", "read2_mean_length"):
        frows.append([k, fb.get(k, ""), fa.get(k, "")])
    frows.append(["passed_filter_reads", "", fastp["filtering_result"]["passed_filter_reads"]])
    for k, v in fastp["filtering_result"].items():
        if k != "passed_filter_reads":
            frows.append([k, "", v])
    frows.append(["duplication_rate", "", fastp["duplication"]["rate"]])
    frows.append(["insert_peak", "", fastp["insert_size"]["peak"]])
    frows.append(["adapter_trimmed_reads", "", fastp["adapter_cutting"]["adapter_trimmed_reads"]])
    add_sheet(wb, "fastp", ["metric", "before_filtering", "after_filtering"], frows)

    add_sheet(wb, "bbduk", ["line"], [[r[0]] for r in bbduk_lines])

    # Assembly: top 200 contigs by length with coverage
    spades_rows = []
    with open(a.spades, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith(">"):
                fields = line[1:].strip().split("_")
                if len(fields) >= 4 and fields[2] == "length":
                    q = "spades_" + line[1:].strip()
                    c = cov.get(q, {})
                    spades_rows.append([q, int(fields[3]), fields[-1] if "cov" in line else "",
                                        c.get("breadth", ""), c.get("depth", ""), c.get("mapq", "")])
    spades_rows.sort(key=lambda r: -r[1])
    add_sheet(wb, "Assembly", ["contig", "length", "spades_cov", "bowtie_breadth_pct", "bowtie_depth", "bowtie_mapq"], spades_rows[:200])

    # geNomad sheets (lean columns)
    vh = ["contig", "length", "topology", "n_genes", "virus_score", "fdr", "n_hallmarks", "taxonomy"]
    vtab = [[r[0], r[1], r[2], r[4], r[6], r[7], r[8], r[10] if len(r) > 10 else ""] for r in virus_rows]
    add_sheet(wb, "geNomad_virus", vh, vtab, max_width=70)
    ph = ["contig", "length", "topology", "n_genes", "plasmid_score", "fdr", "n_hallmarks", "conjugation_genes", "amr_genes"]
    ptab = [[r[0], r[1], r[2], r[3], r[5], r[6], r[7], r[9] if len(r) > 9 else "", r[10] if len(r) > 10 else ""] for r in plasmid_rows]
    add_sheet(wb, "geNomad_plasmid", ph, ptab)
    add_sheet(wb, "geNomad_taxonomy", ["contig", "n_genes_with_taxonomy", "agreement", "taxid", "lineage"], tax_rows, max_width=80)

    # DIAMOND best-hit sheets
    dh = ["contig", "subject", "organism", "pident", "alnlen", "mismatch", "gapopen",
          "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen",
          "qcovhsp", "scovhsp", "qframe"]
    rvdb_rows_best = []
    for q, r in sorted(rvdb_best.items()):
        _acc, _prod, _org = rvdb_info(r[1])
        row = [r[0], _prod or r[1], _org] + list(r[2:])
        rvdb_rows_best.append(row)
    add_sheet(wb, "RVDB_prot_best", dh, rvdb_rows_best, max_width=120)
    uh = ["contig", "subject", "organism", "pident", "alnlen", "mismatch", "gapopen",
          "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen",
          "qcovhsp", "scovhsp", "qframe", "viral"]
    urows = []
    for q in sorted(uniref_best):
        r = uniref_best[q]
        _cl, _pn, _org, _tid, _rid = uniref_info(r[1])
        urow = [r[0], _pn or r[1], _org] + list(r[2:]) + \
               ["yes" if r[1].replace("UniRef50_", "") in viral_uniref else ""]
        urows.append(urow)
    add_sheet(wb, "UniRef50_best", uh, urows, max_width=120)

    # Viroid BLASTN (12 std columns)
    vhits = ["contig", "subject", "pident", "alnlen", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
    add_sheet(wb, "viroid_blastn", vhits, viroid_rows, max_width=50)

    # Complete-genomes BLASTN: best hit per contig, sorted by % of reference genome covered
    cgh = ["contig", "subject", "pident", "alnlen", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen", "qcovhsp", "subject_title", "subject_cov_pct"]
    cgrows = []
    for q, r in sorted(complete_best.items(), key=lambda kv: -subject_cov_pct(kv[1])):
        _acc, _title = complete_info(r[1])
        title = r[15] if len(r) > 15 and r[15] else (_title or r[1])
        cgrows.append(list(r[:15]) + [title, round(subject_cov_pct(r), 2)])
    add_sheet(wb, "Complete_genomes_best", cgh, cgrows, max_width=120)

    # Read recruitment against complete genomes (trace-level fragments; mapped refs only)
    rh = ["reference", "ref_length", "mapped_reads", "covbases", "coverage_pct", "mean_depth", "mean_mapq"]
    add_sheet(wb, "Read_recruitment", rh, recruit_rows, max_width=120)

    # Bowtie2 coverage
    ch = ["contig", "startpos", "endpos", "numreads", "covbases", "coverage_pct", "meandepth", "meanbaseq", "meanmapq"]
    add_sheet(wb, "Coverage", ch, cov_rows[1:], max_width=55)

    # Put Summary first
    wb._sheets.insert(0, wb._sheets.pop(wb.sheetnames.index("Summary")))
    wb.active = 0
    wb.save(a.out)
    print("Wrote %s: %d sheets, %d summary contigs" % (a.out, len(wb.sheetnames), len(summary)))


if __name__ == "__main__":
    main()
