#!/usr/bin/env python3
"""Extract and parse FASTA headers for subject IDs present in DIAMOND/BLASTN hit tables.

Produces tab-separated columns (not raw blobs):
  RVDB / recruit :  sseqid  acc  product  organism
  UniRef50       :  sseqid  cluster  protein_name  organism  taxid  repid

DIAMOND sseqid = first whitespace-delimited token of the FASTA header;
the lookup therefore matches against that truncated form (not the full
line).  When the DB uses pipe-delimited accessions (e.g. RVDB-prot) the
sseqid may end mid-pipeline-token; the regex below tolerates partial
matches for acc/product/organism.
"""
import argparse
import gzip
import re
import subprocess


# ---------- header parsers ------------------------------------------------ #

# RVDB-prot example:
#   acc|GENBANK|AYD68779.1|GENBANK|MH171300|non-structural polyprotein [Marine RNA virus BC-4]
_RVDB_RE = re.compile(
    r"(?:acc\|GENBANK\|(.*?)\|)?(?:GENBANK\|(.*?)\|)?"  # protein acc | nt acc
    r"(.*?)\s*\[([^\]]+)\]"                             # product        | organism
)

# UniRef50 example:
#   UniRef50_UPI00291D2A0D Uncharacterized protein n=1 Tax=Vitis vinifera TaxID=29760 RepID=...
_UNIREF_NAME_RE = re.compile(r"^UniRef\d+_\S+\s+(.*?)(?:\s+n=\d|\s+Tax=)")
_UNIREF_TAX_RE = re.compile(r"\bTax=(.+?)(?:\s+TaxID=|\s+RepID=|$)")
_UNIREF_TAXID_RE = re.compile(r"\bTaxID=(\d+)")
_UNIREF_REPID_RE = re.compile(r"\bRepID=(\S+)")


def parse_rvdb_header(header):
    """Return (acc, product, organism) from an RVDB-prot header line."""
    m = _RVDB_RE.search(header)
    if m:
        return (m.group(1) or "", m.group(3).strip(), m.group(4).strip())
    # Fallback: grab text in brackets as organism, rest as product
    org_m = re.search(r"\[([^\]]+)\]", header)
    organism = org_m.group(1).strip() if org_m else ""
    product = header[: org_m.start()].strip() if org_m else header.strip()
    return ("", product, organism)


def parse_uniref_header(header):
    """Return (cluster, protein_name, organism, taxid, repid) from a UniRef header."""
    cluster = header.split()[0] if header.split() else ""
    nm = _UNIREF_NAME_RE.search(header)
    protein_name = nm.group(1).strip() if nm else ""
    tm = _UNIREF_TAX_RE.search(header)
    organism = tm.group(1).strip() if tm else ""
    tidm = _UNIREF_TAXID_RE.search(header)
    taxid = tidm.group(1) if tidm else ""
    ridm = _UNIREF_REPID_RE.search(header)
    repid = ridm.group(1) if ridm else ""
    return (cluster, protein_name, organism, taxid, repid)


def parse_recruit_header(header):
    """Return (acc, title) from a complete-genomes FASTA header.

    These vary by source (GenBank/RefSeq); best effort splits on the first
    pipe or bracket.
    """
    # Pipe-delimited (GenBank style): ACC|GB|...|description [organism]
    pm = re.match(r"(\S+?)\|", header)
    if pm:
        acc = pm.group(1)
        rest = header[pm.end():]
        om = re.search(r"\[([^\]]+)\]", rest)
        organism = om.group(1).strip() if om else ""
        desc = rest[: om.start()].strip() if om else rest.strip()
        return (acc, "%s %s" % (desc, organism).strip())
    # Bracket-only
    om = re.search(r"\[([^\]]+)\]", header)
    if om:
        organism = om.group(1).strip()
        desc = header[: om.start()].strip()
        return ("", "%s (%s)" % (desc, organism))
    return ("", header.strip())


# ---------- stream scanner ------------------------------------------------ #

def wanted_ids(path, col=1):
    ids = set()
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.strip():
                ids.add(line.split("\t")[col].strip())
    return ids


def scan_stream(stream, wanted, out_path, parser):
    found = 0
    with open(out_path, "w", encoding="utf-8") as out:
        for line in stream:
            if not line.startswith(">"):
                continue
            header = line[1:].rstrip("\r\n")
            sid = header.split()[0] if header.split() else ""
            if sid in wanted:
                cols = parser(header)
                out.write(sid + "\t" + "\t".join(cols) + "\n")
                found += 1
    return found


# ---------- main ---------------------------------------------------------- #

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rvdb-hits", required=True)
    ap.add_argument("--uniref-hits", required=True)
    ap.add_argument("--recruit-idxstats", default="")
    ap.add_argument("--rvdb-fasta", required=True)
    ap.add_argument("--uniref-fasta", required=True)
    ap.add_argument("--complete-fasta", required=True)
    ap.add_argument("--out-rvdb", required=True)
    ap.add_argument("--out-uniref", required=True)
    ap.add_argument("--out-recruit", default="")
    a = ap.parse_args()

    # --- RVDB-prot --------------------------------------------------------
    rvdb_wanted = wanted_ids(a.rvdb_hits)
    if rvdb_wanted:
        def open_fasta(p):
            if p.endswith(".zst"):
                proc = subprocess.Popen(
                    ["zstd", "-dc", p],
                    stdout=subprocess.PIPE, text=True, bufsize=1 << 20,
                )
                return proc.stdout, proc
            if p.endswith(".gz"):
                return gzip.open(p, "rt", encoding="utf-8", errors="replace"), None
            return open(p, encoding="utf-8", errors="replace"), None

        fh, proc = open_fasta(a.rvdb_fasta)
        try:
            n = scan_stream(fh, rvdb_wanted, a.out_rvdb, parse_rvdb_header)
        finally:
            fh.close()
            if proc:
                proc.wait()
        print("RVDB headers: %d/%d found" % (n, len(rvdb_wanted)))

    # --- UniRef50 ---------------------------------------------------------
    uniref_wanted = wanted_ids(a.uniref_hits)
    if uniref_wanted:
        with gzip.open(a.uniref_fasta, "rt", encoding="utf-8", errors="replace") as f:
            n = scan_stream(f, uniref_wanted, a.out_uniref, parse_uniref_header)
        print("UniRef50 headers: %d/%d found" % (n, len(uniref_wanted)))

    # --- Recruitment (complete genomes) -----------------------------------
    if a.recruit_idxstats and a.out_recruit:
        wanted = set()
        with open(a.recruit_idxstats, encoding="utf-8", errors="replace") as f:
            for line in f:
                p = line.rstrip("\r\n").split("\t")
                if len(p) >= 3 and p[0] != "*" and p[2].isdigit() and int(p[2]) > 0:
                    wanted.add(p[0])
        if wanted:
            with open(a.complete_fasta, encoding="utf-8", errors="replace") as f:
                n = scan_stream(f, wanted, a.out_recruit, parse_recruit_header)
            print("Recruitment headers: %d/%d found" % (n, len(wanted)))


if __name__ == "__main__":
    main()
