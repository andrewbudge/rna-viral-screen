#!/usr/bin/env python3
"""Extract full FASTA headers for subject IDs present in DIAMOND hit tables."""
import argparse
import gzip
import subprocess


def wanted_ids(path, col=1):
    ids = set()
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.strip():
                ids.add(line.split("\t")[col].strip())
    return ids


def scan_stream(stream, wanted, out_path):
    found = 0
    with open(out_path, "w", encoding="utf-8") as out:
        for line in stream:
            if not line.startswith(">"):
                continue
            header = line[1:].rstrip("\r\n")
            sid = header.split()[0] if header.split() else ""
            if sid in wanted:
                out.write(sid + "\t" + header + "\n")
                found += 1
    return found


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rvdb-hits", required=True)
    ap.add_argument("--uniref-hits", required=True)
    ap.add_argument("--recruit-idxstats", default="")
    ap.add_argument("--rvdb-fasta", default="/home/abudge/Databases/rvdb/prot/U-RVDBv32.0-prot_unique.fasta")
    ap.add_argument("--uniref-fasta", default="/home/abudge/Databases/uniref/uniref50.fasta.gz")
    ap.add_argument("--complete-fasta", default="/home/abudge/Databases/rvdb/nuc/c_rvdb_complete_genomes_blast_db/c_rvdb_v32.1_complete_genomes.fna")
    ap.add_argument("--out-rvdb", required=True)
    ap.add_argument("--out-uniref", required=True)
    ap.add_argument("--out-recruit", default="")
    a = ap.parse_args()

    rvdb_wanted = wanted_ids(a.rvdb_hits)
    if rvdb_wanted:
        if a.rvdb_fasta.endswith(".zst"):
            with subprocess.Popen(["zstd", "-dc", a.rvdb_fasta], stdout=subprocess.PIPE, text=True, bufsize=1 << 20) as p:
                n = scan_stream(p.stdout, rvdb_wanted, a.out_rvdb)
        elif a.rvdb_fasta.endswith(".gz"):
            with gzip.open(a.rvdb_fasta, "rt", encoding="utf-8", errors="replace") as f:
                n = scan_stream(f, rvdb_wanted, a.out_rvdb)
        else:
            with open(a.rvdb_fasta, encoding="utf-8", errors="replace") as f:
                n = scan_stream(f, rvdb_wanted, a.out_rvdb)
        print("RVDB headers: %d/%d found" % (n, len(rvdb_wanted)))

    uniref_wanted = wanted_ids(a.uniref_hits)
    if uniref_wanted:
        with gzip.open(a.uniref_fasta, "rt", encoding="utf-8", errors="replace") as f:
            n = scan_stream(f, uniref_wanted, a.out_uniref)
        print("UniRef50 headers: %d/%d found" % (n, len(uniref_wanted)))

    if a.recruit_idxstats and a.out_recruit:
        # idxstats column 0 is the reference name; keep only refs with mapped reads
        wanted = set()
        with open(a.recruit_idxstats, encoding="utf-8", errors="replace") as f:
            for line in f:
                p = line.rstrip("\r\n").split("\t")
                if len(p) >= 3 and p[0] != "*" and p[2].isdigit() and int(p[2]) > 0:
                    wanted.add(p[0])
        if wanted:
            with open(a.complete_fasta, encoding="utf-8", errors="replace") as f:
                n = scan_stream(f, wanted, a.out_recruit)
            print("Recruitment headers: %d/%d found" % (n, len(wanted)))


if __name__ == "__main__":
    main()
