#!/usr/bin/env python3
"""Parse a samplesheet TSV into parallel sample/read path lists.

Required header columns: sample_name, raw_fwd_reads, raw_rev_reads
Writes sample_names.txt, fwd_reads.txt, rev_reads.txt (one value per line)
to the current working directory.
"""
import csv
import sys

REQUIRED = ["sample_name", "raw_fwd_reads", "raw_rev_reads"]


def main():
    if len(sys.argv) != 2:
        sys.exit("usage: parse_samplesheet.py <samplesheet.tsv>")
    path = sys.argv[1]
    names, fwd, rev = [], [], []
    with open(path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames or []
        missing = [c for c in REQUIRED if c not in fields]
        if missing:
            sys.exit("samplesheet missing required columns: %s (found: %s)" % (", ".join(missing), ", ".join(fields)))
        for lineno, row in enumerate(reader, start=2):
            values = [(row.get(c) or "").strip() for c in REQUIRED]
            if not any(values):
                continue
            if not all(values):
                sys.exit("samplesheet line %d has empty required field(s): %s" % (lineno, row))
            names.append(values[0])
            fwd.append(values[1])
            rev.append(values[2])
    if not names:
        sys.exit("samplesheet contains no sample rows")
    for fname, vals in (("sample_names.txt", names), ("fwd_reads.txt", fwd), ("rev_reads.txt", rev)):
        with open(fname, "w", encoding="utf-8") as out:
            out.write("\n".join(vals) + "\n")
    print("Parsed %d sample(s) from %s" % (len(names), path))


if __name__ == "__main__":
    main()
