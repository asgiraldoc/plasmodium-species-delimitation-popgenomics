#!/usr/bin/env python3
"""Keep biallelic A/C/G/T sites with a minimum minor-allele count."""
import argparse

from Bio import AlignIO, SeqIO
from Bio.Align import MultipleSeqAlignment
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input")
    ap.add_argument("output")
    ap.add_argument("--exclude-prefix", help="drop sequences (e.g. outgroup) with this ID prefix")
    ap.add_argument("--min-mac", type=int, default=2)
    args = ap.parse_args()
    records = [r for r in SeqIO.parse(args.input, "fasta")
               if not (args.exclude_prefix and r.id.startswith(args.exclude_prefix))]
    alignment = MultipleSeqAlignment(records)
    keep = []
    for i in range(alignment.get_alignment_length()):
        column = alignment[:, i].upper()
        alleles = set(column) & set("ACGT")
        if len(alleles) == 2 and min(column.count(a) for a in alleles) >= args.min_mac:
            keep.append(i)
    SeqIO.write([SeqRecord(Seq("".join(r.seq[i] for i in keep)), id=r.id, description="")
                 for r in alignment], args.output, "fasta")
    print(f"{len(records)} sequences, {len(keep)} sites kept")


if __name__ == "__main__":
    main()
