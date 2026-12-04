#!/usr/bin/env python3
"""Remove every alignment column that contains at least one gap.

Run inside the directory with the codon alignments. X.fasta -> X.trimmed.fasta
"""
import glob
import multiprocessing
import os
from concurrent.futures import ProcessPoolExecutor

from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment

INPUT_PATTERN = "OG000*fasta"
OUTPUT_SUFFIX = ".trimmed.fasta"
# Use all available CPUs but one
NUM_WORKERS = max(1, multiprocessing.cpu_count() - 1)


def trim_alignment(path):
    try:
        # 1. Read the alignment
        alignment = AlignIO.read(path, "fasta")
        # 2. Indices of columns without any '-'
        keep = [i for i in range(alignment.get_alignment_length())
                if "-" not in alignment[:, i]]
        if not keep:
            print(f"[WARN] {path} would be empty; skipped.")
            return
        # 3. Build the filtered alignment
        records = []
        for record in alignment:
            record.seq = record.seq.__class__("".join(record.seq[i] for i in keep))
            records.append(record)
        # 4. Write the output
        out = path.replace(".fasta", OUTPUT_SUFFIX)
        with open(out, "w") as handle:
            AlignIO.write(MultipleSeqAlignment(records), handle, "fasta")
        return f"[OK] {os.path.basename(path)} -> {len(keep)} columns kept"
    except Exception as error:
        return f"[ERROR] {path}: {error}"


def main():
    files = glob.glob(INPUT_PATTERN)
    print(f"Found {len(files)} files. Using {NUM_WORKERS} workers...")
    with ProcessPoolExecutor(max_workers=NUM_WORKERS) as pool:
        for message in pool.map(trim_alignment, files):
            if message:
                print(message)
    print("--- Done ---")


if __name__ == "__main__":
    main()
