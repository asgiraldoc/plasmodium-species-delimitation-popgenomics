#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Rename headers of many FASTA files using:
  (1) pattern overrides found anywhere in the header (Pmal_, Pow222_)
  (2) otherwise, a GeneID -> SpeciesID table (TSV with header: SpeciesID<TAB>GeneID)

Handles .fa/.fas/.fasta and .gz. The new header follows --format (default "{SpeciesID}").
Use --keep-description to keep the original description.
"""

import argparse
import gzip
import os
import re
import sys
import glob

def open_any(path, mode="rt"):
    if path.endswith(".gz"):
        return gzip.open(path, mode=mode, encoding="utf-8")
    return open(path, mode=mode, encoding="utf-8")

def write_wrapped(handle, seq, width=60):
    for i in range(0, len(seq), width):
        handle.write(seq[i:i+width] + "\n")

def load_map(meta_path):
    gene2species = {}
    with open(meta_path, "rt", encoding="utf-8") as fh:
        header = fh.readline()
        if not header:
            sys.exit("ERROR: empty metadata file.")
        cols = header.strip().split()
        if len(cols) < 2 or cols[0].lower() != "speciesid" or cols[1].lower() != "geneid":
            sys.exit("ERROR: metadata header must be: 'SpeciesID<TAB>GeneID'")
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = re.split(r"\s+", line)
            if len(parts) < 2:
                continue
            species, gene = parts[0], parts[1]
            gene2species[gene] = species
    return gene2species, set(gene2species.keys())

# --- Overrides: search the pattern in the WHOLE header (not only the first token) ---
# The GeneID is captured so it can be used in the template (e.g. {GeneID})
OVERRIDE_PATTERNS = [
    (re.compile(r"(Pmal_[A-Za-z0-9_]+)"),   "Pmalariaelike"),
    (re.compile(r"(Pow222_[A-Za-z0-9_]+)"), "Povalewallikeri222"),
]

def apply_overrides(raw_header):
    """
    Search Pmal_... or Pow222_... in the whole header. Returns
    (forced_species, gene, "override"), or (None, None, None).
    """
    for pat, forced_species in OVERRIDE_PATTERNS:
        m = pat.search(raw_header)
        if m:
            return forced_species, m.group(1), "override"
    return None, None, None

def find_gene_by_metadata(raw_header, known_genes):
    """
    Find the GeneID: first token, otherwise any known GeneID that is a
    substring of the header. Returns None if not found.
    """
    token = raw_header.split()[0]
    if token in known_genes:
        return token
    # Substring search (slower but safe)
    for g in known_genes:
        if g in raw_header:
            return g
    return None

def rename_fasta(in_path, out_path, gene2species, known_genes, fmt, keep_desc, fail_on_missing):
    renamed = 0
    missing = 0
    total = 0

    os.makedirs(os.path.dirname(out_path), exist_ok=True)

    with open_any(in_path, "rt") as fin, open_any(out_path, "wt") as fout:
        header = None
        seq_chunks = []

        def flush_record(h, chunks):
            nonlocal renamed, missing, total
            if h is None:
                return
            total += 1
            raw_header = h[1:].strip()

            # 1) Try overrides first (independent of the metadata)
            species, gene, how = apply_overrides(raw_header)

            # 2) Otherwise use the metadata
            if species is None:
                gene = find_gene_by_metadata(raw_header, known_genes)
                if gene is not None:
                    species = gene2species.get(gene)
                    how = "metadata"

            if species is None:
                # Not mapped by override or metadata
                missing += 1
                if fail_on_missing:
                    raise ValueError(f"Could not determine SpeciesID for header: '{raw_header}'")
                new_header = raw_header
            else:
                # Build the new header from the template
                try:
                    new_header = fmt.format(SpeciesID=species, GeneID=(gene or ""), Raw=raw_header)
                except KeyError as e:
                    raise ValueError(f"Invalid key in --format: {e}")
                renamed += 1

            # Keep the original description?
            if keep_desc:
                parts = raw_header.split(maxsplit=1)
                desc = parts[1] if len(parts) > 1 else ""
                if desc:
                    new_header = f"{new_header} {desc}"

            fout.write(">" + new_header + "\n")
            seq = "".join(chunks).replace("\n", "")
            write_wrapped(fout, seq, width=60)

        for line in fin:
            if line.startswith(">"):
                flush_record(header, seq_chunks)
                header = line.rstrip("\n")
                seq_chunks = []
            else:
                seq_chunks.append(line.strip())

        flush_record(header, seq_chunks)

    return total, renamed, missing

def main():
    ap = argparse.ArgumentParser(description="Rename multi-FASTA headers using overrides (Pmal_/Pow222_) and a GeneID->SpeciesID table.")
    ap.add_argument("-i", "--indir", required=True, help="Input directory.")
    ap.add_argument("-m", "--metadata", required=True, help="TSV file with columns: SpeciesID<TAB>GeneID.")
    ap.add_argument("-o", "--outdir", required=True, help="Output directory.")
    ap.add_argument("-p", "--pattern", default="*.fa*",
                    help="Input glob pattern. Default '*.fa*'.")
    ap.add_argument("--format", default="{SpeciesID}",
                    help="New header template. Keys: {SpeciesID}, {GeneID}, {Raw}.")
    ap.add_argument("--keep-description", action="store_true",
                    help="Keep the original header description.")
    ap.add_argument("--fail-on-missing", action="store_true",
                    help="Fail if SpeciesID cannot be determined.")
    args = ap.parse_args()

    gene2species, known_genes = load_map(args.metadata)

    files = sorted(glob.glob(os.path.join(args.indir, args.pattern)))
    if not files:
        sys.exit(f"No files match pattern {args.pattern} in {args.indir}")

    grand_total = grand_renamed = grand_missing = 0

    for fp in files:
        rel = os.path.relpath(fp, args.indir)
        out_path = os.path.join(args.outdir, rel)
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        try:
            total, renamed, missing = rename_fasta(
                fp, out_path, gene2species, known_genes,
                fmt=args.format,
                keep_desc=args.keep_description,
                fail_on_missing=args.fail_on_missing
            )
            grand_total += total
            grand_renamed += renamed
            grand_missing += missing
            print(f"[OK] {rel}: total={total}, renamed={renamed}, unmapped={missing}")
        except Exception as e:
            print(f"[ERROR] {rel}: {e}", file=sys.stderr)

    print("\nSummary:")
    print(f"  Files processed     : {len(files)}")
    print(f"  Total sequences     : {grand_total}")
    print(f"  Renamed             : {grand_renamed}")
    print(f"  Unmapped            : {grand_missing}")

if __name__ == "__main__":
    main()