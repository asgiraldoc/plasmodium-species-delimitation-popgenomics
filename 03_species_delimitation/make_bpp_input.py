#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Build (1) a multi-locus PHYLIP/PAML file for BPP with "species^IndID" headers and
(2) an Imap file, from one FASTA per locus. Taxa may be missing from some loci.
Species are assigned with --mapping_tsv, or each tip is its own species (--no_collapse).
"""

import argparse, re, sys
from pathlib import Path
from collections import defaultdict, OrderedDict

AA_ALPHABET = set("ACDEFGHIKLMNPQRSTVWYBXZJUO-?*")  # permissive
NT_ALPHABET = set("ACGTNRYKMSWBDHV-?")

def parse_args():
    ap = argparse.ArgumentParser(
        description="Build a multi-locus PHYLIP/PAML file and an Imap for BPP."
    )
    ap.add_argument("--in_dir", required=True, help="Directory with one FASTA per locus")
    ap.add_argument("--out_seqfile", required=True, help="Output multi-locus PHYLIP/PAML")
    ap.add_argument("--out_imap", required=True, help="Output Imap (IndID <tab> species)")
    ap.add_argument("--alphabet", choices=["aa", "nt"], default="aa",
                    help="Data type (basic checks)")
    ap.add_argument("--min_per_locus", type=int, default=2,
                    help="Skip loci with fewer sequences (default=2)")
    ap.add_argument("--name_regex", default=r"^(\S+)",
                    help="Regex extracting the label from the FASTA header (group 1)")
    ap.add_argument("--mapping_tsv", default=None,
                    help="TSV: raw_label<tab>species")
    ap.add_argument("--skip_bad_loci", action="store_true",
                    help="Skip (do not abort on) loci with unequal lengths")
    ap.add_argument("--species_list_out", default=None,
                    help="Write the species list (for species&tree)")
    # --- Option ---
    ap.add_argument("--no_collapse", action="store_true",
                    help="Do not collapse tips (IndID == species).")
    return ap.parse_args()

def read_fasta(path):
    """Read FASTA. Returns a list of (header, seq)."""
    out = []
    header = None
    seq_chunks = []
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip():
                continue
            if line.startswith(">"):
                if header is not None:
                    out.append((header, "".join(seq_chunks).replace(" ", "").replace("\t", "")))
                header = line[1:].strip()
                seq_chunks = []
            else:
                seq_chunks.append(line.strip())
        if header is not None:
            out.append((header, "".join(seq_chunks).replace(" ", "").replace("\t", "")))
    return out

def sanitize_label(s):
    """Clean the label: drop common suffixes and problematic characters."""
    s = re.split(r"[|\s]", s)[0]  # up to the first space or |
    s = s.replace(".faa", "").replace(".fa", "").replace(".fasta", "")
    s = s.replace("/", "_").replace(":", "_").replace(";", "_").replace(",", "_")
    s = re.sub(r"[^A-Za-z0-9_.-]", "_", s) # . and - are also allowed
    return s

def load_mapping(path_tsv):
    m = {}
    with open(path_tsv, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            toks = re.split(r"\s+", line.strip())
            if len(toks) < 2:
                continue
            m[toks[0]] = toks[1]
    return m

def alphabet_ok(seq, alphabet):
    s = set(seq.upper())
    return s <= (AA_ALPHABET if alphabet == "aa" else NT_ALPHABET)

def main():
    args = parse_args()
    in_dir = Path(args.in_dir)
    files = sorted([p for p in in_dir.glob("*") if p.suffix.lower() in (".fa",".faa",".fasta",".fas")])
    if not files:
        sys.exit(f"[ERROR] No FASTA/FAA files found in {in_dir}")

    # Load the explicit mapping if given
    explicit_map = load_mapping(args.mapping_tsv) if args.mapping_tsv else {}

    # Accumulators
    imap = OrderedDict()   # IndID -> species
    species_set = set()
    loci_kept = 0
    loci_skipped_too_few = 0
    loci_skipped_badlen = 0

    with open(args.out_seqfile, "w", encoding="utf-8") as outseq:
        for locus_idx, fasta in enumerate(files, 1):
            records = read_fasta(fasta)
            if not records:
                continue

            # Parse and map
            entries = []
            lengths = set()
            for h, seq in records:
                m = re.search(args.name_regex, h)
                if not m:
                    print(f"[WARN] Could not extract a label from: {h}", file=sys.stderr)
                    continue
                
                # raw0 is the sanitised label, used as IndID
                raw0 = sanitize_label(m.group(1))
                if raw0 == "":
                    continue
                
                # --- Species assignment ---
                species = None
                if raw0 in explicit_map:
                    # 1. The explicit mapping always wins
                    species = explicit_map[raw0]
                elif args.no_collapse:
                    # 2. With --no_collapse, species is the label itself
                    species = raw0
                else:
                    # 3. No implicit collapsing rules
                    sys.exit(f"[ERROR] '{raw0}' is not in --mapping_tsv (or use --no_collapse)")
                
                species_set.add(species)
                
                # IndID is always the raw label
                # Imap maps IndID -> species
                indid = raw0
                if indid not in imap:
                    imap[indid] = species
                elif imap[indid] != species:
                     # Warn if one IndID maps to different species
                     # (e.g. an error in --mapping_tsv)
                     print(f"[WARN] Mapping conflict for IndID '{indid}': '{imap[indid]}' vs '{species}'. "
                           f"Keeping the first ('{imap[indid]}').", file=sys.stderr)
                     # Keep the first assignment for consistency
                     species = imap[indid]

                seqU = seq.upper()
                if not alphabet_ok(seqU, args.alphabet):
                    print(f"[WARN] Characters outside the {args.alphabet} alphabet in {raw0} (locus {fasta.name})", file=sys.stderr)
                
                entries.append( (species, indid, seqU) )
                lengths.add(len(seqU))

            # Locus checks
            entries = [(sp,iid,seq) for (sp,iid,seq) in entries if len(seq)>0]
            if len(entries) < args.min_per_locus:
                loci_skipped_too_few += 1
                continue
            if len(lengths) != 1:
                msg = f"[WARN] Locus {fasta.name} skipped: multiple lengths {sorted(lengths)}"
                if args.skip_bad_loci:
                    print(msg, file=sys.stderr)
                    loci_skipped_badlen += 1
                    continue
                else:
                    sys.exit(msg)

            # Write this locus block
            nseq = len(entries)
            nsites = lengths.pop()
            outseq.write(f"{nseq} {nsites}\n")
            # Format: species^IndID
            for sp, iid, s in entries:
                outseq.write(f"{sp}^{iid}  {s}\n")
            loci_kept += 1

    # Write the Imap
    with open(args.out_imap, "w", encoding="utf-8") as f:
        for indid, sp in imap.items():
            f.write(f"{indid}\t{sp}\n")

    # Species list (for species&tree)
    if args.species_list_out:
        with open(args.species_list_out, "w", encoding="utf-8") as f:
            for sp in sorted(species_set):
                f.write(sp + "\n")

    # Report
    total = len(files)
    print(f"[OK] Wrote: {args.out_seqfile}")
    print(f"[OK] Wrote: {args.out_imap}")
    if args.species_list_out:
        print(f"[OK] Wrote: {args.species_list_out}")
    print(f"[INFO] Total loci: {total} | used: {loci_kept} | skipped (<{args.min_per_locus} seqs): {loci_skipped_too_few} | skipped (unequal length): {loci_skipped_badlen}")
    print(f"[INFO] Species detected: {len(species_set)}")
    print(f"[INFO] Unique individuals: {len(imap)} (IDs in Imap)")
    if args.no_collapse:
        print("[INFO] --no_collapse set: species == individual.")
    elif explicit_map:
        print("[INFO] Using the --mapping_tsv mapping.")
    else:
        print("[INFO] No mapping used.")
    print("[NOTE] In the BPP control file, the per-species counts must be the MAXIMUM number of individuals per species across the dataset.")
    
if __name__ == "__main__":
    main()