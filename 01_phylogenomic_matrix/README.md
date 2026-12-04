# Phylogenomic matrix

**What it does / why:** builds the codon alignments of single-copy orthologues used by all main analyses.

| Order | Script | Parameters |
|---|---|---|
| 1 | `01_orthofinder.sh` | default search |
| 2 | `02_align_proteins.sh` | `--reorder --auto` |
| 3 | `03_back_translate.py ALN CDS` | prints the codon alignment |
| 4 | `04_remove_gap_columns.py` | removes every column with a gap |
| 5 | `05_filter_alignments.py DIR` | at least 250 bp and all 84 samples (deletes in place) |
| 6 | `06_rename_headers.py -i DIR -m TABLE -o OUT` | gene ID to sample ID |
