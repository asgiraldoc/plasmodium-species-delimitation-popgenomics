# Gene trees and species tree

**What it does / why:** one ML tree per locus, then a summary species tree used as reference and guide tree.

1. `01_gene_trees.sh`: IQ-TREE 2, `-m MFP -bb 1000 -alrt 1000 -bnni -seed 12345`, 2 threads, 16 jobs.
   A sensitivity run used `-m MFP+LM`.
2. `02_species_tree.sh [IMAP]`: weighted ASTRAL, by sample and optionally by species.
