# Species networks

**What / why:** tests for reticulation (gene flow) within clades.

1. `01_make_beast_xml.R` (HKY, 5,000,000 iterations)
2. `02_run_beast_gene_trees.sh` (TreeAnnotator burn-in 10%)
3. `03_make_phylonet_input.sh`, then run PhyloNet: `java -jar PhyloNet.jar FILE.nex`
4. `04_network_aic_bic.py` to compare numbers of reticulations
