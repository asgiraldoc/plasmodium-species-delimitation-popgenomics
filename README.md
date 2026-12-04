# Genomic approaches to species delimitation in *Plasmodium*

Code for a study of species delimitation, and of the species problem, in *Plasmodium*.
The main analysis uses 84 samples; the same logic is also applied clade by clade.

## Workflow

```mermaid
flowchart TD
    A[Proteomes, 84 samples] --> B[OrthoFinder: single-copy orthologues]
    B --> C[MAFFT protein alignments]
    C --> D[Back-translation to codons]
    D --> E[Gap-column removal and locus filtering]
    E --> F[IQ-TREE 2 gene trees]
    F --> G[Weighted ASTRAL species tree]
    F --> H[mPTP]
    E --> I[BPP input and species delimitation]
```

| Folder | Content |
|---|---|
| `01_phylogenomic_matrix` | Orthologues, codon alignments, filtering |
| `02_gene_and_species_trees` | Gene trees, species tree |
| `03_species_delimitation` | mPTP, BPP delimitation and gene-flow templates |
| `04_population_structure` | SNP filtering, PCA, K-means |
| `05_concordance` | Concordance factors, RF, monophyly, polytomy tests |
| `06_species_networks` | BEAST 2 gene trees, PhyloNet |
| `07_selection` | HyPhy SLAC and MSS |
| `08_mitochondrial` | Mitochondrial trees |
| `09_locus_rarefaction` | Species-tree stability with fewer loci |

The main pipeline (01-03) was run on all 84 samples and also by clade
(*Laverania*, rodent parasites, *P. malariae*/*P. ovale*, *P. vivax* and relatives).
Parameters are in each module README.

## Samples

84 genomes, listed in [config/samples.tsv](config/samples.tsv).

## Software versions

Versions used in the analyses.

| Software | Version |
|---|---|
| OrthoFinder | 2.5.5 |
| MAFFT | 7.526 |
| IQ-TREE | 2.3.3 |
| ASTER (`wastral`) | 1.19.3.7 / 1.23 |
| mPTP | 0.2.5 |
| BPP | 4.8.4 |
| Python | 3.12.3 |
| Biopython | 1.83 |
| HyPhy | 2.5.64 / 2.5.97 |
| BEAST 2 | 2.6.7 |
| PhyKIT | 2.1.2 |
| ETE3 | 3.1.3 |
| DendroPy | 5.0.1 |
| scikit-learn | 1.5.0 |
| NumPy / pandas / matplotlib | 2.3.4 / 2.2.3 / 3.9.1 |

GNU parallel, R, ape, babette and PhyloNet are also required.

## References

- OrthoFinder: Emms & Kelly (2019) *Genome Biology* 20:238. https://doi.org/10.1186/s13059-019-1832-y
- MAFFT: Katoh & Standley (2013) *Mol Biol Evol* 30:772-780. https://doi.org/10.1093/molbev/mst010
- IQ-TREE 2: Minh et al. (2020) *Mol Biol Evol* 37:1530-1534. https://doi.org/10.1093/molbev/msaa015
- ModelFinder: Kalyaanamoorthy et al. (2017) *Nat Methods* 14:587-589. https://doi.org/10.1038/nmeth.4285
- UFBoot2: Hoang et al. (2018) *Mol Biol Evol* 35:518-522. https://doi.org/10.1093/molbev/msx281
- Weighted ASTRAL: Zhang & Mirarab (2022) *Mol Biol Evol* 39:msac215. https://doi.org/10.1093/molbev/msac215
- mPTP: Kapli et al. (2017) *Bioinformatics* 33:1630-1638. https://doi.org/10.1093/bioinformatics/btx025
- BPP: Flouri et al. (2018) *Mol Biol Evol* 35:2585-2593. https://doi.org/10.1093/molbev/msy147
- Biopython: Cock et al. (2009) *Bioinformatics* 25:1422-1423. https://doi.org/10.1093/bioinformatics/btp163
- BPP with introgression: Flouri et al. (2020) *Mol Biol Evol* 37:1211-1223. https://doi.org/10.1093/molbev/msz296
- Concordance factors: Minh et al. (2020) *Mol Biol Evol* 37:2727-2733. https://doi.org/10.1093/molbev/msaa106
- PhyKIT: Steenwyk et al. (2021) *Bioinformatics* 37:2325-2331. https://doi.org/10.1093/bioinformatics/btab096
- PhyloNet: Than et al. (2008) *BMC Bioinformatics* 9:322. https://doi.org/10.1186/1471-2105-9-322; Wen et al. (2018) *Syst Biol* 67:735-740. https://doi.org/10.1093/sysbio/syy015
- BEAST 2.5: Bouckaert et al. (2019) *PLOS Comput Biol* 15:e1006650. https://doi.org/10.1371/journal.pcbi.1006650
- babette: Bilderbeek & Etienne (2018) *Methods Ecol Evol* 9:2034-2040. https://doi.org/10.1111/2041-210x.13032
- ape: Paradis & Schliep (2019) *Bioinformatics* 35:526-528. https://doi.org/10.1093/bioinformatics/bty633
- ETE3: Huerta-Cepas et al. (2016) *Mol Biol Evol* 33:1635-1638. https://doi.org/10.1093/molbev/msw046
- DendroPy: Sukumaran & Holder (2010) *Bioinformatics* 26:1569-1571. https://doi.org/10.1093/bioinformatics/btq228
- HyPhy: Kosakovsky Pond et al. (2020) *Mol Biol Evol* 37:295-299. https://doi.org/10.1093/molbev/msz197
- SLAC: Kosakovsky Pond & Frost (2005) *Mol Biol Evol* 22:1208-1222. https://doi.org/10.1093/molbev/msi105
