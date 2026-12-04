# Population structure

**What / why:** genome-wide variation patterns among closely related lineages, without a tree.

1. `filter_biallelic_snps.py IN OUT --exclude-prefix OUTGROUP --min-mac 2`
2. `pca_alignment.py ALIGNMENT PREFIX [--focus A,B] [--kmeans]`: standardised fractional encoding;
   K-means (10 components, k = 2-10, silhouette, seed 42). K-means runs used `--n-value 0`.
