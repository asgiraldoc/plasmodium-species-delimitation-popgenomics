# Species delimitation

**What it does / why:** delimits species with a tree-based method (mPTP) and a multispecies-coalescent method (BPP).

1. `run_mptp.sh multi|single TREE_DIR OUT_DIR`: 50,000,000 MCMC steps, burn-in 5,000,000,
   sampling every 10,000, seed 420, `minbr` estimated per locus minus 1e-4.
   Set `OUTGROUP` to root and crop (the clade-level single-threshold runs used an outgroup).
2. `make_bpp_input.py --in_dir DIR --out_seqfile F --out_imap F --alphabet nt --mapping_tsv MAP`
3. `bpp --cfile bpp_A10_template.ctl` after filling the placeholders.

## Gene flow (BPP, analysis A00)

- `bpp_MSCi_template.ctl`: introgression model, strict clock, `phiprior 1 99`.
- `bpp_MSCm_template.ctl`: migration model, `wprior 2 200`.
