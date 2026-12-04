#!/usr/bin/env Rscript
# BEAST 2 XML for one locus: HKY site model, 5,000,000 iterations.
# Usage: Rscript 01_make_beast_xml.R alignment.fas output.xml
library(babette)
args <- commandArgs(trailingOnly = TRUE)
create_beast2_input_file(args[1], args[2],
                         site_model = create_hky_site_model(),
                         mcmc = create_mcmc(chain_length = 5000000))
