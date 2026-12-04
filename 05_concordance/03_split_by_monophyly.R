#!/usr/bin/env Rscript
# Split gene trees into (clean) every species monophyletic, collapsed to one tip per species,
# and (conflicting) at least one species not monophyletic, kept unchanged.
# Usage: Rscript 03_split_by_monophyly.R input.trees imap.txt clean.trees conflicting.trees
suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("Expected 4 arguments: input imap clean_out conflicting_out")
trees <- read.tree(args[1])
if (inherits(trees, "phylo")) trees <- list(trees)
imap <- read.table(args[2], header = FALSE, stringsAsFactors = FALSE)
colnames(imap)[1:2] <- c("indiv", "species")
clean <- list(); conflicting <- list()
for (phy in trees) {
  sub <- imap[imap$indiv %in% phy$tip.label, ]
  if (nrow(sub) == 0) next            # no matching tips
  keep <- c(); new_names <- c(); ok <- TRUE
  for (sp in unique(sub$species)) {
    inds <- sub$indiv[sub$species == sp]
    if (length(inds) > 1 && !is.monophyletic(phy, inds)) { ok <- FALSE; break }
    keep <- c(keep, inds[1])          # one representative per species
    new_names[inds[1]] <- sp
  }
  if (ok) {
    pruned <- keep.tip(phy, keep)
    pruned$tip.label <- as.vector(new_names[pruned$tip.label])
    clean[[length(clean) + 1]] <- pruned
  } else {
    conflicting[[length(conflicting) + 1]] <- phy
  }
}
save_trees <- function(x, path) if (length(x)) { class(x) <- "multiPhylo"; write.tree(x, file = path) }
save_trees(clean, args[3]); save_trees(conflicting, args[4])
