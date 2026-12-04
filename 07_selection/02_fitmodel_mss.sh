#!/usr/bin/env bash
# HyPhy FitModel with the multiclass synonymous substitution (MSS) model.
# FITMODEL_BF: path to FitModel.bf from the hyphy-analyses repository.
set -euo pipefail
: "${FITMODEL_BF:?set FITMODEL_BF}"
export FITMODEL_BF
mkdir -p mss_results
ls OG*.contree | parallel -j "${JOBS:-30}" --joblog mss_results/parallel.log \
  'hyphy "$FITMODEL_BF" --alignment {.} --tree {} --model MSS --mss-type SynREVCodon --output mss_results/{/.}_fit.json > mss_results/{/.}.log 2>&1'
