#!/usr/bin/env python3
"""AIC and BIC from PhyloNet logs named Net<h>.log (h = number of reticulations).

k = (2 * taxa - 3) + h * delta
"""
import argparse
import math
import re

LOGL = re.compile(r"Total log probability:\s+(-?\d+\.\d+)")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("logs", nargs="+")
    ap.add_argument("--n-loci", type=int, required=True)
    ap.add_argument("--n-taxa", type=int, required=True)
    ap.add_argument("--delta", type=int, required=True, help="parameters per reticulation")
    args = ap.parse_args()
    print("reticulations\tlog_likelihood\tk\tAIC\tBIC")
    for path in sorted(args.logs):
        h = int(re.search(r"Net(\d+)\.log$", path).group(1))
        with open(path) as handle:
            match = LOGL.search(handle.read())
        if not match:
            continue
        logl = float(match.group(1))
        k = 2 * args.n_taxa - 3 + h * args.delta
        print(f"{h}\t{logl}\t{k}\t{2*k - 2*logl:.3f}\t{k*math.log(args.n_loci) - 2*logl:.3f}")


if __name__ == "__main__":
    main()
