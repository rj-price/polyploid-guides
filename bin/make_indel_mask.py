#!/usr/bin/env python
"""List reference regions to exclude from guide calling in --mode align.

bcftools consensus writes IUPAC ambiguity codes for substitutions, but there is
no ambiguity code for an insertion or deletion. Any indel in the VCF is
therefore invisible in the consensus, and a guide placed over or beside one
would be designed against a sequence that does not exist in every haplotype.
This writes those neighbourhoods out so call_guides.py can skip them.
"""
from __future__ import annotations

import argparse
import gzip


def open_vcf(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--flank", type=int, default=25,
                    help="Bases either side of an indel to mask as well.")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    regions = []
    with open_vcf(args.vcf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            pos, ref, alts = int(f[1]), f[3], f[4].split(",")
            if any(len(a) != len(ref) for a in alts if a not in (".", "*")):
                span = max(len(ref), max((len(a) for a in alts), default=1))
                regions.append((max(1, pos - args.flank), pos + span + args.flank))

    # Merge overlapping regions so the mask file stays short.
    merged = []
    for start, end in sorted(regions):
        if merged and start <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])

    with open(args.out, "w") as fh:
        fh.write("# Regions masked from guide calling because an indel sits here.\n")
        fh.write("# 1-based inclusive start and end, one region per line.\n")
        for start, end in merged:
            fh.write(f"{start} {end}\n")

    print(f"Masked {len(merged)} indel region(s) from guide calling")


if __name__ == "__main__":
    main()
