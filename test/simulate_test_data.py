#!/usr/bin/env python
"""Build a small simulated dataset with a known answer.

Two loci are produced:

  SIM1  a clean autotetraploid locus. Four haplotypes at dosage 1:1:1:1
        (0.25 each) differing by three SNPs and one 3 bp deletion. There is a
        long stretch with no variation at all, so the pipeline must find guides
        there and must NOT find any spanning the known variable sites.

  SIM2  the dropout case. The same locus, but one haplotype is missing
        entirely and the remaining three sit at 0.5 / 0.25 / 0.25, which is
        what a failed primer site looks like. The pipeline must report three
        haplotypes, flag the sample, and mark its guides low confidence.

Known truth is written to test/expected_truth.json so the end-to-end test can
assert against it rather than against a snapshot.
"""
from __future__ import annotations

import argparse
import gzip
import json
import random
from pathlib import Path

# A fixed backbone. Positions are 0-based into this string.
BACKBONE = (
    "ATGGCTAGCTTACCGGATCAAGTTCCATGGACTAGCATCGGATCCATTGACCAAGGTTCATGCAACGTAGC"
    "TTGACCATGGTCGAATTCCGGATCAAGCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCGGGTACCGA"
    "GCTCGAATTCACTGGCCGTCGTTTTACAACGTCGTGACTGGGAAAACCCTGGCGTTACCCAACTTAATCGC"
    "CTTGCAGCACATCCCCCTTTCGCCAGCTGGCGTAATAGCGAAGAGGCCCGCACCGATCGCCCTTCCCAACA"
    "GTTGCGCAGCCTGAATGGCGAATGGCGCCTGATGCGGTATTTTCTCCTTACGCATCTGTGCGGTATTTCAC"
    "ACCGCATATGGTGCACTCTCAGTACAATCTGCTCTGATGCCGCATAGTTAAGCCAGCCCCGACACCCGCCA"
)

FORWARD_PRIMER = "ACACTGACGACATGGTTCTACA"
REVERSE_PRIMER = "TACGGTAGCAGAGACTTGGTCT"

# The backbone is 426 bp. SNPs sit in the second half, well clear of the primer
# sites, so positions 0-299 stay invariant and must yield guides.
SNPS = {
    "hap2": [(300, "A"), (340, "G")],
    "hap3": [(300, "A"), (380, "C")],
    "hap4": [(340, "G")],
}
DELETION = ("hap4", 400, 3)  # hap4 carries a 3 bp deletion at position 400

QUALITY = "I"  # Phred 40 throughout; denoising, not quality, is what we test


def build_haplotypes() -> dict[str, str]:
    # Guard against a substitution that replaces a base with itself: that would
    # silently produce two identical haplotypes and a test that proves nothing.
    for name, subs in SNPS.items():
        for pos, base in subs:
            if BACKBONE[pos] == base:
                raise SystemExit(
                    f"Test data is broken: {name} substitutes {base} at position "
                    f"{pos}, but the backbone already has {base} there.")

    haps = {"hap1": BACKBONE}
    for name in ("hap2", "hap3", "hap4"):
        seq = list(BACKBONE)
        for pos, base in SNPS[name]:
            seq[pos] = base
        haps[name] = "".join(seq)
    name, pos, length = DELETION
    haps[name] = haps[name][:pos] + haps[name][pos + length:]
    return haps


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def amplicon(seq: str) -> str:
    """A real PCR product reads: forward primer, template, then the reverse
    complement of the reverse primer. Build it that way so the primers in
    config.test.yaml are written exactly as they would be ordered."""
    return FORWARD_PRIMER + seq + revcomp(REVERSE_PRIMER)


def mutate(seq: str, rate: float, rng: random.Random) -> str:
    if rate <= 0:
        return seq
    out = []
    for ch in seq:
        if rng.random() < rate:
            out.append(rng.choice([b for b in "ACGT" if b != ch]))
        else:
            out.append(ch)
    return "".join(out)


def write_pair(outdir: Path, sample: str, reads: list[str], rng: random.Random,
               read_len: int = 301, error_rate: float = 0.001) -> None:
    r1_path = outdir / f"{sample}_R1_001.fastq.gz"
    r2_path = outdir / f"{sample}_R2_001.fastq.gz"
    with gzip.open(r1_path, "wt") as r1, gzip.open(r2_path, "wt") as r2:
        for i, amp in enumerate(reads):
            amp_e = mutate(amp, error_rate, rng)
            fwd = amp_e[:read_len]
            rev = revcomp(amp_e)[:read_len]
            name = f"SIM:1:FC:1:1:{i}:{i}"
            r1.write(f"@{name} 1:N:0:1\n{fwd}\n+\n{QUALITY * len(fwd)}\n")
            r2.write(f"@{name} 2:N:0:1\n{rev}\n+\n{QUALITY * len(rev)}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", default="test/data")
    ap.add_argument("--depth", type=int, default=4000,
                    help="Read pairs per sample.")
    ap.add_argument("--error-rate", type=float, default=0.001)
    ap.add_argument("--seed", type=int, default=1409)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    haps = build_haplotypes()

    # SIM1: a clean 1:1:1:1 autotetraploid.
    clean_mix = {"hap1": 0.25, "hap2": 0.25, "hap3": 0.25, "hap4": 0.25}
    # SIM2: hap4 has dropped out; hap1 is duplex, hap2 and hap3 simplex.
    dropout_mix = {"hap1": 0.50, "hap2": 0.25, "hap3": 0.25}

    truth = {
        "loci": {},
        "forward_primer": FORWARD_PRIMER,
        "reverse_primer": REVERSE_PRIMER,
    }

    for sample, mix in (("SIM1", clean_mix), ("SIM2", dropout_mix)):
        reads = []
        for name, frac in mix.items():
            n = int(round(args.depth * frac))
            reads.extend([amplicon(haps[name])] * n)
        rng.shuffle(reads)
        write_pair(outdir, sample, reads, rng, error_rate=args.error_rate)
        truth["loci"][sample] = {
            "n_haplotypes_expected": len(mix),
            "frequencies": {k: round(v, 4) for k, v in mix.items()},
            "haplotype_sequences": {k: haps[k] for k in mix},
            "is_dropout_case": sample == "SIM2",
            "read_pairs": args.depth,
        }

    truth["variable_positions_in_hap1_coords"] = sorted(
        {p for v in SNPS.values() for p, _ in v} | {DELETION[1]})

    with open(Path(args.outdir).parent / "expected_truth.json", "w") as fh:
        json.dump(truth, fh, indent=2)

    print(f"Wrote simulated data to {outdir}/")
    for sample in ("SIM1", "SIM2"):
        print(f"  {sample}_R1_001.fastq.gz / {sample}_R2_001.fastq.gz")
    print(f"Truth written to {Path(args.outdir).parent / 'expected_truth.json'}")


if __name__ == "__main__":
    main()
