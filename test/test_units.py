#!/usr/bin/env python
"""Unit tests for the parts that generalise beyond one ploidy and one nuclease.

The end-to-end test in run_test.sh exercises the tetraploid SpCas9 path on
simulated reads. These cover what that path cannot reach: other ploidies, other
PAM motifs, and the 5'-PAM geometry of Cas12a. No pytest dependency, so it runs
anywhere the pipeline runs.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "bin"))

import call_guides  # noqa: E402
from common import (default_dosage_tolerance, default_min_haplotype_freq,  # noqa: E402
                    dosage_classes, iupac_match, nearest_dosage,
                    resolve_nuclease, revcomp)

FAILURES: list[str] = []
CHECKS = 0


def check(condition, description, detail=""):
    global CHECKS
    CHECKS += 1
    if condition:
        print(f"  PASS  {description}")
    else:
        print(f"  FAIL  {description}" + (f"\n          {detail}" if detail else ""))
        FAILURES.append(description)


def guides_from(seqs, **kwargs):
    """Run the guide caller over an in-memory alignment, return the CSV rows."""
    import csv
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        aln = Path(tmp) / "aln.fasta"
        out = Path(tmp) / "guides.csv"
        with open(aln, "w") as fh:
            for i, s in enumerate(seqs, start=1):
                fh.write(f">hap{i}\n{s}\n")
        argv = ["--alignment", str(aln), "--out", str(out)]
        for key, value in kwargs.items():
            argv += [f"--{key.replace('_', '-')}", str(value)]
        call_guides.main(argv)
        with open(out, newline="") as fh:
            return list(csv.DictReader(fh))


def main():
    print("\nDosage classes scale with ploidy")
    check(dosage_classes(2) == {"simplex": 0.5, "duplex": 1.0},
          "a diploid has two dosage classes, 0.5 and 1.0",
          str(dosage_classes(2)))
    check(sorted(dosage_classes(4).values()) == [0.25, 0.5, 0.75, 1.0],
          "a tetraploid keeps the familiar 0.25/0.50/0.75/1.00")
    six = dosage_classes(6)
    check(len(six) == 6 and abs(six["simplex"] - 1 / 6) < 1e-9,
          "a hexaploid has six classes starting at one sixth", str(six))
    check(dosage_classes(12)["12-plex"] == 1.0,
          "ploidies beyond the named series still get a class name",
          str(sorted(dosage_classes(12))[:3]))

    print("\nDefault thresholds scale with ploidy")
    check(default_dosage_tolerance(4) == 0.10,
          "the tetraploid tolerance is unchanged at 0.10",
          str(default_dosage_tolerance(4)))
    check(default_min_haplotype_freq(4) == 0.05,
          "the tetraploid noise floor is unchanged at 0.05")
    check(default_dosage_tolerance(8) < 1 / 8,
          "at 8n the tolerance is narrower than the class spacing, so adjacent "
          "classes cannot both be satisfied",
          f"tolerance {default_dosage_tolerance(8)} vs spacing {1 / 8}")
    check(default_dosage_tolerance(2) == 0.20,
          "a diploid gets a wider tolerance, matching its wider spacing")

    print("\nNearest dosage class respects ploidy")
    name, dev = nearest_dosage(0.33, 6)
    check(name == "duplex" and dev < 0.01,
          "0.33 in a hexaploid is a duplex (2/6), not a simplex",
          f"got {name} dev {dev:.4f}")
    name, dev = nearest_dosage(0.33, 4)
    check(name == "simplex",
          "0.33 in a tetraploid is still nearest the simplex class",
          f"got {name}")

    print("\nIUPAC motif matching")
    check(iupac_match("AGG", "NGG") and iupac_match("TGG", "NGG"),
          "N matches any base in an NGG PAM")
    check(not iupac_match("AGT", "NGG"), "NGG rejects AGT")
    check(iupac_match("TTTA", "TTTV") and not iupac_match("TTTT", "TTTV"),
          "V in the Cas12a TTTV PAM excludes T")
    check(not iupac_match("ARG", "NGG"),
          "an ambiguous base in the sequence never satisfies a motif, so an "
          "undecided consensus position cannot pass as a PAM")
    check(iupac_match("AAGAAT", "NNGRRT"),
          "the six-base SaCas9 motif matches a valid site")

    print("\nNuclease presets resolve")
    sp = resolve_nuclease("SpCas9")
    check(sp["pam"] == "NGG" and sp["pam_side"] == "3prime"
          and sp["guide_length"] == 20 and sp["secondary_pam"] == "NAG",
          "SpCas9 resolves to NGG/3'/20 bp with NAG as the secondary motif")
    cas12a = resolve_nuclease("Cas12a")
    check(cas12a["pam_side"] == "5prime" and cas12a["pam"] == "TTTV",
          "Cas12a resolves to a 5' TTTV PAM")
    check(resolve_nuclease("SpCas9", guide_length=18)["guide_length"] == 18,
          "an explicit guide length overrides the preset")
    try:
        resolve_nuclease("NotARealNuclease")
        ok = False
    except ValueError:
        ok = True
    check(ok, "an unknown preset name is rejected rather than silently defaulted")
    try:
        resolve_nuclease("SpCas9", pam="NGG", secondary_pam="NNGG")
        ok = False
    except ValueError:
        ok = True
    check(ok, "a secondary PAM of a different length is rejected")

    print("\nPAM geometry on both strands and both sides")
    # Protospacer at plus-strand 0..19, PAM at 20..22.
    check(call_guides.pam_interval(0, 20, 3, "3prime", "+") == (20, 22),
          "a 3' PAM sits downstream when the guide reads along the plus strand")
    check(call_guides.pam_interval(5, 20, 3, "3prime", "-") == (2, 4),
          "a 3' PAM sits upstream when the guide reads along the minus strand")
    check(call_guides.pam_interval(5, 23, 4, "5prime", "+") == (1, 4),
          "a 5' PAM sits upstream on the plus strand")
    check(call_guides.pam_interval(0, 23, 4, "5prime", "-") == (23, 26),
          "a 5' PAM sits downstream on the minus strand")

    print("\nGuide calling with a non-default nuclease")
    # 20 bp protospacer then AGG: one plus-strand SpCas9 site, identical in
    # both haplotypes, flanked by filler that carries no PAM.
    proto = "ACGTACGATCGATCAGCTAG"
    seq = "A" * 10 + proto + "AGG" + "A" * 10
    rows = guides_from([seq, seq], label="unit")
    hits = [r for r in rows if r["protospacer"] == proto and r["strand"] == "+"]
    check(len(hits) == 1 and hits[0]["pam"] == "AGG"
          and hits[0]["pam_tier"] == "primary",
          "the designed SpCas9 site is found on the plus strand with an AGG PAM",
          f"{len(hits)} hit(s) from {len(rows)} row(s)")

    # The same site with the PAM destroyed in the second haplotype must vanish,
    # even though the protospacer itself is still identical in both.
    broken = "A" * 10 + proto + "ATG" + "A" * 10
    rows = guides_from([seq, broken], label="unit")
    check(not any(r["protospacer"] == proto and r["strand"] == "+" for r in rows),
          "a site whose PAM differs between haplotypes is not reported, even "
          "though its protospacer is invariant")

    # Cas12a: TTTV, 5' of a 23 bp protospacer.
    proto12 = "ACGTACGATCGATCAGCTAGGTC"
    seq12 = "A" * 10 + "TTTA" + proto12 + "A" * 10
    rows = guides_from([seq12, seq12], label="unit", nuclease="Cas12a")
    hits = [r for r in rows if r["protospacer"] == proto12 and r["strand"] == "+"]
    check(len(hits) == 1 and hits[0]["pam"] == "TTTA"
          and hits[0]["pam_side"] == "5prime" and len(hits[0]["protospacer"]) == 23,
          "Cas12a finds a 23 bp protospacer with its TTTV PAM on the 5' side",
          f"{len(hits)} hit(s) from {len(rows)} row(s)")

    # The same sequence read on the minus strand: PAM downstream in plus-strand
    # coordinates, so the reported protospacer is the reverse complement.
    seq12m = "A" * 10 + revcomp(proto12) + "TAAA" + "A" * 10
    rows = guides_from([seq12m, seq12m], label="unit", nuclease="Cas12a")
    hits = [r for r in rows if r["strand"] == "-" and r["protospacer"] == proto12]
    check(len(hits) == 1 and hits[0]["pam"] == "TTTA",
          "the same Cas12a site is found when it lies on the minus strand",
          f"{len(hits)} hit(s) from {len(rows)} row(s)")

    print("\nSecondary PAM reporting")
    seq_nag = "A" * 10 + proto + "AAG" + "A" * 10
    rows = guides_from([seq_nag, seq_nag], label="unit")
    hits = [r for r in rows if r["protospacer"] == proto and r["strand"] == "+"]
    check(len(hits) == 1 and hits[0]["pam_tier"] == "secondary"
          and hits[0]["pam_class"] == "NAG" and "NAG PAM" in hits[0]["notes"],
          "an NAG site is reported, labelled secondary, and carries the "
          "lower-efficiency note",
          f"{hits[:1]}")
    rows = guides_from([seq_nag, seq_nag], label="unit", nuclease="SpCas9-NG")
    check(not any(r["pam_tier"] == "secondary" for r in rows),
          "a nuclease with no secondary motif reports no secondary hits")

    print(f"\n{CHECKS - len(FAILURES)} of {CHECKS} unit checks passed")
    if FAILURES:
        print("\nFailed checks:")
        for f in FAILURES:
            print(f"  - {f}")
        sys.exit(1)
    print("Unit tests passed.")


if __name__ == "__main__":
    main()
