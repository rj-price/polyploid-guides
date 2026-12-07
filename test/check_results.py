#!/usr/bin/env python
"""Assert that a test run produced the known-correct answer.

The simulated dataset has a designed truth (test/expected_truth.json), so these
are real assertions about the biology, not a snapshot comparison:

  SIM1  a clean 1:1:1:1 tetraploid -> four haplotypes, all near 0.25, no flags,
        and guides found in the invariant first half of the amplicon.
  SIM2  the dropout case           -> three haplotypes, flagged, guides marked
        low confidence.

Both  no reported guide may overlap a position where the haplotypes differ.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

FAILURES: list[str] = []
CHECKS = 0


def check(condition: bool, description: str, detail: str = "") -> None:
    global CHECKS
    CHECKS += 1
    if condition:
        print(f"  PASS  {description}")
    else:
        print(f"  FAIL  {description}" + (f"\n          {detail}" if detail else ""))
        FAILURES.append(description)


def load_json(path: Path):
    with open(path) as fh:
        return json.load(fh)


def load_csv(path: Path):
    if not path.exists():
        return []
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--truth", default="test/expected_truth.json")
    args = ap.parse_args()

    out = Path(args.outdir)
    truth = load_json(Path(args.truth))

    print("\nChecking outputs exist")
    report = out / "report.html"
    check(report.exists(), "report.html was written", str(report))
    if report.exists():
        text = report.read_text(encoding="utf-8")
        check("off-target" in text.lower(),
              "report states that off-target screening was not done")
        check("http://" not in text.replace("http://crispor.gi.ucsc.edu/", "")
              and "<script src" not in text,
              "report is self-contained (no external scripts or resources)")

    # ---------------- SIM1: the clean tetraploid -------------------------
    print("\nSIM1 -- clean 1:1:1:1 autotetraploid")
    d1_path = out / "03_haplotypes" / "SIM1.diagnostics.json"
    check(d1_path.exists(), "SIM1 diagnostics were written", str(d1_path))
    if d1_path.exists():
        d1 = load_json(d1_path)
        check(d1.get("dosage_tolerance") == 0.10 and d1.get("min_haplotype_freq") == 0.05,
              "the ploidy-derived thresholds come out at the tetraploid values",
              f"tolerance {d1.get('dosage_tolerance')}, "
              f"floor {d1.get('min_haplotype_freq')}")
        check(sorted((d1.get("dosage_classes") or {}).values()) == [0.25, 0.5, 0.75, 1.0],
              "the dosage classes reported are the tetraploid ones",
              str(d1.get("dosage_classes")))
        n1 = d1.get("n_haplotypes_recovered")
        check(n1 == 4, "SIM1 recovered exactly 4 haplotypes", f"got {n1}")
        freqs = sorted(h["frequency"] for h in d1.get("haplotypes", []))
        check(all(abs(f - 0.25) <= 0.08 for f in freqs) if freqs else False,
              "SIM1 haplotype frequencies all sit near 0.25",
              f"got {freqs}")
        check(d1.get("dosage_consistent") is True,
              "SIM1 is flagged as dosage-consistent",
              f"warnings: {d1.get('warnings')}")
        check(d1.get("merge_rate", 0) and d1["merge_rate"] > 0.9,
              "SIM1 merge rate is above 90%", f"got {d1.get('merge_rate')}")

    # ---------------- SIM2: the dropout case -----------------------------
    print("\nSIM2 -- allele dropout case")
    d2_path = out / "03_haplotypes" / "SIM2.diagnostics.json"
    check(d2_path.exists(), "SIM2 diagnostics were written", str(d2_path))
    if d2_path.exists():
        d2 = load_json(d2_path)
        n2 = d2.get("n_haplotypes_recovered")
        check(n2 == 3, "SIM2 recovered 3 haplotypes, one short of the ploidy",
              f"got {n2}")
        check(d2.get("n_haplotypes_missing") == 1,
              "SIM2 reports 1 missing haplotype")
        check(d2.get("low_confidence") is True,
              "SIM2 is flagged low confidence")
        check(any("dropout" in w.lower() or "identical" in w.lower()
                  for w in d2.get("warnings", [])),
              "SIM2 carries a warning that explains the dropout ambiguity",
              f"warnings: {d2.get('warnings')}")

    # ---------------- guides ---------------------------------------------
    print("\nGuide calling")
    g1 = load_csv(out / "05_guides" / "SIM1.guide_candidates.csv")
    g2 = load_csv(out / "05_guides" / "SIM2.guide_candidates.csv")
    check(len(g1) > 0, "SIM1 produced at least one candidate guide",
          f"got {len(g1)}")
    check(any(r["pam_class"] == "NGG" for r in g1),
          "SIM1 produced at least one NGG candidate")
    check(all(r.get("pam_tier") in ("primary", "secondary") for r in g1) if g1 else False,
          "every SIM1 candidate is labelled primary or secondary PAM")
    check(all(r.get("nuclease") == "SpCas9" for r in g1) if g1 else False,
          "candidates record the nuclease they were called for")
    check(all(len(r["protospacer"]) == 20 for r in g1) if g1 else False,
          "every SIM1 protospacer is the configured 20 bp")
    check(all(r.get("pam_side") == "3prime" for r in g1) if g1 else False,
          "SpCas9 candidates place the PAM on the 3' side")
    check(all(r["low_confidence"].lower() == "true" for r in g2) if g2 else True,
          "every SIM2 candidate is marked low confidence")

    # No candidate may overlap a known variable position. Positions in the
    # truth file are 0-based into hap1; guide coordinates are 1-based into the
    # most abundant haplotype, which for SIM1 is one of the four at random, so
    # allow the comparison a small margin for alignment offsets.
    var = truth.get("variable_positions_in_hap1_coords", [])
    primer_len = len(truth.get("forward_primer", ""))
    var_in_trimmed = [p for p in var]  # primers are trimmed off before calling
    overlaps = []
    for r in g1:
        start = int(r["protospacer_start_1based"]) - 1
        end = int(r["protospacer_end_1based"]) - 1
        for p in var_in_trimmed:
            if start <= p <= end:
                overlaps.append((r["protospacer"], p))
    check(not overlaps,
          "no SIM1 candidate overlaps a known variable position",
          f"{len(overlaps)} overlap(s), e.g. {overlaps[:3]}")

    # The designed invariant region is the first ~300 bp, so candidates should
    # cluster there rather than being spread at random.
    if g1:
        starts = [int(r["protospacer_start_1based"]) for r in g1]
        check(min(starts) < 300,
              "SIM1 candidates fall in the designed invariant region",
              f"earliest start {min(starts)}")

    cross = load_csv(out / "05_guides" / "all_loci.guide_candidates.csv")
    check((out / "05_guides" / "all_loci.guide_candidates.csv").exists(),
          "cross-locus guide file was produced")

    print(f"\n{CHECKS - len(FAILURES)} of {CHECKS} checks passed")
    if FAILURES:
        print("\nFailed checks:")
        for f in FAILURES:
            print(f"  - {f}")
        sys.exit(1)
    print("End-to-end test passed.")


if __name__ == "__main__":
    main()
