# polyploid-guides

Finds windows in an amplicon that are invariant across every haplotype of a
polyploid locus and carry an adjacent PAM — candidate sites where one guide
cuts all homologous copies.

Ploidy, nuclease and PAM are configurable. The defaults are tetraploid and
SpCas9; diploid through to decaploid work, as do SpCas9-NG, SpRY, SaCas9,
SaCas9-KKH, Cas12a and any PAM motif you care to write out in IUPAC codes.

Usage instructions are in **[SUBMISSION_GUIDE.md](SUBMISSION_GUIDE.md)**. This
file is the design rationale and the limitations.

```bash
conda env create -f environment.yml
conda activate polyploid-guides
cp config.example.yaml config.yaml      # edit: ploidy, primers, nuclease
cp samples.example.csv samples.csv      # edit: one row per library
./run.sh                                # real data
./test/run_test.sh                      # unit tests + end-to-end on simulated data
```

---

## Why it is built this way

### Nextflow, not a shell script

This processes raw data per sample and will be reported in a methods section,
so it is a pipeline rather than a script. No nf-core pipeline covers polyploid
amplicon haplotyping into guide calling, so it is a custom pipeline built from
local modules. `run.sh` is a thin wrapper that validates inputs and then calls
`nextflow run`, so the end user still types one command.

### Local modules rather than vendored nf-core modules

nf-core modules exist for most of the tools here and were checked first. They
were not used, for three reasons:

- **Two key steps have no module at all.** There is no nf-core module for
  `vsearch --fastq_mergepairs`, and none anywhere for `--uchime_denovo` /
  `--uchime3_denovo`. nf-core/ampliseq does its chimera removal with DADA2.
  Those two would have to be local regardless.
- **`vsearch/dereplicate` hardcodes `--relabel`**, which collides with the
  haplotype naming that the dosage table and the guide CSV depend on.
- **The current module set assumes Wave containers and Nextflow ≥ 25.10.4** for
  the `topic: versions` convention. This has to run from a single conda
  environment on a laptop with no container runtime.

The local modules keep the nf-core contract — `tuple val(meta), path(...)`,
`meta.id`, one directory per tool group, `versions.yml` — so swapping them for
registry modules later is mechanical.

### Direct haplotype reconstruction is the primary method

When the amplicon is short enough that a read pair spans it, the haplotypes can
be recovered as actual sequences rather than inferred from a pile of variant
calls. That matters because:

- **Indels are representable.** A reconstructed haplotype can be 357 bp while
  its neighbour is 363 bp. An IUPAC consensus cannot express that at all.
- **Linkage is preserved.** Two SNPs 40 bp apart are observed on the same
  molecule, so you know which haplotype carries which combination. Variant
  calling at `--ploidy n` gives allele dosage per site and throws the phase
  away.
- **Dosage is directly observable**, as read fractions per haplotype, which is
  the main evidence on whether a haplotype dropped out.

The chain is: `fastp` (trim + merge) → `cutadapt` (linked primers) → `vsearch
--fastq_filter` (expected-error filter) → `--derep_fulllength` with an
abundance threshold → `--uchime3_denovo`. Chimera filtering is not optional: a
PCR chimera between two real haplotypes is a plausible-looking extra allele,
and in a polyploid there is no ploidy ceiling of two to catch it by.

### UNOISE3 is deliberately not the default

This was changed after testing, and it matters. `vsearch --cluster_unoise`
**merged two true haplotypes** in the simulated dataset — the pair differing
only by a 3 bp deletion, sitting at near-equal abundance (684 vs 654 reads). No
combination of `--id`, `--iddef`, `--unoise_alpha` or gap penalties prevented
it.

The cause is structural, not a tuning problem: UNOISE3 assumes a sequence close
to an abundant one is that sequence plus error. In a polyploid that assumption
fails, because two genuine haplotypes can be one short indel apart at similar
abundance. Losing a haplotype is the worst failure available to this pipeline —
it converts a variable site into an apparently invariant one and yields a guide
that misses a chromosome copy.

Dereplication plus an abundance threshold is sufficient here: at most `ploidy`
haplotypes are expected, each at a dosage-class fraction of reads, while error
variants sit orders of magnitude below. `denoise_method: unoise` remains
available for deeper or more complex loci, with this caveat documented.

### Thresholds scale with ploidy, they are not fixed numbers

The dosage classes are `1/ploidy` apart. A fixed dosage tolerance of 0.10 is a
reasonable 40% of the spacing in a tetraploid, but in an octoploid — classes
0.125 apart — it spans three whole classes and the consistency check becomes
meaningless. So `dosage_tolerance` defaults to `0.4/ploidy` and
`min_haplotype_freq` to `0.2/ploidy`, both reproducing the familiar tetraploid
values exactly. Either can be pinned in the config when there is a reason to.

### The nuclease is a parameter, not an assumption

A PAM is three things: a motif, a side, and a protospacer length. All three are
configurable, with presets for the common nucleases, and the 5'-PAM geometry of
Cas12a falls out of the same expression as the 3'-PAM geometry of Cas9. Motifs
are matched as IUPAC patterns, so `NNGRRT` and `TTTV` work as written. A
secondary motif (NAG for SpCas9) is reported separately and labelled rather
than mixed into the primary hits.

### `--mode align` is a deliberate second best

minimap2/bwa-mem2 → freebayes at the configured ploidy → `bcftools consensus
--iupac-codes`. It exists for the case where reads genuinely do not span the
amplicon, and the pipeline says so rather than pretending otherwise. Its output
is marked low confidence unconditionally, and indel neighbourhoods are masked
out of guide calling (`make_indel_mask.py`, default ±25 bp) because they cannot
be represented in the consensus.

### Guide calling requires the PAM to be invariant too

Easy to get wrong, and worth stating: a window is only reported if every
alignment column it spans **and every column its PAM spans** is identical
across all haplotypes. A perfectly conserved protospacer with a SNP in its PAM
will not cut the haplotype carrying that SNP.

Columns containing a gap in any haplotype count as variable, so no candidate
can straddle an indel. Coordinates are reported against the most abundant
haplotype.

---

## Dropout diagnostics

The central problem: **a conserved-looking consensus can be an artefact.** If a
SNP sits under a primer, that haplotype does not amplify, never enters the
alignment, and the remaining haplotypes produce a clean, deep, entirely
convincing result. A guide designed on it cuts most copies and leaves one
intact.

The pipeline cannot detect this directly — nothing can, from one primer pair —
so it reports the evidence prominently instead of burying it:

- **Haplotype count against ploidy.** Fewer is a warning, never a pass. But the
  report also states that fewer can be perfectly genuine: a polyploid may carry
  identical sequence on two or more copies, and that is indistinguishable from
  dropout in this data. Resolving it needs an independent primer pair.
- **Observed frequency against the dosage classes**, with the deviation and a
  per-haplotype pass/fail. In a tetraploid, three haplotypes at 50/25/25 fit a
  duplex; three at 33/33/33 look like a missing fourth.
- **Per-sample depth and merge rate**, both in the diagnostics table.

A low merge rate stops the run outright (`check_merge_rate.py`) rather than
producing a partial answer, because merged reads that do not span the amplicon
silently break everything downstream.

---

## Limitations

- **No off-target screening whatsoever.** Conservation is assessed over a few
  hundred bp of a whole genome. Candidates must go through CRISPOR or
  equivalent against a proper assembly before use. Stated in this file, the
  report and the usage guide.
- **Nothing outside the amplicon is examined**, including the primer sites
  themselves, which are trimmed off before analysis.
- **No on-target efficiency model.** GC%, maximum homopolymer and a TTTT check
  are reported; Doench or Rule Set 2 scores are not.
- **Allopolyploids need thought.** The ploidy you declare must match what the
  primers actually amplify, not the organism's total. Primers that catch
  homoeologues as well as alleles will work, but the result is a homoeologue
  haplotype set and should be described as such.
- **Cross-locus guides depend on a multiple alignment of paralogues.** If the
  loci have diverged, MAFFT may align them badly, and a bad alignment can
  manufacture apparent conservation. The alignment is published to
  `04_alignments/all_loci.aln.fasta` — check it before using those candidates.
- **`--mode align` cannot represent indels**, as above.
- **Haplotypes below `min_haplotype_freq` are discarded as noise** and
  frequencies renormalised over the rest. A genuine but very poorly amplifying
  haplotype would be lost this way; the count of discarded sequences is
  reported per sample.
- **Chromatin state, methylation and expression are not considered.**

---

## Layout

```
├── run.sh                     single entry point
├── main.nf, nextflow.config   workflow and defaults
├── config.example.yaml        copy to config.yaml and edit
├── samples.example.csv        copy to samples.csv and edit
├── environment.yml            pinned tools
├── modules/local/             preprocess, vsearch, analysis, align_mode
├── bin/                       validation, haplotype table, guide calling, report
├── test/                      unit tests, simulated data, known truth, end-to-end
└── results/<date>/            outputs
    ├── 01_fastp/              trimming and merge reports
    ├── 03_haplotypes/         haplotypes.fasta, haplotype_table.csv, diagnostics
    ├── 04_alignments/         MAFFT alignments, per locus and cross-locus
    ├── 05_guides/             guide_candidates.csv, variable_sites.tsv
    ├── pipeline_info/         trace, timeline, DAG
    └── report.html            self-contained
```

`config.yaml`, `samples.csv`, `data/`, `results/` and `NOTES.md` are
gitignored, so real primers, reads and results stay on the machine the analysis
runs on.

## Running on a cluster

```bash
./run.sh --profile cropdiversityhpc
```

The `cropdiversityhpc` profile pulls the shared nf-core config for SLURM queue
selection and adds executor throttling. For a handful of amplicon samples this
is overkill — it runs in a couple of minutes locally — but the profile is there
for a larger batch. For a long run, submit the Nextflow head job with `sbatch`
rather than running it on a login node.

## Testing

`./test/run_test.sh` runs two layers and asserts against a designed answer
rather than a snapshot.

**Unit tests** (`test/test_units.py`, 30 checks) cover what the simulated
tetraploid SpCas9 dataset cannot reach: dosage classes and derived thresholds
at 2n, 4n, 6n, 8n and 12n; IUPAC motif matching; preset resolution and its
rejection of bad input; PAM interval geometry on both strands for both PAM
sides; and guide calling end-to-end with Cas12a and with a destroyed PAM.

**End-to-end** (25 checks) over two simulated samples:

- **SIM1** — a clean 1:1:1:1 tetraploid, four haplotypes differing by three
  SNPs and a 3 bp deletion in the second half, with the first ~300 bp
  invariant. Asserts four haplotypes near 0.25, dosage-consistent, the
  ploidy-derived thresholds at their tetraploid values, guides found in the
  invariant region, and no candidate overlapping a known variable position.
- **SIM2** — the dropout case: hap4 absent, the rest at 0.50/0.25/0.25.
  Asserts three haplotypes, one flagged missing, low confidence propagated to
  every candidate, and a warning that names the dropout ambiguity.
