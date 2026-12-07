# Running polyploid-guides

Practical instructions for running the pipeline on your own data. It assumes
you are comfortable with PCR, amplicon sequencing and CRISPR design, and that
you can use a terminal, but not that you have used Nextflow or conda before.

**What it does.** Takes paired-end Illumina reads from one or more amplicons,
reconstructs the distinct haplotypes present at each locus, checks whether the
haplotype set is plausible given the ploidy you declare, and reports every
protospacer-length window that is identical across all recovered haplotypes and
carries an adjacent PAM. Those are the sites where one guide should cut every
homologous copy.

**What it does not do.** Any off-target screening. See the end of this guide.

**What you need.** The `.fastq.gz` pairs from the facility, the primer
sequences you ordered, the ploidy of the locus, and about twenty minutes, most
of it spent waiting for conda to solve the environment.

---

## 1. Get the code

```bash
git clone git@github.com:rj-price/polyploid-guides.git
cd polyploid-guides
```

If you have not set up an SSH key for GitHub, use HTTPS instead:

```bash
git clone https://github.com/rj-price/polyploid-guides.git
cd polyploid-guides
```

The repository is private, so either way you will need access to it and to be
authenticated — `gh auth login` is the simplest route if you have the GitHub
CLI.

To update later, from inside the directory:

```bash
git pull
```

`git pull` will refuse to overwrite local edits. Your own `config.yaml` and
`samples.csv` are gitignored, so they are never touched by a pull; if you have
edited tracked files, stash or commit them first.

---

## 2. Install the software

If you do not already have conda or mamba, install
[Miniforge](https://conda-forge.org/download/):

```bash
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3-$(uname)-$(uname -m).sh -b
~/miniforge3/bin/conda init
```

Then open a new shell, and from inside the repository:

```bash
conda env create -f environment.yml
conda activate polyploid-guides
```

The environment pins exact versions of fastp, cutadapt, vsearch, MAFFT,
minimap2, bwa-mem2, freebayes, bcftools, samtools and Nextflow, so a run is
reproducible from the file. Creating it takes five to fifteen minutes; you do
it once.

You must `conda activate polyploid-guides` in every new shell. The pipeline
checks for this and says so if you have forgotten.

---

## 3. Point it at your reads

Put the FASTQ files anywhere you like — `data/raw/` inside the repository is
the convention, and is gitignored. Leave them gzipped.

Copy the sample sheet template and edit it:

```bash
cp samples.example.csv samples.csv
```

One row per amplicon library:

```
sample,locus,fastq_1,fastq_2
plantA_locusA,LOCUS_A,data/raw/plantA_locusA_R1_001.fastq.gz,data/raw/plantA_locusA_R2_001.fastq.gz
plantA_locusB,LOCUS_B,data/raw/plantA_locusB_R1_001.fastq.gz,data/raw/plantA_locusB_R2_001.fastq.gz
```

| Column | Meaning |
|---|---|
| `sample` | Unique name for this library. It names that library's output files, so one row per `sample` — if you amplified three loci from one plant, give each row its own name. |
| `locus` | Must match a key under `loci:` in `config.yaml` exactly. This is what selects the primer pair. |
| `fastq_1`, `fastq_2` | R1 and R2. Relative paths are resolved from the directory you run `./run.sh` in. |

---

## 4. Configure the run

```bash
cp config.example.yaml config.yaml
```

`config.example.yaml` is commented throughout; the four things you must get
right are below.

### Ploidy

```yaml
ploidy: 4
```

This sets the expected number of haplotypes and the dosage classes their read
fractions are compared against — `1/ploidy`, `2/ploidy`, … , `1.0`. It is the
main input to the dropout diagnostics, so declaring it wrong makes a clean
sample look broken (and, more dangerously, can make a broken one look clean).

For an **allopolyploid**, declare the ploidy of what your primers actually
amplify. If they are subgenome-specific, that is the subgenome's ploidy, not
the organism's. If they amplify homoeologues too, you are haplotyping
homoeologues as well as alleles: the pipeline will handle it, but say so in
your methods, and the cross-locus output becomes the more interesting one.

### Primers

```yaml
loci:
  LOCUS_A:
    forward_primer: ACGTACGTACGTACGTACGT
    reverse_primer: TGCATGCATGCATGCATGCA
```

Written 5'→3' as ordered, primer only — no adapter, no barcode. Orientation
does not matter; the pipeline builds the reverse complement itself and a swap
produces byte-identical results.

Length does matter. `cutadapt` removes exactly what you write here, so if a
primer sequence extends over a polymorphic position, that real variation is
trimmed away on some haplotypes and not others — which both hides a SNP and can
discard a whole haplotype, indistinguishable from allele dropout. If you are
inferring primers from read 5' ends rather than reading them off an order
sheet, truncate each before the first polymorphic base.

The pipeline checks each primer against the reads before starting and refuses
to run if one is not found.

### Nuclease

```yaml
nuclease: SpCas9
```

Presets, each supplying its own PAM motif, PAM side and protospacer length:

| Preset | PAM | Side | Protospacer | Notes |
|---|---|---|---|---|
| `SpCas9` | NGG | 3' | 20 bp | default; NAG sites reported separately and labelled |
| `SpCas9-NG` | NG | 3' | 20 bp | |
| `SpRY` | NRN | 3' | 20 bp | near-PAMless — expect a great many candidates |
| `SaCas9` | NNGRRT | 3' | 21 bp | |
| `SaCas9-KKH` | NNNRRT | 3' | 21 bp | |
| `Cas12a` | TTTV | 5' | 23 bp | PAM is 5' of the protospacer |

For anything else, set `pam` (IUPAC codes), `pam_side` (`3prime` or `5prime`)
and `guide_length` yourself, and leave `nuclease` as a free-text label.
`secondary_pam` takes an optional lower-efficiency motif of the same length,
which is reported and labelled separately rather than mixed in.

### Output directory

```yaml
outdir: results/2026-12-07
```

Or pass `--outdir` on the command line, which overrides it. `./run.sh` defaults
to a dated directory if neither is set.

---

## 5. Run it

```bash
./run.sh
```

Inputs are validated first — missing files, malformed CSV, primers that do not
match the reads — and any failure is reported in plain English before Nextflow
starts.

Useful variants:

```bash
./run.sh --test                                    # simulated data, known answer
./run.sh --resume                                  # continue a failed run
./run.sh --outdir results/2026-12-08               # override the output directory
./run.sh --ploidy 6 --nuclease Cas12a              # override any config value
./run.sh --profile cropdiversityhpc                # SLURM on the Crop Diversity HPC
./run.sh --mode align --reference ref.fasta        # fallback method, see below
```

Any `--param` not recognised by `run.sh` is passed straight to Nextflow, so
every key in `config.yaml` is settable on the command line.

Expect one to two minutes per sample on a laptop. `./run.sh --test` runs the
full suite — unit tests, simulated data generation, the pipeline and
assertions against a designed answer — in well under a minute, and is worth
running once after installation.

---

## 6. Read the report

The run prints the report path, e.g. `results/2026-12-07/report.html`. It is
self-contained, so it can be emailed or archived and still render.

### Diagnostics before candidates

The report is deliberately ordered diagnostics-first, because a candidate guide
is only as good as the haplotype set behind it. Three things to check:

**Haplotype count against ploidy.** Fewer than `ploidy` is a warning, never a
pass — but it is also not automatically a failure. A polyploid can genuinely
carry identical sequence on two or more copies, and that is indistinguishable
from allele dropout in single-primer-pair data. Resolving it needs an
independent primer pair.

**Dosage.** Each bar in the dosage chart is one haplotype; the dashed lines are
the expected classes for your ploidy. Bars near a line support the haplotype
set. A bar marked **▲ off dosage class** means either amplification bias or a
haplotype that did not amplify. In a tetraploid, three haplotypes at
50/25/25 fit a duplex plus two simplexes; three at 33/33/33 look much more like
a missing fourth.

**Depth and merge rate.** Both are in the diagnostics table. A low merge rate
stops the run outright rather than producing a partial answer.

### The candidate tables

| Column | Use |
|---|---|
| `protospacer` | The sequence to order, 5'→3' on the strand given. |
| `pam`, `pam_class`, `pam_tier` | The observed PAM, the motif it matched, and whether that motif is the nuclease's primary or secondary one. |
| `distance_to_nearest_variable_bp` | Distance from the guide footprint to the nearest position where the haplotypes differ. Larger is safer: a variant just outside the window still sits in the seed's neighbourhood. |
| `gc_percent`, `max_homopolymer`, `contains_TTTT` | Synthesis and expression flags. `TTTT` terminates Pol III transcription. |
| `low_confidence` | Something upstream was unreliable — always true in `--mode align`. |
| `notes` | Everything that was flagged for that candidate. |

A window is reported only if every alignment column it spans **and every column
its PAM spans** is invariant. A conserved protospacer with a SNP in its PAM
does not cut the haplotype carrying that SNP, so it is excluded. Any column
containing a gap in any haplotype counts as variable, so no candidate can
straddle an indel.

### Off-target screening

**None is performed.** Conservation is assessed across a few hundred bp of
amplicon; the pipeline never sees the rest of the genome. Put every protospacer
you intend to use through [CRISPOR](http://crispor.gi.ucsc.edu/) or equivalent,
against a reference assembly for your organism, and select on off-target score
as well as on the conservation reported here.

---

## TROUBLESHOOTING

### "The primer sequences in config.yaml do not match the reads"

The named primer was not found at the 5' end of the reads. In order of
likelihood:

1. **A typo, or a primer from a different amplicon.** Check against the order
   sheet character by character. By far the most common cause.
2. **A sample is mapped to the wrong `locus`** in `samples.csv`.
3. **Something pasted in with the primer** — adapter, barcode, a non-breaking
   space from a Word document. Retype rather than paste.
4. **The facility already trimmed the primers.** Confirm before changing
   anything; if so there is nothing to match.

Not a cause: forward and reverse the wrong way round. The pipeline handles
either orientation, and a swap gives identical results — this was tested
directly.

To see what the reads actually start with:

```bash
zcat data/raw/YOURFILE_R1_001.fastq.gz | head -40000 | awk 'NR%4==2' \
  | cut -c1-25 | sort | uniq -c | sort -rn | head
```

### "Only X% of the read pairs could be merged"

The method needs read pairs that span the amplicon. Two 300 bp reads cover
roughly 580 bp, two 250 bp reads roughly 480 bp, allowing for the overlap
`fastp` requires.

- **Amplicon too long for the read length.** Redesign for a shorter product or
  request longer reads.
- **Quality collapse at the 3' ends**, so the overlap is trimmed away before it
  can be used. Check the fastp report in `results/<date>/01_fastp/`.
- **R1 and R2 are not a genuine pair.**

Or fall back to the alignment route:

```bash
./run.sh --mode align --reference path/to/reference.fasta
```

This is genuinely the worse method and the report says so throughout. An IUPAC
consensus cannot represent indels at all, so indel neighbourhoods (±25 bp by
default) are masked out of guide calling, phase between variants is lost, and
every candidate is marked low confidence. Use it only when the reads really do
not merge.

### Fewer haplotypes than the ploidy

Two explanations, and **this data cannot distinguish them**:

1. **Genuine.** Two or more chromosome copies carry identical sequence.
2. **Allele dropout.** A SNP under a primer stops that copy amplifying. The
   remaining haplotypes still give a clean, deep, convincing result.

The second is the dangerous one: a guide designed on the survivors may not cut
the missing copy. Use the dosage pattern as evidence (see above), and resolve
it with an independent primer pair. Until then the report marks every candidate
from that sample low confidence, and so should you.

### More haplotypes than the ploidy

Residual PCR error, an unfiltered chimera, or primers amplifying a paralogue as
well as the intended locus. Check the length distribution and the frequencies:
real haplotypes sit near dosage classes, artefacts usually sit well below
`min_haplotype_freq`.

### Other failures

| Message | Cause |
|---|---|
| `command not found: conda` | Open a new shell; if it persists, redo the Miniforge init. |
| `Nextflow is not available` | `conda activate polyploid-guides` not run. |
| `The R1 file for this sample does not exist` | Bad path in `samples.csv`; paths are relative to where you run `./run.sh`. |
| `does not look like a FASTQ file` | Wrong file type, or an incomplete transfer. |
| `has only N reads left after the primers were removed` | Usually wrong primers; see above. |
| `Process requirement exceeds available CPUs` | Should not happen — `resourceLimits` caps requests at the machine's core count. If it does, report it. |

### Still stuck

The three things that almost always diagnose it: the terminal output from the
command to the error, your `samples.csv` and `config.yaml`, and `.nextflow.log`
from the project directory.
