#!/usr/bin/env nextflow
/*
 * polyploid-guides
 *
 * Illumina amplicon reads from a locus in a polyploid genome in; CRISPR guide
 * sites that are invariant across every recovered haplotype out.
 *
 * Ploidy, nuclease and PAM are all configurable; the defaults are tetraploid
 * and SpCas9.
 *
 * Two methods:
 *   --mode haplotype  (default)  merge pairs, denoise, recover haplotypes
 *                                directly. Preferred whenever the reads span
 *                                the amplicon.
 *   --mode align                 map to a reference, call at the configured
 *                                ploidy, build an IUPAC consensus. Use only
 *                                when they do not. Cannot represent indels.
 */

nextflow.enable.dsl = 2

include { FASTP_MERGE; CUTADAPT_PRIMERS            } from './modules/local/preprocess'
include { VSEARCH_FILTER; VSEARCH_DEREP            } from './modules/local/vsearch'
include { VSEARCH_UNOISE; VSEARCH_UCHIME           } from './modules/local/vsearch'
include { MAFFT_ALIGN                              } from './modules/local/vsearch'
include { MAFFT_ALIGN as MAFFT_CROSS               } from './modules/local/vsearch'
include { HAPLOTYPE_TABLE; CALL_GUIDES             } from './modules/local/analysis'
include { CALL_GUIDES as CALL_GUIDES_CROSS         } from './modules/local/analysis'
include { BUILD_REPORT                             } from './modules/local/analysis'
include { MINIMAP2_ALIGN; BWAMEM2_ALIGN            } from './modules/local/align_mode'
include { FREEBAYES_POLYPLOID; CONSENSUS_IUPAC    } from './modules/local/align_mode'

// Reverse complement, used to orient the reverse primer for cutadapt.
def revcomp(String seq) {
    def map = [ A:'T', C:'G', G:'C', T:'A', R:'Y', Y:'R', S:'S', W:'W',
                K:'M', M:'K', B:'V', V:'B', D:'H', H:'D', N:'N' ]
    return seq.toUpperCase().reverse().collect { map[it] ?: 'N' }.join('')
}

def helpMessage() {
    log.info """
    polyploid-guides -- CRISPR guides invariant across every haplotype

    Usage:
      nextflow run . -params-file config.yaml --outdir results/\$(date +%F)

    Key options:
      --samples        Sample sheet CSV                 (default: ${params.samples})
      --outdir         Where results are written        (default: ${params.outdir})
      --mode           haplotype | align                (default: ${params.mode})
      --ploidy         Expected ploidy                  (default: ${params.ploidy})
      --nuclease       SpCas9 | SpCas9-NG | SpRY |
                       SaCas9 | SaCas9-KKH | Cas12a     (default: ${params.nuclease})
      --pam            PAM motif (IUPAC), overrides the preset
      --pam_side       3prime | 5prime, overrides the preset
      --guide_length   Protospacer length, overrides the preset
      --reference      Reference FASTA, --mode align only
      --aligner        minimap2 | bwa-mem2              (default: ${params.aligner})

    Most users should run ./run.sh instead, which checks the inputs first.
    """.stripIndent()
}

workflow {

    if (params.help) {
        helpMessage()
        return
    }

    if (!(params.ploidy instanceof Integer) || params.ploidy < 2) {
        error "--ploidy must be a whole number of 2 or more, not '${params.ploidy}'. " +
              "Use 2 for a diploid, 4 for a tetraploid, 6 for a hexaploid, and so on."
    }

    // ---- sample sheet -> channel of [meta, [r1, r2]] ---------------------
    ch_samples = Channel
        .fromPath(params.samples, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row ->
            if (!row.sample)  error "A row in ${params.samples} has no sample name."
            if (!row.locus)   error "Sample '${row.sample}' has no locus in ${params.samples}."

            def cfg = params.loci?.get(row.locus)
            if (!cfg) {
                error "Locus '${row.locus}' (sample '${row.sample}') is not defined under " +
                      "'loci:' in your config file. Defined loci: ${params.loci?.keySet()?.join(', ')}"
            }

            if (!cfg.forward_primer || !cfg.reverse_primer) {
                error "Locus '${row.locus}' needs both a forward_primer and a " +
                      "reverse_primer in your config file."
            }

            def meta = [
                id                : row.sample,
                locus             : row.locus,
                forward_primer    : cfg.forward_primer.toUpperCase(),
                reverse_primer    : cfg.reverse_primer.toUpperCase(),
                reverse_primer_rc : revcomp(cfg.reverse_primer)
            ]
            [ meta, [ file(row.fastq_1, checkIfExists: true),
                      file(row.fastq_2, checkIfExists: true) ] ]
        }

    ch_no_table = Channel.fromPath("${projectDir}/assets/NO_TABLE")
    ch_no_mask  = Channel.fromPath("${projectDir}/assets/NO_MASK")

    // ---- step 1: trim adapters, merge pairs, strip primers ---------------
    FASTP_MERGE( ch_samples )
    CUTADAPT_PRIMERS( FASTP_MERGE.out.merged )

    if (params.mode == 'haplotype') {

        // ---- step 2: denoise merged reads into haplotypes ----------------
        VSEARCH_FILTER( CUTADAPT_PRIMERS.out.trimmed )
        VSEARCH_DEREP ( VSEARCH_FILTER.out.fasta )

        // UNOISE3 is optional and off by default: it merges true haplotypes
        // that differ only by a short indel. See modules/local/vsearch.nf.
        if (params.denoise_method == 'unoise') {
            VSEARCH_UNOISE( VSEARCH_DEREP.out.fasta )
            ch_denoised = VSEARCH_UNOISE.out.centroids
        }
        else if (params.denoise_method == 'derep') {
            ch_denoised = VSEARCH_DEREP.out.fasta
        }
        else {
            error "denoise_method must be 'derep' or 'unoise', not '${params.denoise_method}'."
        }

        VSEARCH_UCHIME( ch_denoised )

        // ---- step 3: haplotype table and dropout diagnostics -------------
        ch_for_table = VSEARCH_UCHIME.out.fasta
            .join( FASTP_MERGE.out.json )
            .join( CUTADAPT_PRIMERS.out.log )
        HAPLOTYPE_TABLE( ch_for_table )

        // ---- step 4: align the haplotypes of each locus ------------------
        ch_per_locus = HAPLOTYPE_TABLE.out.fasta
            .map { meta, fasta -> [ meta.id, fasta ] }
        MAFFT_ALIGN( ch_per_locus )

        ch_guide_in = MAFFT_ALIGN.out.alignment
            .join( HAPLOTYPE_TABLE.out.table.map { meta, t -> [ meta.id, t ] } )
            .combine( ch_no_mask )
        CALL_GUIDES( ch_guide_in )

        ch_guide_csvs  = CALL_GUIDES.out.csv.collect()
        ch_diagnostics = HAPLOTYPE_TABLE.out.diagnostics.map { meta, j -> j }.collect()
        ch_tables      = HAPLOTYPE_TABLE.out.table_only.collect()

        // ---- step 5: guides shared across every locus --------------------
        // All haplotypes of all loci go into one alignment; a window invariant
        // there is a single guide that cuts every locus. Only worth doing when
        // there is more than one locus.
        if (params.crosslocus) {
            ch_all_haps = HAPLOTYPE_TABLE.out.fasta
                .map { meta, fasta -> fasta }
                .collect()
                .map { files -> [ 'all_loci', files ] }

            MAFFT_CROSS( ch_all_haps )
            CALL_GUIDES_CROSS(
                MAFFT_CROSS.out.alignment
                    .combine( ch_no_table )
                    .combine( ch_no_mask )
            )
            ch_cross = CALL_GUIDES_CROSS.out.csv
        }
        else {
            ch_cross = Channel.fromPath("${projectDir}/assets/NO_CROSS")
        }
    }
    else if (params.mode == 'align') {

        if (!params.reference) {
            error """
            --mode align needs a reference sequence, and none was given.

            This mode maps the reads to a reference instead of reconstructing
            haplotypes, so it cannot run without one. Supply either the amplicon
            sequence or a genome assembly for your organism:

                ./run.sh --mode align --reference /path/to/reference.fasta

            Before you do: this mode cannot represent insertions or deletions,
            and windows beside an indel are dropped from the results. If your
            reads merge at a reasonable rate, the default haplotype mode is the
            better method.
            """.stripIndent()
        }

        ch_reference = Channel.fromPath(params.reference, checkIfExists: true).first()

        if (params.aligner == 'bwa-mem2') {
            BWAMEM2_ALIGN( CUTADAPT_PRIMERS.out.trimmed, ch_reference )
            ch_bam = BWAMEM2_ALIGN.out.bam
        }
        else {
            MINIMAP2_ALIGN( CUTADAPT_PRIMERS.out.trimmed, ch_reference )
            ch_bam = MINIMAP2_ALIGN.out.bam
        }

        FREEBAYES_POLYPLOID( ch_bam, ch_reference )
        CONSENSUS_IUPAC( FREEBAYES_POLYPLOID.out.vcf, ch_reference )

        ch_guide_in = CONSENSUS_IUPAC.out.consensus
            .map { meta, fasta -> [ meta.id, fasta ] }
            .combine( ch_no_table )
            .join( CONSENSUS_IUPAC.out.mask.map { meta, m -> [ meta.id, m ] } )
            .map { id, fasta, table, mask -> [ id, fasta, table, mask ] }
        CALL_GUIDES( ch_guide_in )

        ch_guide_csvs  = CALL_GUIDES.out.csv.collect()
        ch_diagnostics = Channel.fromPath("${projectDir}/assets/NO_TABLE").collect()
        ch_tables      = Channel.fromPath("${projectDir}/assets/NO_TABLE").collect()
        ch_cross       = Channel.fromPath("${projectDir}/assets/NO_CROSS")
    }
    else {
        error "--mode must be 'haplotype' or 'align', not '${params.mode}'."
    }

    // ---- step 6: one self-contained HTML report --------------------------
    BUILD_REPORT( ch_diagnostics, ch_tables, ch_guide_csvs, ch_cross )
}

workflow.onComplete {
    def where = "${params.outdir}/report.html"
    if (workflow.success) {
        log.info """
        ------------------------------------------------------------------
        Finished. Open the report in a web browser:

            ${where}

        Remember: no off-target screening has been done. Put any guide you
        intend to use through CRISPOR against a reference assembly first.
        ------------------------------------------------------------------
        """.stripIndent()
    }
    else {
        log.info """
        ------------------------------------------------------------------
        The run did not finish. The message above says which step stopped
        and why. TROUBLESHOOTING in SUBMISSION_GUIDE.md covers the common
        causes.
        ------------------------------------------------------------------
        """.stripIndent()
    }
}
