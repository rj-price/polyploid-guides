// Read preparation: adapter/quality trimming with pair merging, then removal of
// the PCR primers. Both steps are where allele dropout is created or revealed,
// so both emit reports that the final HTML picks up.

process FASTP_MERGE {
    tag   "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/01_fastp", mode: 'copy',
               saveAs: { fn -> fn.endsWith('.json') || fn.endsWith('.html') ? fn : null }

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.merged.fastq.gz"), emit: merged
    tuple val(meta), path("${meta.id}.fastp.json")     , emit: json
    path "${meta.id}.fastp.html"                       , emit: html
    path "versions.yml"                                , emit: versions

    script:
    """
    fastp \\
        --in1 ${reads[0]} --in2 ${reads[1]} \\
        --merge --merged_out ${meta.id}.merged.fastq.gz \\
        --detect_adapter_for_pe \\
        --length_required ${params.min_read_length} \\
        --qualified_quality_phred ${params.min_base_quality} \\
        --trim_poly_g \\
        --overlap_len_require ${params.min_merge_overlap} \\
        --json ${meta.id}.fastp.json \\
        --html ${meta.id}.fastp.html \\
        --thread ${task.cpus} \\
        ${params.fastp_extra_args}

    # Stop the run here, with an explanation, if the pairs did not merge. A low
    # merge rate means the reads do not span the amplicon, and everything
    # downstream would be quietly wrong rather than obviously broken.
    check_merge_rate.py \\
        --json ${meta.id}.fastp.json \\
        --sample ${meta.id} \\
        --min-merge-rate ${params.min_merge_rate}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fastp: \$(fastp --version 2>&1 | sed 's/^fastp //')
    END_VERSIONS
    """
}

process CUTADAPT_PRIMERS {
    tag   "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/02_primer_trimmed", mode: 'copy', pattern: "*.log"

    input:
    tuple val(meta), path(merged)

    output:
    tuple val(meta), path("${meta.id}.trimmed.fastq.gz"), emit: trimmed
    tuple val(meta), path("${meta.id}.cutadapt.log")    , emit: log
    path "versions.yml"                                 , emit: versions

    script:
    // A merged amplicon read reads: forward primer ... reverse-complement of the
    // reverse primer. So the 3' half of the linked adapter is the reverse primer
    // reverse-complemented, not the primer as ordered.
    // --revcomp lets cutadapt try both orientations and normalise them, because
    // the library is not necessarily directional.
    def fwd    = meta.forward_primer
    def rev_rc = meta.reverse_primer_rc
    """
    cutadapt \\
        --revcomp \\
        -g "${fwd};required...${rev_rc};required" \\
        --error-rate ${params.primer_error_rate} \\
        --minimum-length ${params.min_amplicon_length} \\
        --maximum-length ${params.max_amplicon_length} \\
        --discard-untrimmed \\
        --cores ${task.cpus} \\
        -o ${meta.id}.trimmed.fastq.gz \\
        ${merged} > ${meta.id}.cutadapt.log

    n=\$(zcat ${meta.id}.trimmed.fastq.gz | awk 'END{print NR/4}')
    if [ "\${n%.*}" -lt "${params.min_depth}" ]; then
        echo "" >&2
        echo "========================================================================" >&2
        echo "PIPELINE STOPPED" >&2
        echo "========================================================================" >&2
        echo "" >&2
        echo "Sample '${meta.id}' has only \${n%.*} reads left after the primers were" >&2
        echo "removed. The pipeline needs at least ${params.min_depth}." >&2
        echo "" >&2
        echo "What to do about it:" >&2
        echo "  The usual cause is a wrong primer sequence in config.yaml for locus" >&2
        echo "  '${meta.locus}'. Check both primers against your order sheet." >&2
        echo "  See ${meta.id}.cutadapt.log for how many reads matched." >&2
        echo "" >&2
        echo "========================================================================" >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        cutadapt: \$(cutadapt --version)
    END_VERSIONS
    """
}
