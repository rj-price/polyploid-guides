// Haplotype recovery with vsearch: quality filter, dereplicate, optionally
// denoise, then remove chimeras. These steps turn a pile of merged reads into a
// short list of candidate true haplotypes.
//
// On denoising, and why UNOISE3 is NOT the default here:
//
// UNOISE3 assumes a rare sequence close to an abundant one is that abundant
// sequence plus error. In a polyploid locus that assumption breaks: two
// true haplotypes can differ by a single 3 bp indel and sit at nearly equal
// abundance. Tested on the simulated dataset, `--cluster_unoise` merged exactly
// such a pair into one centroid, and no combination of --id, --iddef,
// --unoise_alpha or gap penalties prevented it. Losing a real haplotype is the
// one error this pipeline must not make, because it turns a variable site into
// an apparently invariant one and produces a guide that misses a chromosome
// copy.
//
// The default is therefore dereplication plus an abundance threshold, which is
// sufficient here: at most four haplotypes are expected, each at roughly 25% or
// more of the reads, while error variants sit far below that. UNOISE3 remains
// available with `denoise_method: unoise` for deeper or more complex loci.
//
// nf-core has modules for dereplication and clustering, but none for
// --fastq_mergepairs or de novo chimera removal, and its dereplicate module
// hardcodes --relabel in a way that breaks haplotype naming. These are local
// so the whole pipeline runs from one conda environment.

process VSEARCH_FILTER {
    tag   "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.filtered.fasta"), emit: fasta
    path "versions.yml"                               , emit: versions

    script:
    """
    vsearch \\
        --fastq_filter ${reads} \\
        --fastq_maxee ${params.max_expected_errors} \\
        --fastq_maxns 0 \\
        --fastaout ${meta.id}.filtered.fasta \\
        --fasta_width 0

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vsearch: \$(vsearch --version 2>&1 | head -n1 | sed 's/vsearch v//; s/,.*//')
    END_VERSIONS
    """
}

process VSEARCH_DEREP {
    tag   "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/03_haplotypes", mode: 'copy', pattern: "*.derep.fasta"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${meta.id}.derep.fasta"), emit: fasta
    path "versions.yml"                            , emit: versions

    script:
    // In 'derep' mode this filter is what separates haplotypes from sequencing
    // error, so it is applied here. In 'unoise' mode UNOISE3 needs the rare
    // tail to build its error model, so nothing is dropped yet.
    def minuniq = params.denoise_method == 'unoise' ? 1 : params.min_haplotype_reads
    """
    vsearch \\
        --derep_fulllength ${fasta} \\
        --sizeout \\
        --minuniquesize ${minuniq} \\
        --relabel uniq \\
        --output ${meta.id}.derep.fasta \\
        --fasta_width 0

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vsearch: \$(vsearch --version 2>&1 | head -n1 | sed 's/vsearch v//; s/,.*//')
    END_VERSIONS
    """
}

process VSEARCH_UNOISE {
    tag   "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/03_haplotypes", mode: 'copy', pattern: "*.unoise.fasta"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${meta.id}.unoise.fasta"), emit: centroids
    path "versions.yml"                             , emit: versions

    script:
    """
    vsearch \\
        --cluster_unoise ${fasta} \\
        --minsize ${params.min_haplotype_reads} \\
        --unoise_alpha ${params.unoise_alpha} \\
        --sizein --sizeout \\
        --centroids ${meta.id}.unoise.fasta \\
        --fasta_width 0

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vsearch: \$(vsearch --version 2>&1 | head -n1 | sed 's/vsearch v//; s/,.*//')
    END_VERSIONS
    """
}

process VSEARCH_UCHIME {
    tag   "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/03_haplotypes", mode: 'copy', pattern: "*.{nonchimeric.fasta,uchime.log}"

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${meta.id}.nonchimeric.fasta"), emit: fasta
    path "${meta.id}.uchime.log"                         , emit: log
    path "versions.yml"                                  , emit: versions

    script:
    """
    # A PCR chimera between two real haplotypes looks exactly like a fifth
    # allele, so this step runs before anything is counted as a haplotype.
    vsearch \\
        --uchime3_denovo ${fasta} \\
        --sizein --sizeout \\
        --nonchimeras ${meta.id}.nonchimeric.fasta \\
        --fasta_width 0 \\
        2> ${meta.id}.uchime.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        vsearch: \$(vsearch --version 2>&1 | head -n1 | sed 's/vsearch v//; s/,.*//')
    END_VERSIONS
    """
}

process MAFFT_ALIGN {
    tag   "${label}"
    label 'process_low'
    publishDir "${params.outdir}/04_alignments", mode: 'copy'

    input:
    tuple val(label), path(fasta)

    output:
    tuple val(label), path("${label}.aln.fasta"), emit: alignment
    path "versions.yml"                         , emit: versions

    script:
    """
    # One or many FASTAs come in: per locus it is a single file, cross-locus it
    # is one per locus. Concatenate either way so mafft sees a single input.
    cat ${fasta} > ${label}.input.fasta

    # --adjustdirection because a haplotype can come out reverse-complemented.
    mafft --auto --adjustdirection --quiet --thread ${task.cpus} ${label}.input.fasta \\
        > ${label}.aln.fasta

    # mafft prefixes reversed sequences with _R_; strip it so names still match
    # the haplotype table.
    sed -i 's/^>_R_/>/' ${label}.aln.fasta

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        mafft: \$(mafft --version 2>&1 | sed 's/^v//; s/ .*//')
    END_VERSIONS
    """
}
