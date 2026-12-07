// Fallback route, selected with --mode align.
//
// Use this only when the reads do not span the amplicon, so haplotypes cannot
// be reconstructed directly. It maps reads to a reference, calls variants at
// the configured ploidy, and produces one IUPAC-coded consensus.
//
// This route cannot represent indels. An IUPAC code says "this base is A or G";
// there is no code for "three bases are missing here". Windows next to an indel
// are therefore masked out and never reported as guides.

process MINIMAP2_ALIGN {
    tag   "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(reads)
    path  reference

    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.bai"), emit: bam
    path "versions.yml"                                                , emit: versions

    script:
    """
    minimap2 -ax sr -t ${task.cpus} ${reference} ${reads} \\
        | samtools sort -@ ${task.cpus} -o ${meta.id}.bam -
    samtools index ${meta.id}.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version)
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}

process BWAMEM2_ALIGN {
    tag   "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(reads)
    path  reference

    output:
    tuple val(meta), path("${meta.id}.bam"), path("${meta.id}.bam.bai"), emit: bam
    path "versions.yml"                                                , emit: versions

    script:
    """
    bwa-mem2 index ${reference}
    bwa-mem2 mem -t ${task.cpus} ${reference} ${reads} \\
        | samtools sort -@ ${task.cpus} -o ${meta.id}.bam -
    samtools index ${meta.id}.bam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa-mem2: \$(bwa-mem2 version 2>&1 | tail -n1)
        samtools: \$(samtools --version | head -n1 | sed 's/samtools //')
    END_VERSIONS
    """
}

process FREEBAYES_POLYPLOID {
    tag   "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/06_align_mode", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai)
    path  reference

    output:
    tuple val(meta), path("${meta.id}.vcf.gz"), path("${meta.id}.vcf.gz.tbi"), emit: vcf
    path "versions.yml"                                                      , emit: versions

    script:
    """
    samtools faidx ${reference}

    freebayes \\
        -f ${reference} \\
        --ploidy ${params.ploidy} \\
        --min-alternate-fraction ${params.min_alt_fraction} \\
        --min-coverage ${params.min_depth} \\
        ${bam} > ${meta.id}.raw.vcf

    bcftools norm -f ${reference} -m -any ${meta.id}.raw.vcf \\
        | bcftools view -i 'QUAL >= ${params.min_variant_quality}' -Oz -o ${meta.id}.vcf.gz
    bcftools index -t ${meta.id}.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        freebayes: \$(freebayes --version | sed 's/version:  *//')
        bcftools: \$(bcftools --version | head -n1 | sed 's/bcftools //')
    END_VERSIONS
    """
}

process CONSENSUS_IUPAC {
    tag   "${meta.id}"
    label 'process_single'
    publishDir "${params.outdir}/06_align_mode", mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi)
    path  reference

    output:
    tuple val(meta), path("${meta.id}.consensus.fasta"), emit: consensus
    tuple val(meta), path("${meta.id}.indel_mask.txt") , emit: mask
    path "versions.yml"                                , emit: versions

    script:
    """
    # IUPAC codes capture substitutions across the four copies. They cannot
    # capture indels, so those are excluded from the consensus and their
    # neighbourhood is masked from guide calling instead.
    bcftools consensus --iupac-codes --exclude 'TYPE="indel"' \\
        -f ${reference} ${vcf} > ${meta.id}.consensus.fasta

    sed -i "1s|.*|>${meta.id}_consensus|" ${meta.id}.consensus.fasta

    make_indel_mask.py \\
        --vcf ${vcf} \\
        --flank ${params.indel_mask_flank} \\
        --out ${meta.id}.indel_mask.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -n1 | sed 's/bcftools //')
    END_VERSIONS
    """
}
